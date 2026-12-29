#!/usr/bin/env python3
"""Unrelaxed (fixed-orbital) finite-field properties from NWChem TCE energies.

The zero-field SCF orbitals are kept; the field enters through
    set tce:ffield Fx Fy Fz
which adds  -F.mu  to the MO Fock matrix and to the reference energy
(needs `io ga`, no frozen core/virtuals, see README.md).  This driver
writes one input per field, runs NWChem, reads the total energy, and forms

    E(F) = E0 - mu.F - 1/2 alpha F F - 1/6 beta F F F - ...
    mu_i      = -dE/dFi
    alpha_ij  = -d2E/dFi dFj
    beta_iii  = -d3E/dFi^3

by central differences at several step sizes h, followed by a Richardson
fit  P(h) = P0 + c1 h^2 + c2 h^4 + ...  (one term per step).  The result is
the orbital-UNRELAXED derivative, i.e. the quantity given by CC linear
response with fixed HF orbitals, as in the TCE `lineresp` code.

Usage
    ffprop.py template.nw --props alpha_zz mu_z beta_zzz \
        --steps 0.001 0.002 0.004 --run "mpirun -np 4 nwchem in.nw > out.log"

The template is an ordinary NWChem input ending in `task tce energy`
(models: ccsd, ccsdt, ccsdtq, `set tce:cc3 T`, ...; RHF or UHF).  Any
existing `set tce:ffield` line is removed and the field line is inserted
before the last `task` line.  Use a tight `thresh` (1e-12) in the tce block.
"""
import argparse, itertools, json, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

AX = {'x': 0, 'y': 1, 'z': 2}
ENERGY_RE = r"total energy / hartree\s*=\s*(-?\d+\.\d+)"


def make_input(template, field):
    lines = [l for l in template.splitlines()
             if not re.match(r"\s*set\s+tce:ffield\b", l, re.I)]
    idx = max(i for i, l in enumerate(lines) if re.match(r"\s*task\b", l, re.I))
    if any(f != 0.0 for f in field):
        lines.insert(idx, "set tce:ffield %r %r %r" % tuple(float(f) for f in field))
    return "\n".join(lines) + "\n"


def run_point(workdir, text, runcmd, reuse, energy_re):
    os.makedirs(workdir, exist_ok=True)
    out = os.path.join(workdir, "out.log")
    if reuse and os.path.exists(out):
        m = re.findall(energy_re, open(out).read())
        if m:
            return float(m[-1])
    open(os.path.join(workdir, "in.nw"), "w").write(text)
    subprocess.run(runcmd, shell=True, cwd=workdir)
    m = re.findall(energy_re, open(out).read()) if os.path.exists(out) else []
    if not m:
        raise RuntimeError("no energy found in " + out)
    return float(m[-1])


def vec(i, s, j=None, t=0, k=None, u=0):
    v = [0.0, 0.0, 0.0]
    v[i] += s
    if j is not None:
        v[j] += t
    if k is not None:
        v[k] += u
    return tuple(v)


def points_for(prop, h):
    """Return (list of (key, field)) and a function energies->value for step h."""
    kind, comp = prop.split('_')
    idx = [AX[c] for c in comp]
    if kind == 'mu':
        i = idx[0]
        pts = {'p': vec(i, h), 'm': vec(i, -h)}
        return pts, lambda E: -(E['p'] - E['m']) / (2 * h)
    if kind == 'alpha':
        i, j = idx
        if i == j:
            pts = {'p': vec(i, h), 'm': vec(i, -h), '0': (0.0, 0.0, 0.0)}
            return pts, lambda E: -(E['p'] + E['m'] - 2 * E['0']) / h ** 2
        pts = {'pp': vec(i, h, j, h), 'mm': vec(i, -h, j, -h),
               'pm': vec(i, h, j, -h), 'mp': vec(i, -h, j, h)}
        return pts, lambda E: -(E['pp'] + E['mm'] - E['pm'] - E['mp']) / (4 * h ** 2)
    if kind == 'beta':
        i, j, k = idx
        if not (i == j == k):
            raise SystemExit("only diagonal beta_iii is implemented: " + prop)
        pts = {'p1': vec(i, h), 'm1': vec(i, -h), 'p2': vec(i, 2 * h), 'm2': vec(i, -2 * h)}
        return pts, lambda E: -(E['p2'] - 2 * E['p1'] + 2 * E['m1'] - E['m2']) / (2 * h ** 3)
    raise SystemExit("unknown property " + prop)


def richardson(hs, vals):
    """Fit vals = p0 + c1 h^2 + c2 h^4 ...; return p0."""
    n = len(hs)
    A = [[h ** (2 * k) for k in range(n)] for h in hs]
    # Gaussian elimination
    M = [row[:] + [v] for row, v in zip(A, vals)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(M[r][c]))
        M[c], M[p] = M[p], M[c]
        for r in range(n):
            if r != c:
                f = M[r][c] / M[c][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return M[0][n] / M[0][0]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("template")
    ap.add_argument("--props", nargs="+", default=["alpha_zz"],
                    help="mu_i, alpha_ij, beta_iii (i,j in x,y,z)")
    ap.add_argument("--steps", nargs="+", type=float, default=[0.001, 0.002, 0.004],
                    help="field steps in a.u.; one Richardson term per step")
    ap.add_argument("--run", default="nwchem in.nw > out.log",
                    help="shell command run in each job directory")
    ap.add_argument("--workdir", default="ffprop_run")
    ap.add_argument("-j", "--jobs", type=int, default=1, help="concurrent jobs")
    ap.add_argument("--reuse", action="store_true", help="reuse finished out.log files")
    ap.add_argument("--energy-regex", default=ENERGY_RE)
    ap.add_argument("--dry-run", action="store_true", help="write inputs only")
    ap.add_argument("--json", help="write results to this file")
    a = ap.parse_args()
    template = open(a.template).read()

    # collect unique field points
    jobs = {}
    plan = []
    for prop in a.props:
        for h in a.steps:
            pts, f = points_for(prop, h)
            keys = {}
            for k, fld in pts.items():
                fld = tuple(0.0 if x == 0 else x for x in fld)
                name = "F_%s_%s_%s" % tuple(("%+.6f" % x) for x in fld)
                jobs[name] = fld
                keys[k] = name
            plan.append((prop, h, keys, f))
    wd = os.path.abspath(a.workdir)
    if a.dry_run:
        for name, fld in jobs.items():
            os.makedirs(os.path.join(wd, name), exist_ok=True)
            open(os.path.join(wd, name, "in.nw"), "w").write(make_input(template, fld))
        print("wrote %d inputs under %s" % (len(jobs), wd))
        return
    names = sorted(jobs)

    def go(n):
        return n, run_point(os.path.join(wd, n), make_input(template, jobs[n]),
                            a.run, a.reuse, a.energy_regex)
    with ThreadPoolExecutor(a.jobs) as ex:
        E = dict(ex.map(go, names))

    results = {}
    for prop in a.props:
        hs, vals = [], []
        print("%-10s" % prop, end="")
        for p, h, keys, f in plan:
            if p != prop:
                continue
            v = f({k: E[n] for k, n in keys.items()})
            hs.append(h)
            vals.append(v)
            print("  h=%g: %.9f" % (h, v), end="")
        r = richardson(hs, vals)
        results[prop] = {"steps": hs, "values": vals, "richardson": r}
        print("\n%-10s Richardson(%d-point) = %.9f" % (prop, len(hs), r))
    if a.json:
        json.dump({"energies": E, "results": results}, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
