# tce_unrelaxed_ffprop

Orbital-**unrelaxed** finite-field properties from NWChem TCE energies, for
validating the TCE linear/quadratic response codes (CCSD, CC3, CCSDT, CCSDTQ;
RHF or UHF references).  Other codes' finite fields relax the SCF orbitals in
the field and give a different quantity; here the zero-field SCF orbitals are
fixed, which is what CC response (without orbital relaxation) computes.

## How it works

`set tce:ffield Fx Fy Fz` (a.u.) makes `tce_energy` add `-F.mu` to the MO
Fock matrix and to the reference energy, with the physical dipole
`mu = sum Z R - sum r` (the TCE dipole integrals are the electron position
operator r, so the electron term is `+F.r`; the nuclear dipole is a
constant).  `mu_i` from the finite field is then the total dipole and
`beta_iii` has the sign of the response-code beta.  The SCF
is not redone.  `ffprop.py` runs one task per field, reads
`<MODEL> total energy / hartree`, and forms central differences
(`mu = -dE/dF`, `alpha_ij = -d2E/dFi dFj`, `beta_iii = -d3E/dFi^3`) at several
steps, then a Richardson fit in h^2 (one term per step).

For higher accuracy (`beta` to ~1e-8) use `--fit --npoints K --steps h
--correlation`: an exact odd/even polynomial fit through E(+-k h), k=1..K,
on the correlation energy (the reference energy is exactly linear in F, and
the rounding noise is ~1e3 smaller).  K=5-7 with h=0.003-0.006 and TCE
`thresh` 1e-13/1e-14 works well; see `BETA_VALIDATION.md`.

## Restrictions

* `io ga` only; `recompf` on (default).
* No frozen core or frozen virtuals (the field couples core and valence).
* C1 symmetry, or a field along a totally symmetric axis; use `symmetry c1`.
* Tight convergence (`thresh 1e-12`, SCF `thresh 1e-12`); the second
  difference divides by h^2.  Steps 0.001/0.002/0.004 with a 3-term fit gave
  ~1e-6 agreement for CCSD (see below).  Too large a step (>= 0.004 alone)
  leaves h^4 error; too small a step amplifies the convergence noise.
* CC3: with `tce:ffield` and the `cc3` model, the options `cc3_fdress` and
  `cc3_ft2t2` are switched on automatically, so that the finite field
  reproduces the standard (DALTON-type) CC3 response, in which the field is
  T1-dressed in the triples equation; see `CC3_FINITE_FIELD.md`.  Canonical
  RHF/UHF orbitals (f_ov = 0) are required.
* Needs a build containing the `tce:ffield` option (branch `tce-cc3`).

## Usage

    ./ffprop.py template.nw --props alpha_zz mu_z beta_zzz \
        --steps 0.001 0.002 0.004 --run "mpirun -np 4 nwchem in.nw > out.log" \
        --workdir run --reuse -j 1

`--dry-run` only writes the inputs.  Properties: `mu_i`, `alpha_ij` (off
diagonal via the polarization identity), `beta_iii`.  Results can be written to
JSON with `--json`.  Compare with the response code by adding to the template

    set tce:lineresp T
    set tce:leftresp T
    set tce:respaxis F F T
    set tce:afreq 0.0
    set tce:alphadebug T

and reading `ALPHA_DEBUG row 3` (full precision alpha_zz).  Run jobs one at a
time on shared machines (`-j 1`).

## Example result

LiH, 4-31G, bohr geometry Li z = 1.3, H z = 0, CCSD, all electrons:

    alpha_zz  finite field (0.001/0.002/0.004, 3-term fit)  12.943334380
    alpha_zz  TCE CCSD linear response                       12.943333777

CC3 (LiH 12.955920489 vs LR 12.955919888; CH radical UHF 13.233921259 vs
LR 13.233921262) is described in `CC3_FINITE_FIELD.md`.

`examples/run_examples.sh` runs the LiH (CCSD, CCSDT, CC3) and CH radical
(UHF, CCSD and CC3) cases.
