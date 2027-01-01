#!/usr/bin/env python3
"""Insert CC3 switches into the TCE-generated CCSDT driver subroutines.

CC3 (Koch, Christiansen, Jorgensen, Sanchez de Meras, Helgaker, J. Chem.
Phys. 106, 1808 (1997); response theory: Christiansen, Koch, Jorgensen,
J. Chem. Phys. 103, 7429 (1995)) differs from CCSDT only in the row of
triples, where the amplitude equation is

    Omega_3 = <mu3| [F,T3] + [H^,T2] |HF> ,   H^ = exp(-T1) H exp(T1) ,

(F = Fock operator).  The singles and doubles equations are identical to
CCSDT (T3 enters them linearly), and so are the singles/doubles rows of
the Jacobian, of the Lambda equations and of the response functions.
The method is therefore obtained from the CCSDT code by not evaluating, in
every row-3 object, the contributions of monomials that are not in Omega_3:

   keep a monomial iff   (no T3-type factor and exactly one T2-type factor)
                      or (exactly one T3-type factor, nothing else but F)
                      [or one T3-type factor and the perturbation X (and
                       optionally T1), see tce_cc3.fh]

Counting is over the amplitude-type factors of the term, t, and the
derivative/response amplitudes x, a, b, c (a derivative with respect to a
T_n amplitude counts as a T_n factor).  The generated drivers are
factorised (TCE): the header comment of every driver lists the equation
tree, every node of which is one CALL named <driver>_<path>.  This script
parses the tree, computes for every node the product of factors on the
path from the root, and wraps the CALL of every node that cannot lead to a
CC3 term in  IF (.not.cc3_on) CALL ...   (statements are reflowed to
column 72).  Terms proportional to the CCSDT singles/doubles residuals
(Omega_1, Omega_2 = 0 at convergence) that the TCE Lambda equations carry,
i.e. a Lambda_3 fully contracted with a Hbar object, are dropped whole.

usage:  cc3_toggle_gen.py <src/tce directory> [git revision of the originals]
"""
import re, sys

def read_stmt_blocks(lines):
    """yield (start,end) index of each fixed-form statement."""
    i = 0
    n = len(lines)
    out = []
    while i < n:
        l = lines[i]
        if l[:1] in ('C', 'c', '*', '!') or l.strip() == '' or l.startswith('#'):
            i += 1
            continue
        j = i + 1
        while j < n and len(lines[j]) > 5 and lines[j][5] not in (' ', '0') and lines[j][:5].strip() == '':
            j += 1
        out.append((i, j))
        i = j
    return out

def join_stmt(lines):
    s = lines[0][6:72]
    for l in lines[1:]:
        s += l[6:72]
    return s.rstrip()

def reflow(stmt):
    first = '      ' + stmt[:66]
    rest = stmt[66:]
    out = [first]
    while rest:
        out.append('     &' + rest[:66])
        rest = rest[66:]
    return out

tens_re = re.compile(r'(\w+) \(([^)]*)\)_(\w+)')

def parse_header(lines):
    nodes = []   # dicts
    stack = []   # (depth, node)
    counters = {}
    started = False
    for l in lines:
        if not l.startswith('C  '):
            if started and not l.startswith('C'):
                break
            continue
        started = True
        m = re.match(r'C( +)(i\d+ \(.*)$', l)
        if not m:
            continue
        depth = (len(m.group(1)) - 5) // 4
        body = m.group(2)
        lhs, rhs = body.split('+ =', 1)
        # factors on rhs
        facs = []
        for nm, idx, tag in tens_re.findall(rhs):
            facs.append((nm, len(idx.split())))
        fidx = [(nm, idx.split()) for nm, idx, tag in tens_re.findall(rhs)]
        msum = re.search(r'Sum \(([^)]*)\)', rhs)
        sumidx = set(msum.group(1).split()) if msum else set()
        # path numbering
        while stack and stack[-1]['depth'] >= depth:
            stack.pop()
        parent = stack[-1] if stack else None
        key = id(parent) if parent else 0
        counters[key] = counters.get(key, 0) + 1
        idxn = counters[key]
        path = (parent['path'] if parent else []) + [idxn]
        node = dict(depth=depth, path=path, facs=facs, parent=parent, haschild=False,
                    fidx=fidx, sumidx=sumidx)
        if parent:
            parent['haschild'] = True
        nodes.append(node)
        stack.append(node)
    return nodes


import os, glob

_subhdr_cache = {}

def subroutine_headers(dirname):
    """map lower-case subroutine name -> first TCE equation line of its header"""
    if dirname in _subhdr_cache:
        return _subhdr_cache[dirname]
    out = {}
    for fn in glob.glob(os.path.join(dirname, '*.F')):
        L = open(fn, errors='replace').read().split('\n')
        i = 0
        n = len(L)
        while i < n:
            m = re.match(r'\s{6}SUBROUTINE\s+(\w+)', L[i], re.I)
            if m:
                name = m.group(1).lower()
                for j in range(i + 1, min(i + 40, n)):
                    if re.match(r'C +i\d+ \(', L[j]):
                        out[name] = L[j]
                        break
                    if L[j].strip().upper().startswith('IMPLICIT'):
                        break
                i += 1
            else:
                i += 1
    _subhdr_cache[dirname] = out
    return out

def nodes_from_calls(base, calls, dirname):
    """calls: set of path tuples.  Build the node list from the subroutine
    files (the driver header omits repeated intermediates)."""
    hdrs = subroutine_headers(dirname)
    nodes = {}
    for path in sorted(calls):
        name = base + '_' + '_'.join(str(x) for x in path)
        l = hdrs.get(name)
        if l is None:
            raise SystemExit('no header found for ' + name)
        m = re.match(r'C( +)(i\d+ \(.*)$', l)
        body = m.group(2)
        lhs, rhs = body.split('+ =', 1)
        fidx = [(nm, idx.split()) for nm, idx, tag in tens_re.findall(rhs)]
        facs = [(nm, len(ix)) for nm, ix in fidx]
        msum = re.search(r'Sum \(([^)]*)\)', rhs)
        sumidx = set(msum.group(1).split()) if msum else set()
        nodes[path] = dict(depth=len(path) - 1, path=list(path), facs=facs, parent=None,
                           haschild=False, fidx=fidx, sumidx=sumidx)
    for path, nd in nodes.items():
        if len(path) > 1:
            par = nodes.get(path[:-1])
            if par is None:
                raise SystemExit('missing parent of %s_%s' % (base, path))
            nd['parent'] = par
            par['haschild'] = True
    return [nodes[p] for p in sorted(nodes)]

def driver_calls(lines, base):
    calls = set()
    for (a, b) in read_stmt_blocks(lines):
        st = join_stmt(lines[a:b])
        m = re.match(r'CALL\s+(\w+)\(', st, re.I)
        if m:
            name = m.group(1).lower()
            if name.startswith(base + '_') and not name.startswith('offset'):
                suf = name[len(base) + 1:]
                if re.fullmatch(r'\d+(_\d+)*', suf):
                    calls.add(tuple(int(x) for x in suf.split('_')))
    return calls

# per-job renaming of tensor names (ccsdt_eta* use f for the perturbation)
RENAME = {}
# keep the f(ov) t2 t2 triples terms behind the option cc3_ft2t2 (only used
# for the ground-state triples residual, see contrib/tce_unrelaxed_ffprop)
ALLOW_FT2T2 = False

def classify(facs, extra):
    """return (n1,n2,n3, vertices set, ylev)"""
    n = {1: 0, 2: 0, 3: 0}
    V = set()
    ylev = None
    for nm, k in facs:
        nm = RENAME.get(nm, nm)
        if re.fullmatch(r'i\d+', nm):
            continue
        if nm in ('t', 'x', 'a', 'b', 'c', 'z', 'tr', 'tra', 'trb', 'trc'):
            n[k // 2] += 1
        elif nm == 'y':
            ylev = k // 2
        elif nm == 'v':
            V.add('v')
        elif nm == 'f':
            V.add('f')
        elif nm in ('o', 'oa', 'ob', 'd'):
            V.add('X')
        else:
            raise SystemExit('unknown tensor ' + nm)
    for e in extra:
        n[e] += 1
    return n[1], n[2], n[3], V, ylev

def feasible(cum):
    n1, n2, n3, V, ylev = cum
    if n2 >= 3 or n3 >= 2:
        return False
    if n2 == 2 and (n3 != 0 or 'v' in V or ('f' in V and not ALLOW_FT2T2)):
        return False
    if n3 == 1 and n2 >= 1:
        return False
    if n3 == 1 and 'v' in V:
        return False
    if 'X' in V and 'f' in V and n3 == 1:
        return False
    return True

def leaf_class(cum):
    """None: never part of CC3; '': always; otherwise the name of the
    option (T1-dressed f or X acting on T3) that switches the term on"""
    n1, n2, n3, V, ylev = cum
    if not feasible(cum):
        return None
    if n3 == 0:
        if n2 == 1 and 'X' not in V:
            return ''
        # (1/2)[[X^,T2],T2] of the CC3 response triples equation
        if n2 == 2 and V == {'X'}:
            return ''
        # f(ov) t2 t2: zero for HF orbitals, needed when a one-electron
        # perturbation (finite field) is part of the Fock matrix
        if ALLOW_FT2T2 and n2 == 2 and V == {'f'} and n1 == 0:
            return 'ft2t2'
        return None
    # n3 == 1, n2 == 0
    if V == {'f'}:
        return '' if n1 == 0 else 'fdress'
    if V == {'X'}:
        return '' if n1 == 0 else 'xdress'
    return None

def omega_type(top):
    ys = [(nm, ix) for nm, ix in top['fidx'] if nm == 'y' and len(ix) == 6]
    if not ys:
        return False
    others = [(nm, ix) for nm, ix in top['fidx'] if nm != 'y']
    if len(others) != 1:
        return False
    nm, ix = others[0]
    if nm in ('t', 'x', 'a', 'b', 'c', 'z', 'tr', 'tra', 'trb', 'trc'):
        return False
    return len(ix) >= 2 and all(i in top['sumidx'] for i in ix)

def decide2(nodes, extra, rowfilter):
    """for every node a set of requirement-sets (a DNF over the options
    fdress, xdress, omega): the node is evaluated in CC3 iff all the options
    of one requirement-set are on.  frozenset() = always."""
    res = {}
    kids = {}
    for nd in nodes:
        if nd['parent'] is not None:
            kids.setdefault(tuple(nd['parent']['path']), []).append(nd)
    for nd in nodes:
        facs = []
        p = nd
        while p:
            facs = p['facs'] + facs
            p = p['parent']
        cum = classify(facs, extra)
        top = nd
        while top['parent']:
            top = top['parent']
        om = (rowfilter == 'y' and omega_type(top))
        if rowfilter == 'y' and cum[4] != 3 and not om:
            res[tuple(nd['path'])] = {frozenset()}
            continue
        if nd['haschild']:
            continue
        if any(re.fullmatch(r'i\d+', nm) for nm, k in nd['facs']):
            ok = feasible(cum)
            req = frozenset(['omega']) if om else frozenset()
            res[tuple(nd['path'])] = {req} if ok else set()
            continue
        c = leaf_class(cum)
        if c is None:
            res[tuple(nd['path'])] = set()
        else:
            r = set()
            if c:
                r.add(c)
            if om:
                r.add('omega')
            res[tuple(nd['path'])] = {frozenset(r)}
    for nd in reversed(nodes):
        k = tuple(nd['path'])
        if nd['haschild']:
            acc = set()
            for c in kids.get(k, []):
                acc |= res.get(tuple(c['path']), set())
            res[k] = acc
    return res

def condition(reqs):
    """Fortran logical expression for a DNF, or None if always on"""
    if frozenset() in reqs:
        return None
    if not reqs:
        return '.false.'
    terms = []
    for r in sorted(reqs, key=lambda r: sorted(r)):
        terms.append('(' + '.and.'.join('cc3_' + o for o in sorted(r)) + ')'
                     if len(r) > 1 else 'cc3_' + sorted(r)[0])
    return '.or.'.join(terms)

def patch(fname, outname, extra, rowfilter, text=None):
    lines = (text if text is not None else open(fname).read()).split('\n')
    base = re.search(r'SUBROUTINE\s+(\w+)', ''.join(lines[:3]).replace('\n', ' '), re.I).group(1).lower()
    nodes = nodes_from_calls(base, driver_calls(lines, base), os.path.dirname(outname))
    dec = decide2(nodes, extra, rowfilter)
    blocks = read_stmt_blocks(lines)
    out = []
    pos = 0
    nskip = 0
    ncalls = 0
    callnames = set()
    for (a, b) in blocks:
        out.extend(lines[pos:a])
        st = join_stmt(lines[a:b])
        m = re.match(r'CALL\s+(\w+)\(', st, re.I)
        newl = lines[a:b]
        if m and m.group(1).lower().startswith(base + '_') and not m.group(1).upper().startswith('OFFSET'):
            name = m.group(1).lower()
            suffix = name[len(base) + 1:]
            if re.fullmatch(r'\d+(_\d+)*', suffix):
                path = tuple(int(x) for x in suffix.split('_'))
                callnames.add(path)
                ncalls += 1
                reqs = dec.get(path, set())
                cond = condition(reqs)
                if cond is not None:
                    if cond == '.false.':
                        st2 = 'IF (.not.cc3_on) ' + st
                    else:
                        st2 = 'IF ((.not.cc3_on).or.' + cond + ') ' + st
                    newl = reflow(st2)
                    nskip += 1
        out.extend(newl)
        pos = b
    out.extend(lines[pos:])
    # include
    txt = '\n'.join(out)
    if '#include "tce_cc3.fh"' not in txt:
        txt = txt.replace('#include "tce.fh"', '#include "tce.fh"\n#include "tce_cc3.fh"', 1)
    open(outname, 'w').write(txt)
    missing = [n['path'] for n in nodes if tuple(n['path']) not in callnames]
    print('%s: %d header nodes, %d calls, %d wrapped, %d nodes without call' % (
        fname, len(nodes), ncalls, nskip, len(missing)))
    return missing

JOBS = [
    ('ccsdt/ccsdt_t3.F', [], 'all'),
    ('eomccsdt/eomccsdt_x3.F', [], 'all'),
    ('response/ccsdt_o3.F', [], 'all'),
    ('ccsdt_lambda/ccsdt_lambda1.F', [1], 'y'),
    ('ccsdt_lambda/ccsdt_lambda2.F', [2], 'y'),
    ('ccsdt_lambda/ccsdt_lambda3.F', [3], 'y'),
    ('ccsdt_alpha_offdiag/ccsdt_lr_alpha_offdiag.F', [], 'y'),
    # quadratic response (beta): third derivative terms, Lambda(1) equation
    ('ccsdt_beta/ccsdt_lr_beta_1.F', [], 'y'),
    ('ccsdt_beta/ccsdt_lr_beta_2.F', [], 'y'),
    ('ccsdt_beta/ccsdt_lr_beta_3.F', [], 'y'),
    ('ccsdt_beta/ccsdt_lr_beta_4.F', [], 'y'),
    ('ccsdt_yr/ccsdt_y_tr1.F', [1], 'y'),
    ('ccsdt_yr/ccsdt_y_tr2.F', [2], 'y'),
    ('ccsdt_yr/ccsdt_y_tr3.F', [3], 'y'),
    ('ccsdt_eta/ccsdt_eta1.F', [1], 'y', {'f': 'o'}),
    ('ccsdt_eta/ccsdt_eta2.F', [2], 'y', {'f': 'o'}),
    ('ccsdt_eta/ccsdt_eta3.F', [3], 'y', {'f': 'o'}),
    ('eomccsdt/eomccsdt_y1.F', [1], 'y'),
    ('eomccsdt/eomccsdt_y2.F', [2], 'y'),
    ('eomccsdt/eomccsdt_y3.F', [3], 'y'),
]

if __name__ == '__main__':
    # usage: cc3_toggle_gen.py <src/tce dir> [git revision with the CCSDT originals]
    import subprocess
    top = sys.argv[1]
    rev = sys.argv[2] if len(sys.argv) > 2 else 'tce-imaginary-response'
    for job in JOBS:
        f, extra, rf = job[:3]
        RENAME.clear()
        ALLOW_FT2T2 = (f == 'ccsdt/ccsdt_t3.F')
        if len(job) > 3:
            RENAME.update(job[3])
        orig = subprocess.run(['git', 'show', '%s:src/tce/%s' % (rev, f)], cwd=top,
                              capture_output=True, text=True, check=True).stdout
        patch(f, top + '/' + f, extra, rf, text=orig)

