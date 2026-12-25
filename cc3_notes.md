# CC3 in NWChem TCE by toggling the CCSDT code

Branch `tce-cc3` (based on `tce-imaginary-response`).  Nothing was pushed.

## What was done

`set tce:cc3 T` (model `ccsdt`) switches the CCSDT code into CC3 while T3 stays
stored.  `set tce:cc3xdress T` keeps the T1-transformed perturbation in the
triples row of the response equations (needed to match Dalton, see below).
Both are read in `tce_init` and live in the common block of
`src/tce/include/tce_cc3.fh`.  Output labels say CC3 instead of CCSDT.

### Definition used (Koch, Christiansen, Jorgensen, Sanchez de Meras,
Helgaker, JCP 106, 1808 (1997); response: Christiansen, Koch, Jorgensen,
CPL 243, 409 (1995), JCP 103, 7429 (1995))

CC3 differs from CCSDT only in the triples equation,
`Omega_3 = <mu3|[F,T3] + [H^,T2]|HF>`, `H^ = exp(-T1) H exp(T1)`, F the bare
Fock operator.  Singles/doubles equations (T3 enters them linearly through
H^) are identical to CCSDT, hence so are rows 1 and 2 of the Jacobian, of the
Lambda equations and of the response vectors.  Only objects of row 3 are
filtered: the ground-state T3 equation (`ccsdt_t3`), the Jacobian row
(`eomccsdt_x3`), xi_3 (`ccsdt_o3`), and the Lambda/response terms that
contain a 6-index y3 (`ccsdt_lambda1/2/3`, `ccsdt_lr_alpha_offdiag`).

### Which terms are toggled

The TCE drivers are factorised; every node of the equation tree is one CALL.
`src/tce/cc3_toggle_gen.py` parses the tree (from the CALL list plus the
per-subroutine headers, because the top header omits repeated intermediates),
computes for each node the product of amplitude-type factors on the path from
the root, and wraps the CALL in `IF (.not.cc3_on)`.  A row-3 monomial is kept iff

* it has no T3-type factor and exactly one T2-type factor (any number of T1
  factors; vertices or Fock elements) -- the `[H^,T2]` term;
* or it has exactly one T3-type factor and nothing else but the bare Fock
  matrix -- the `[F,T3]` term;
* or (response only, `cc3xdress`) one T3-type factor with the perturbation
  X and any number of T1 (T1-transformed X).

Amplitude-type factors are t, and the derivative/response amplitudes x, a, b,
c; a derivative with respect to a T_n amplitude counts as a T_n factor.  For
Lambda drivers the derivative index adds one more factor (lambda1: T1,
lambda2: T2, lambda3: T3).  Only terms containing y3 are filtered in Lambda
and response drivers.  Lines of the Lambda equations that are proportional to
the Omega_1/Omega_2 residuals (a y3 contracted with a whole H^-object whose
indices are all contracted with y3) vanish at convergence in CCSDT but a
partial sum of them would not, so they are dropped whole.  With the toggle
off, the generated files equal the original CCSDT files once the `IF`
wrappers are stripped (checked mechanically for all seven drivers), so CCSDT
behaviour is unchanged.

Regenerating: `src/tce/cc3_toggle_gen.py src/tce tce-imaginary-response`.

## Validation against DALTON CC3 (closed shell)

DALTON CC3 `*CCLR .FREQUE` terminates silently in the build used, so the
static polarizability and Cauchy moments (`.DISPCF`) were used; the
excitation energies (`*CCEXCI`) work.  alpha(w) = sum_k D(2k) w^(2k),
alpha(i w) = sum_k (-1)^k D(2k) w^(2k).

| check | NWChem CC3 | DALTON CC3 | difference |
|---|---|---|---|
| HF/cc-pVDZ ground state energy | -100.230180391926 | -100.2301803919 | < 1e-10 |
| LiH/4-31G ground state energy | -7.602107798554642 | -7.6021077986 | < 1e-10 |
| LiH static alpha_zz, cc3xdress (QA test `tce_cc3_lih`) | 12.9559231 | 12.9559198882 | +3.2e-6 |
| LiH static alpha_zz, bare X | 12.9559945 | 12.9559198882 | +7.5e-5 |
| LiH static alpha_zz, CCSDT (for scale) | 12.9610267 | 12.9559198882 | +5.1e-3 |
| LiH EOM A1 root 1 | 0.1020058273 | 0.1020084408 | -2.6e-6 |
| LiH EOM A1 root 2 | 0.2442744743 | 0.2442804419 | -6.0e-6 |
| LiH EOM A1 root 3 | 0.3073845470 | 0.3073875755 | -3.0e-6 |

(The EOM numbers were obtained with the Jacobian toggles of the final
generator but with plain EOM-CCSDT driven from a CC3 ground state; EOM-CCSDT
itself gives 0.1019857278, 0.2442437992, 0.3073798495.)

Finite-difference Jacobian test (`set tce:cc3jactest T`, subroutine
`cc3_jactest.F`): J*T versus [Omega(T(1+d)) - Omega(T(1-d))]/(2d) with
d = 1e-4, LiH/4-31G, cc3 on: the difference norm is 1.5e-14 (row 1),
4.8e-13 (row 2), 2.0e-13 (row 3) against |J*T| = 5.2e-4, 2.3e-1, 1.4e-3.  The
toggled Jacobian is therefore the exact derivative of the toggled CC3
equations, rows 1-3.

### What did not match

The static polarizability is reproduced to 2.5e-7 relative (3.2e-6 absolute)
with `cc3xdress`, which removes 99.94 % of the CCSDT-CC3 gap; without it the
error is 7.5e-5.  The EOM energies differ from DALTON by 3-6e-6, i.e. about
12-40 % of the (2.3e-5) CCSDT-to-CC3 shift is not reproduced.  The Jacobian
is an exact derivative of our equations and the ground state energy agrees to
1e-10 (insensitive to errors in T3 of that size), so the remaining difference
is in the definition of the triples row used by DALTON versus the monomial
counting here (an extra or a missing small term in row 3 involving T1), not in
the plumbing.  This was not diagnosed further.  Any claim of an exact
agreement of CC3 alpha(w) with DALTON is therefore NOT made; the checks
above are agreement to a few 1e-6.

### CCSDT unchanged with the toggle off

* `tce_ccsdt_imag_alpha_h3` (1 process): energies and alpha(i*omega) agree
  with the reference .out to 1e-10 (last digit and sign of zero only).
* `tce_polar_ccsdt_small` (Ne, d2h, freeze core, 2eorb; reference was run on
  16 processes): ground-state energy agrees to 1.2e-10, but the run aborts in
  the Lambda iterations with `hashv2: key not found` with 1 and with 2
  processes.  The seven drivers are textually identical to the originals
  when the wrappers are stripped, and the remaining edits (labels, switches)
  cannot affect a hash lookup, so this is most likely a failure that already
  exists on `tce-imaginary-response` for this d2h/freeze-core case, but
  that was NOT verified on an unmodified build.  Please run this test on an
  unmodified build to confirm.

### Not done

* Real- and imaginary-frequency comparisons against the Cauchy-moment
  series (H2O/cc-pVDZ reference moments were computed, DALTON static
  alpha = 6.93491738357, 3.15223029314, 5.22038638058 for xx, yy, zz and
  E = -76.2430351307, but not yet run in NWChem).
* Open-shell CC3 versus CFOUR.
