# CC3 in NWChem TCE by toggling the CCSDT code

Branch `tce-cc3` (based on `tce-imaginary-response`).  Nothing was pushed.

## What was done

`set tce:cc3 T` (model `ccsdt`) switches the CCSDT code into CC3 while T3 stays
stored.  The T1-transformed perturbation acting on T3 and the
(1/2)[[X^,T2],T2] term are kept in the triples row of the response equations
(both needed to match Dalton; `set tce:cc3xdress F` removes the first one,
for experiments).  The switches are read in `tce_init` and live in the common block of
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
* or (response only, `cc3xdress`, default on) one T3-type factor with the
  perturbation X and any number of T1 (T1-transformed X);
* or (response only) two T2-type factors and the perturbation X, no T3 --
  the (1/2)[[X^,T2],T2] term that DALTON's CC3 response triples equation
  contains (cc3_xi_cont.F: <L3|[X,T3]|HF> + <L3|[[X,T2],T2]|HF> + ...).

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
| LiH static alpha_zz | 12.955919887711 | 12.9559198881 | -4e-10 |
| HF/cc-pVDZ static alpha_xx | 1.596147134690 | 1.59614713469 | < 1e-11 |
| HF/cc-pVDZ static alpha_zz | 4.184931060828 | 4.18493106082 | < 1e-11 |
| LiH EOM A1 root 1 | 0.102005827277 | 0.102005827287 | 1e-11 |
| LiH EOM A1 root 2 | 0.2442744743 | 0.244274474344 | ~1e-10 |
| LiH EOM A1 root 3 | 0.3073845470 | 0.30738454708 | ~1e-10 |

For scale: CCSDT static alpha_zz 12.9610267; without the (1/2)[[X^,T2],T2]
term and with the dressed X, NWChem gave 12.9559231 (3e-6 off); with a bare X
and without that term, 12.9559945.

The Dalton excitation energies above need `.TOLSC 1.0D-12` in `*CCEXCI`: the
default self-consistency threshold (1e-4) for the omega-dependent CC3
eigenvalue problem leaves errors of about 1e-6 (earlier Dalton roots
0.1020084408, 0.2442804419, 0.3073875755 were that artifact).  The
HF/cc-pVDZ static polarizability comparison (Dalton xx=yy 1.59614713469,
zz 4.18493106082) with the final build was NOT completed.

An independent dense determinant-space implementation of CC3 (sandbox, not in
the repository) reproduces the CCSD/CC3/CCSDT energies, the EOM-CC3 roots
(0.102005827224, 0.244274474395, 0.307384547086) and, by finite field, the
static alpha with the (1/2)[[X^,T2],T2] term (12.9559198898, noise ~5e-9).

Finite-difference Jacobian test (`set tce:cc3jactest T`, subroutine
`cc3_jactest.F`): J*T versus [Omega(T(1+d)) - Omega(T(1-d))]/(2d) with
d = 1e-4, LiH/4-31G, cc3 on: the difference norm is 1.5e-14 (row 1),
4.8e-13 (row 2), 2.0e-13 (row 3) against |J*T| = 5.2e-4, 2.3e-1, 1.4e-3.  The
toggled Jacobian is therefore the exact derivative of the toggled CC3
equations, rows 1-3.

### CCSDT unchanged with the toggle off

* `tce_ccsdt_imag_alpha_h3` (1 process): energies and alpha(i*omega) agree
  with the reference .out to 1e-10 (last digit and sign of zero only).
* `tce_polar_ccsdt_small` uses 2eorb, which is broken with CCSDT and above
  (`hashv2: key not found` in the Lambda part: the 2eorb integral layout is
  swapped back before Lambda).  This is independent of CC3; the main branch
  ignores 2eorb for CCSDT and higher with a warning.  No CC3 input uses 2eorb.

### Not done

* Real- and imaginary-frequency comparisons against the Cauchy-moment
  series (H2O/cc-pVDZ reference moments were computed, DALTON static
  alpha = 6.93491738357, 3.15223029314, 5.22038638058 for xx, yy, zz and
  E = -76.2430351307, but not yet run in NWChem).
* Open-shell CC3 versus CFOUR.
