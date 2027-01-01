# CC3 in NWChem TCE by toggling the CCSDT code

Branch `tce-cc3` (based on `tce-imaginary-response`).  Nothing was pushed.

## What was done

The model `cc3` in the `tce` block (like `ccsd`, `ccsdt`) switches the CCSDT code into CC3 while T3 stays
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

### Quadratic response (first hyperpolarizability beta)

The same generator now covers the quadratic-response terms:
`ccsdt_lr_beta_1..4` (third derivative of the Lagrangian), `ccsdt_eta1..3`
(eta(1), the dipole in place of the Fock matrix), `ccsdt_y_tr1..3` (Lambda(0)
second derivative along T(1)) and the left Jacobian `eomccsdt_y1..3` used
to solve for Lambda(1).  Tensor names `tr, tra, trb, trc` are amplitude
factors, and in the eta routines `f` is the perturbation (`RENAME` in the
generator).  Terms containing a rank-3 Lambda are filtered with the same
rules as for the Lambda equations.

At omega != 0 the Lambda(1) right-hand side of the CCSDT code also has the
terms `-omega * Lambda0(3) . X(1,2)` (`ccsdt_qr_ly3x1`, `ccsdt_qr_ly3x2`) and
the Lambda0(3).dOmega(1,2) terms of `ccsdt_qr_y_tr2x`.  They are the first-order
forms of the terms proportional to the CCSDT residual that the CCSDT Lambda
equations do not carry explicitly, and CC3 has no such terms: they are
skipped when `cc3_on` (keeping them, or switching on `cc3_omega`, gives
beta_zzz = -1567.35 instead of -1630.13 for LiH EOPE at omega = 0.05).
The corresponding Lambda0(2).X(1) term (`ccsd_qr_ly2x1`) stays.

DALTON CC3 (*CCQR, unrelaxed, all electrons) against NWChem, LiH/4-31G
(c2v, geometry above) and HF/cc-pVDZ (R = 1.7328795 bohr), tce thresh 1e-11
(the DALTON print has 8 significant digits, all of which agree):

| case | component | NWChem | DALTON |
|---|---|---|---|
| LiH static | zzz | -1040.380495117 | -1040.3805 |
| LiH static | xxz | -639.974914008 | -639.97491 |
| LiH SHG 0.02 | zzz / xxz / zxx | -1268.831016925 / -718.066733486 / -740.939273531 | -1268.8310 / -718.06673 / -740.93927 |
| LiH EOPE 0.05 | zzz / xxz / xzx | -1630.131302682 / -807.189956757 / -864.193037077 | -1630.1313 / -807.18996 / -864.19304 |
| LiH OR 0.05 | zzz / xxz / zxx | -1630.131302682 / -864.193037077 / -807.189956757 | -1630.1313 / -864.19304 / -807.18996 |
| HF static | zzz / xxz | 13.038572161 / 2.165991809 | 13.038572 / 2.1659918 |
| HF SHG 0.05 | zzz / xxz / zxx | 13.579719191 / 2.370179457 / 2.207365581 | 13.579719 / 2.3701795 / 2.2073656 |

Frequency-dependent CC3 alpha (symmetric, `lineresp`) against the DALTON
Cauchy series for LiH/4-31G: alpha_zz(0.02) = 13.338031367 (series
13.3380313698).

HF, d-aug-cc-pVDZ (r = 1.7328 bohr, spherical, frozen core, the doubly
augmenting exponents zeta1**2/zeta0 unrounded: see
https://github.com/MolSSI-BSE/basis_set_exchange/issues/390), SHG, against
Table II of O'Neill, Kallay, Gauss, J. Chem. Phys. 127, 134109 (2007):
| omega | component | NWChem CC3 | DALTON CC3 | paper CC3 |
|---|---|---|---|---|
| 0 | zzz | -8.228326310 | -8.2283264 | -8.2283 |
| 0 | xxz = zxx | -0.494236696 | -0.49423679 | -0.4942 |
| 0.05 | zzz | -8.670599894 | -8.6706000 | -8.6706 |
| 0.05 | xxz | -0.649812380 | -0.64981247 | -0.6498 |
| 0.05 | zxx | -0.523522380 | -0.52352245 | -0.5235 |
| 0.075 | zzz | -9.275552702 | -9.2755528 | -9.2169 |
| 0.075 | xxz | -0.902618010 | -0.90261812 | -0.8742 |
| 0.075 | zxx | -0.561137671 | -0.56113776 | -0.5283 |
| 0.1 | zzz | -10.235537885 | -10.235538 | -10.2355 |
| 0.1 | xxz | -1.416931539 | -1.4169317 | -1.4169 |
| 0.1 | zxx | -0.614662424 | -0.61466251 | -0.6147 |

(NWChem run with tce thresh 1e-8; DALTON `.FREEZE 1 0`, `.THRLEQ 1e-9`.)
NWChem and DALTON agree at every point.  The paper agrees with both except
for its omega = 0.075 CC3 row, which is also off the smooth omega**2/omega**4
trend of its own CCSD and CCSDT columns (the NWChem and DALTON values fit
that trend), so that row of the table looks erroneous.  CCSDT (same code,
tce:cc3 off) against the paper: omega = 0: zzz -8.327357924 (paper -8.3274),
xxz -0.543003571 (-0.5430); omega = 0.05: zzz -8.774008474 (-8.7740), xxz
-0.701963832 (-0.7020), zxx -0.573841320 (-0.5738).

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
