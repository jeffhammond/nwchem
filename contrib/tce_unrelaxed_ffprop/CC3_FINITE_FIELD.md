# CC3 in a finite electric field with fixed orbitals

How `tce:ffield` is made to reproduce the standard CC3 linear response
(Christiansen, Koch, Jorgensen, CPL 243, 409 (1995); J. Chem. Phys. 103, 7429
(1995); implemented in DALTON), and why that needs two extra terms in the
CC3 triples equation.  CCSD and CCSDT need nothing extra.

## 1. The question

`set tce:ffield Fx Fy Fz` adds `-F.mu` to the MO Fock matrix `f` and
`-F.mu_el` to the reference energy; the zero-field SCF orbitals are kept.
The finite-field energy E(F) = E0 - mu.F - 1/2 alpha F F - ... then has the
orbital-unrelaxed derivatives that the TCE linear-response code computes
(`tce:lineresp`).  For CCSD and CCSDT this is exact: the T equations are
`<mu| exp(-T) H exp(T) |HF> = 0` for whatever H is supplied, H = H0 + F V
included, and the response equations are their derivatives.

For CC3 the first implementation (field merged into `f`, nothing else
changed) did NOT agree with the response code:

| case | finite field (bare) | linear response | difference |
|---|---|---|---|
| LiH 4-31G, CC3, alpha_zz | 12.955995133 | 12.955919888 (DALTON 12.9559198881) | 7.5e-5 |
| CH radical UHF 6-31G, CC3, alpha_zz | 13.2323606 | 13.2339213 | 1.6e-3 |

while CCSD (6e-7, UHF 9e-8) and CCSDT (7e-7) agreed to the noise of the
finite-difference.  This file records why, and the fix.

## 2. The CC3 model with a perturbation

CC3 keeps the CCSDT singles and doubles equations and approximates the
triples equation:

    <mu3| [F, T3] + [H^, T2] |HF> = 0 ,     H^ = exp(-T1) H exp(T1) .

F is the (bare, T1-undressed) Fock operator; it is the zeroth-order
operator of the triples.  H = H0 + lambda V contains the perturbation V.
The definition has to say where V enters the triples row.  Response theory
(and DALTON) treats V as a perturbation of the whole Hamiltonian that
is transformed with T1 like H, and additionally lets it act on T3 and T2
in the triples row:

    <mu3| [F + V^, T3] + [H^ + V^, T2] + 1/2 [[V^, T2], T2] |HF> = 0 ,

with V^ = exp(-T1) V exp(T1) (all T1 dressing of the one-electron
operator).  The terms `[V^,T3]` and `1/2 [[V^,T2],T2]` are the "T1-dressed X
acting on T3" and "two T2 with X" rules of `cc3_toggle_gen.py` (option
`cc3_xdress`, default on for response).

If V is merged into F and F is taken bare, the model is a different but
equally definable CC3 variant: `[F+V,T3]` with undressed V, and no
`1/2[[V,T2],T2]`.  It differs from the response model by terms with V_ov
(see below).  It is NOT what the response code computes, so the two
differ at order lambda^2 (the polarizability).

Check: response with `set tce:cc3xdress F` (undressed X on T3) gives
12.955991292 for LiH, 4e-6 from the bare finite field (the remaining
difference is the missing `1/2[[V,T2],T2]`, which `cc3xdress F` keeps), and
7e-5 from the default dressed response.

## 3. Which terms are missing: the occupied-virtual block of V

Count excitation levels.  The Fock operator has blocks f_oo, f_vv (level 0)
and f_ov (de-excitation by one).  A product of T amplitudes and one f block
projects on triples only if (level of T's) - (level of f) = 3:

* `f_oo/f_vv * T3`                           (3 + 0)      bare Fock on T3
* `f_ov * T1 * T3`  and  `f_ov * T2 * T2`   (4 - 1)      dressed terms
* `f_oo/f_vv * T1 * T3` would be level 4 and does not occur.

So **all** T1 dressing of a one-electron operator in the triples row, and the
`1/2[[V,T2],T2]` term, are f_ov terms.  The TCE-generated CCSDT triples
routine `ccsdt_t3.F` contains them: the intermediate `i2(h11 p7)_f` is f_ov,
`i1(h11 h1)_ft = t1 * i2(f_ov)` is the T1-dressed f_oo, and
`i1(h11 p4 h1 h2)_ft = t2 * i2(f_ov)` is the f_ov T2 piece of the `T2 T2`
term.

For the unperturbed canonical HF orbitals f_ov = 0 (to the SCF convergence),
so the dressed terms vanish in a field-free CC3 and the standard CC3 drops
them; that is why the toggle code (the `cc3` model) wrapped them in
`IF (.not.cc3_on)` or, for the T1 dressing, behind the experimental option
`cc3_fdress`.  With a field, f_ov = -F mu_ov is nonzero and these terms are
exactly the dressed-V terms of the response model above.  Since f0_ov = 0, no
separation of f0 and V is needed: switching the two terms on gives
`[F + V^, T3] + 1/2[[V^,T2],T2]` with F bare (f0 has no f_ov to dress).

## 4. Implementation

* `src/tce/cc3_toggle_gen.py`: new option `ft2t2` (module flag
  `ALLOW_FT2T2`, used only for `ccsdt/ccsdt_t3.F`): f_ov T2 T2 monomials of the
  ground-state triples residual are evaluated when `cc3_ft2t2` is on.  The
  two affected CALLs in `ccsdt_t3.F` (`ccsdt_t3_1_4_1`, `ccsdt_t3_1_4`) are
  now `IF ((.not.cc3_on).or.cc3_ft2t2) CALL ...`.  Regenerating the other
  toggled files with the new generator reproduces them unchanged (checked).
  Usage: `cc3_toggle_gen.py src/tce master` (the git revision must hold the
  untoggled CCSDT originals).
* `src/tce/include/tce_cc3.fh`: `cc3_ft2t2` added to the common block;
  `tce_init.F` reads rtdb `tce:cc3ft2t2` (default false).
* `src/tce/tce_energy.F`: when `tce:ffield` is set and the model is `cc3`,
  `cc3_fdress` and `cc3_ft2t2` are switched on.  (`cc3_fdress` already existed:
  it keeps `f * T1^m * T3`, which here is the T1-dressed V acting on T3.)
  Nothing else is changed for CCSD, CCSDT, or CC3 without a field.
* Only the ground-state triples residual needs this: the finite-field energy
  needs T amplitudes only; the singles and doubles rows and the energy
  expression use the full `f` (same as CCSDT).

## 5. Results (all fixed-orbital finite field, steps 0.001/0.002/0.004 with a
three-term fit in h^2; LR = `tce:lineresp`, alpha_zz, a.u.)

| system / model | finite field | LR | diff |
|---|---|---|---|
| LiH 4-31G RHF, CCSD | 12.943334380 | 12.943333777 | 6e-7 |
| LiH 4-31G RHF, CCSDT | 12.961027362 | 12.961026675 | 7e-7 |
| CH radical UHF 6-31G, CCSD | 13.209304103 | 13.209304195 | 9e-8 |
| LiH, CC3, field in Fock only (old, bare) | 12.955995133 | 12.955919888 | 7.5e-5 |
| LiH, CC3, response with cc3xdress F | (bare FF) 12.955995133 | 12.955991292 | 3.8e-6 |
| CH UHF, CC3, field in Fock only (old, bare) | 13.2323606 | 13.2339213 | 1.6e-3 |
| LiH, CC3, with `cc3_fdress` + `cc3_ft2t2` | 12.955920489 | 12.955919888 | 6e-7 |
| CH UHF, CC3, with `cc3_fdress` + `cc3_ft2t2` | 13.233921259 | 13.233921262 | 3e-9 |

The LiH CC3 LR value agrees with DALTON CC3 (12.9559198881), so the
finite field now reproduces the standard CC3 response in both the closed-shell
and the open-shell (UHF) code paths.

The finite-difference error (not the code) limits the agreement to ~1e-6 for
LiH; the CH case is more benign (small field dependence).  The three-term
fit removes the h^2 and h^4 terms; steps 0.001-0.004 with energies converged
to 1e-12.

## 6. Limitations

* The agreement shows that the finite-field and response models are the
  same; it validates the open-shell CC3 response code, but only for
  alpha at zero frequency (a static field), and not for CCSDTQ response
  (no CCSDTQ response code, see issue #15).
* f_ov = 0 must hold for the unperturbed orbitals (canonical RHF/UHF); with
  ROHF (non-zero f_ov) the CC3 model would also pick up f0_ov terms and would
  not be the standard CC3.
* Requires `io ga`, no frozen core/virtuals, C1 or a totally symmetric field
  axis (see README.md).
* CC3 for other perturbations (higher-order dressing, e.g. beta by finite
  differences of the field) has not been checked; beta_iii by finite
  differences of the energy is implemented in `ffprop.py` but not validated
  against the quadratic-response code here.
