# TCE: correct CCSDT quadratic-response β at nonzero frequency

Branch `tce-qr-ccsdt-dynamic-beta`, stacked on `tce-qr-dynamic-beta` (CCSD dynamic β).

## Summary

CCSDT quadratic-response β (SHG, EOPE, OR, static) was wrong for ω ≠ 0 and, to a
smaller degree, for ω = 0 in some components. The cause was the hand-coded
`lr_beta_1..3` contraction routines (2008). They are replaced by routines generated
from the CC algebra with the TCE generator (`tce.py`), matching how the CCSD QR code is
produced. `lr_beta_4` was already correct.

## Code changes

1. **Generator fixes (`src/tce/tce.py`).** A `previousratio` regression in the factor
   comparison was fixed. The generator now emits hash-table block access
   (`GET_HASH_BLOCK` / `ADD_HASH_BLOCK`), two-pass `OFFSET_` routines and
   `TCE_RESTRICTED_n` calls, as the other generated TCE code does.
2. **Generator driver (`src/tce/ccsdt_qr_gen/`).** The script that derives the CCSDT QR
   terms from the CC equations.
3. **Regenerated `ccsdt_lr_beta_1..4`** (`src/tce/ccsdt_beta/`), the makefile, and a
   comment in `ccsdt_qr_beta.F`. The six orderings of the frequencies are still
   averaged in `ccsdt_qr_beta.F`.
4. **First-order T reuse.** CCSD-LR and CCSDT-LR T(1) amplitudes are reused by QR instead
   of being recomputed.
5. **Symmetry.** CCSDT QR now works with point-group symmetry.
6. **Λ convergence.** Lambda convergence tested the *squared* residual norm against the
   threshold, so Λ converged to roughly the square root of the requested accuracy. It now
   tests the norm (CCSD, CCSDT, CCSDTQ Lambda drivers). This also affected the old
   QA reference values.
7. **Cleanup.** Unused `ccsdt_lambda_o*` routines removed.
8. **QA.** New tests `tce_hyperpolar_ccsdt_shg` and `tce_hyperpolar_ccsdt_eope`
   (HeH⁺, 6-31G). Both references were updated to converged values:
   - SHG β(Z,Z,Z): −3.820279684 → −3.820300204
   - EOPE β(Z,Z,Z): −3.758568506 → −3.758586512

   These match DALTON CCSD quadratic response on the identical HeH⁺ 6-31G input
   (−3.8203002 and −3.7585865). For HeH⁺ (2 electrons), CCSDT is exact, so CCSD and
   CCSDT agree. The old values came from the squared-norm Λ convergence.
   The tests need a build with `CCSDTLR=1 CCSDTQ=1`.

## Validation

**1. 3-electron systems (CCSDT = FCI), DALTON-validated FCI β.** 28 cases at cc-pVDZ and
28 at aug-cc-pVDZ (static, SHG, EOPE, OR). After the fix all agree with the FCI
reference to about 1e-9 relative. The hardest case (scalene H₃, aug, SHG 0.0656) needed
`maxiter 2000` and `thresh 1e-13` (max relative error 6.1e-11).

**2. CH⁺ against O'Neill, Kállay and Gauss [1] (Table I).**
Olsen basis [3], spherical d (5d), R = 2.13713 bohr, all electrons correlated, SHG β in au. Frequencies ω in au; the FCI excitation energy to ¹Π is 0.1187. β_zzz:

| ω | NWChem CCSD | paper CCSD | NWChem CCSDT | paper CCSDT |
|---|---|---|---|---|
| 0     | −12.189202 | −12.1892 | −12.101260 | −12.1013 |
| 0.025 | −12.416062 | −12.4161 | −12.330944 | −12.3309 |
| 0.050 | −13.132477 | −13.1325 | −13.057497 | −13.0575 |
| 0.100 | −16.646007 | −16.6460 | −16.652754 | −16.6528 |

β_xxz and β_zxx (NWChem vs paper; "—" = not computed in NWChem):

| comp. | ω | NWChem CCSD | paper CCSD | NWChem CCSDT | paper CCSDT | paper FCI |
|---|---|---|---|---|---|---|
| xxz | 0     | 0.033479 | 0.0335  | 0.528911  | 0.5289  | 0.5675  |
| xxz | 0.025 | −0.785685 | −0.7857 | −0.190646 | −0.1906 | −0.1434 |
| xxz | 0.050 | −7.575554 | −7.5756 | — | −6.2612 | −6.1139 |
| zxx | 0     | 0.033479 | 0.0335  | 0.528911  | 0.5289  | 0.5675  |
| zxx | 0.025 | 0.243087 | 0.2431  | 0.770729  | 0.7707  | 0.8105  |
| zxx | 0.050 | 1.059929 | 1.0599  | — | 1.7108  | 1.7540  |
| zxx | 0.100 | 15.897729 | 15.8977 | — | 18.4551 | 18.2797 |

Basis note: the Olsen et al. paper prints 4231.61 for the first C s exponent; the inputs use
4232.61 (Dunning DZP / NWChem library value). This is believed not to matter.

The paper also tabulates CC3 and CCSDTQ; CCSDT differs from FCI by the expected
higher-excitation amount. Energies (NWChem, Olsen basis, spherical): CCSD total
−38.015754434 Eh, CCSDT total −38.017579470 Eh.

The paper uses spherical d for β. With Cartesian d (6d) the CCSDT β_zzz(0) is −12.2337
instead, so the harmonics convention matters when comparing to [1]. (The α paper [2]
used the Cartesian convention: NWChem reproduces its α_zz CCSD 8.2688166 and CCSDT
8.3263311.)

**3. CCSD against independent codes.** NWChem, DALTON and CFOUR's own CC code agree on
CCSD energies, α and β to every printed digit for CH⁺ and HF.

**4. HF against [1] (Table II), frozen core, spherical d, R = 1.7328 bohr.**
Basis: aug-cc-pVDZ plus an extra diffuse shell per angular momentum with exponent
ζ_min²/ζ_next (the "formula" d-aug basis that DALTON and MRCC generate): F s 0.024962476,
p 0.020825124, d 0.131278049; H s 0.007249734, p 0.027346630. NWChem's library
`d-aug-cc-pvdz` uses rounded published exponents that differ from this by 1e-3 to 2e-3
relative; that difference is large enough to matter at the printed precision (CCSDT
β_zzz with the library basis at R = 1.7328: −8.32455, −8.77100, −9.38171). The test inputs
use the exact, unrounded exponents and say so in a comment.
SCF total energy −100.033642490 Eh; nuclear repulsion 5.193905817 Eh.
β_zzz in au:

| ω | NWChem CCSD | DALTON CCSD | paper CCSD | paper CCSDT |
|---|---|---|---|---|
| 0     | −8.635364 | −8.6353642 | −8.6354 | −8.3274 |
| 0.05  | −9.091081 | −9.0910808 | −9.0911 | −8.7740 |
| 0.075 | −9.714313 | (run, not tabulated) | −9.7143 | −9.3850 |

NWChem CCSD β_xxz: −0.687767 (ω=0), −0.860193 (0.05); β_zxx(0.05) −0.722058
(paper −0.6878, −0.8602, −0.7221). CCSD total energy −100.260084678 Eh.
NWChem CCSDT for HF at exactly this geometry is still running. At R = 1.7328795 NWChem
CCSDT β_zzz = −8.329195647, −8.775973055, −9.387116812 (ω = 0, 0.05, 0.075).

**5. α.** NWChem CCSD α (static and dynamic) agrees with DALTON and CFOUR's own CC code
for HF and CH⁺. CH⁺ α (Cartesian, matches [2]): CCSD α_zz 8.2688166, CCSDT 8.3263311.
CCSDT α at ω > 0 is computed with a separate `tce:afreq` run.

## Not yet done / caveats

- NWChem CCSDT for HF at R = 1.7328 is still running (CCSD at this geometry matches [1]).
- An nvfortran cross-check of the CCSDT results on a second machine is in progress.
  Everything above was run with gfortran.
- The full `tce_*` QA suite (with `CCSDTLR CCSDTQ EACCSD IPCCSD MRCC_METHODS`) has not
  yet been rerun on this branch.
- CFOUR and DALTON have no CCSDT quadratic response, so CCSDT is validated against FCI
  (3-electron systems) and the published CH⁺ values, not against another CCSDT code.

## References

1. D. P. O'Neill, M. Kállay and J. Gauss, "Calculation of frequency-dependent
   hyperpolarizabilities using general coupled-cluster models",
   J. Chem. Phys. **127**, 134109 (2007). doi:10.1063/1.2770714
2. M. Kállay and J. Gauss, "Calculation of frequency-dependent polarizabilities using
   general coupled-cluster models", J. Mol. Struct. (THEOCHEM) **768**, 71 (2006).
   doi:10.1016/j.theochem.2006.05.021
3. J. Olsen, A. M. Sánchez de Merás, H. J. Aa. Jensen and P. Jørgensen,
   Chem. Phys. Lett. **154**, 380 (1989) (CH⁺ basis).
4. T. H. Dunning, J. Chem. Phys. **90**, 1007 (1989); D. E. Woon and T. H. Dunning,
   J. Chem. Phys. **100**, 2975 (1994) (cc-pVDZ / aug-cc-pVDZ).
