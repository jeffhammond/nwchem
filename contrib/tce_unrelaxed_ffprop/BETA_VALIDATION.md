# Validating quadratic-response beta against fixed-orbital finite field

Static beta_zzz from the TCE quadratic response (QR) code compared with
third derivatives of the energy from `set tce:ffield` (fixed orbitals,
physical coupling H = H0 - F.mu), driven by `ffprop.py`.  Convention:
beta = -d3E/dF3 = d2mu/dF2, alpha = -d2E/dF2.

## Method

    ffprop.py in.nw --fit --correlation --npoints 5 --steps 0.006 \
        --props alpha_zz beta_zzz --run "<runner>" --workdir <dir>

* `--fit`: exact odd/even polynomial fit through E(+-k h), k=1..K, with K
  coefficients per parity (K=5, h=0.006), instead of 3-point Richardson.
* `--correlation`: fit the correlation energy.  The reference energy is
  exactly linear in F with fixed orbitals, so alpha and beta are unchanged,
  while the rounding noise (about 1e-12 on E ~ -100 Eh, divided by 2h^3)
  is roughly 1e3 smaller.
* SCF threshold 1e-13, TCE threshold 1e-13 (1e-14 for CN), spherical 6-31+G, C1, all electrons,
  `io ga`.
* LR: `tce:lineresp/leftresp/respaxis F F T`, `afreq 0`, `shgfreq 0`.

Step-size findings (HF, CCSD): h=0.02,K=4 off by 2.5e-4; h=0.01,K=6 off by
2e-7 (truncation); 3-point Richardson on total energies ~1e-5 (noise).

## Geometries (bohr)

HF r=1.7328; H2O O(0,0,0), H(0,+-1.4306,-1.1076); CN r=2.2145, UHF doublet.

## Results (beta_zzz, a.u.)

| system | model | FF fit (h=0.006,K=5) | QR | diff |
|---|---|---|---|---|
| HF | CCSD | -15.318826443 | -15.318826422 | 2e-8 |
| HF | CC3 | -15.325486459 | -15.325486468 | 9e-9 |
| HF | CCSDT | -15.336554019 | -15.336554010 | 9e-9 |
| H2O | CCSD | 11.914927777 | 11.914927746 | 3e-8 |
| H2O | CC3 | 11.475144236 | 11.475144204 | 3e-8 |
| H2O | CCSDT | 11.482541711 | 11.482541618 | 9e-8 |

### CN (UHF doublet, beta ~ 245)

CN needs tighter convergence of the TCE iterations.  With TCE `thresh 1e-14`
(SCF stays at 1e-13; 1e-15 does not converge in the SCF), h=0.003, K=7:

| model | alpha_zz FF | beta_zzz FF (K=7) | QR | diff |
|---|---|---|---|---|
| CCSD | 25.422466519 | 244.678611936 | 244.678611890 | 5e-8 |
| CC3 | 25.793754719 | 238.143413694 | 238.143413745 | 5e-8 |
| CCSDT | 26.149236519 | 246.896445888 | 246.896445973 | 9e-8 |

(the K=6 fits agree within 1.5e-7.)  Quadratic response was unchanged by
tightening thresholds to 1e-13 (244.678611890).

Why the step scan mattered, CN CCSD at TCE `thresh 1e-13`:

| h | K | beta_zzz |
|---|---|---|
| 0.006 | 5 | 244.676297 (truncation) |
| 0.0045 | 7 / 6 | 244.678617157 / 244.678602037 (truncation) |
| 0.003 | 5 | 244.678601197 |
| 0.003 | 7 | 244.678610684 |
| 0.0025 | 7 | 244.678609260 |
| 0.002 | 6 | 244.678609800 |

Once truncation is gone the values scatter by ~1e-6 between grids: that is
noise from the TCE convergence (correlation energies differ by ~1e-14 between
thresh 1e-13 and 1e-14, amplified by the fit), not a response-code error.
HF and H2O (beta ~ 10) were run with TCE 1e-13, where the same noise is
below 1e-7.

## Notes

* UHF CN QR beta needs `global 3500 mb` (600 mb fails in `ga_create`).
* The TCE SCF dipole print omits the electron charge in its dipole
  integrals (HF prints 2.5259 vs ~0.79 physical).  `tce:ffield` accounts for
  this; the print itself is not changed.
