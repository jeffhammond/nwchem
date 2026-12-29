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
* SCF and TCE thresholds 1e-13, spherical 6-31+G, C1, all electrons,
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

CN (UHF, very polarizable, beta ~ 245) is not converged by this fit: the
correlation energy varies by 0.02 Eh over |F|<=0.03 so h=0.006 is too large
(K=4 and K=5 differ by 4e-3; CCSD gives 244.6763 vs QR 244.6786).  Use the
earlier 3-step Richardson on total energies (h=0.002/0.004/0.008):

| system | model | FF Richardson | QR | diff |
|---|---|---|---|---|
| CN | CCSD | 244.678648 | 244.678612 | 3.7e-5 |
| CN | CC3 | 238.143426 | 238.143413 | 1.3e-5 |
| CN | CCSDT | 246.896434 | 246.896446 | -1.1e-5 |

(relative 1e-7 or better).  A smaller h with the fit was not tried.  alpha_zz
agrees to 1e-7 or better throughout.

## Notes

* UHF CN QR beta needs `global 3500 mb` (600 mb fails in `ga_create`).
* The TCE SCF dipole print omits the electron charge in its dipole
  integrals (HF prints 2.5259 vs ~0.79 physical).  `tce:ffield` accounts for
  this; the print itself is not changed.
