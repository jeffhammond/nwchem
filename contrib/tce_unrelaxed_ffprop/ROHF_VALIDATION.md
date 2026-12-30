# ROHF validation: CCSD and CCSDT static alpha and beta

System: CH radical (doublet), ROHF, 6-31G spherical, R(CH)=2.12 bohr along z,
C1, all electrons.  SCF threshold 1e-13, TCE threshold 1e-14, `io ga`.
With a ROHF reference TCE has f_ov != 0; both the response code and
`tce:ffield` handle this.

## Response (QR/LR) against fixed-orbital finite field

LR: `tce:lineresp/leftresp`, `afreq 0`, `shgfreq 0`, `respaxis F F T`.
FF: `ffprop.py --fit --correlation --npoints 5 --steps 0.006` (see
`BETA_VALIDATION.md`).

| model | quantity | finite field | response | diff |
|---|---|---|---|---|
| CCSD | alpha_zz | 13.208651028 | 13.208651028 | <1e-9 |
| CCSD | beta_zzz | -81.151698694 | -81.151698777 | 8e-8 |
| CCSDT | alpha_zz | 13.246727496 | 13.246727496 | <1e-9 |
| CCSDT | beta_zzz | -81.088498974 | -81.088499000 | 3e-8 |

## Ground-state energy against CFOUR

CFOUR cannot do ROHF-CCSD response ("ROHF Hessian calculations not possible
for CALCLEVEL CCSD"), and its `ZFIELD` re-converges the SCF in the field
(orbital-relaxed), so it cannot give fixed-orbital finite-field values.  It is
used for the ROHF energies only (basis digits copied from CFOUR's GENBAS;
with the rounded library digits the energies differ by 3.3e-8):

| model | NWChem | CFOUR | diff |
|---|---|---|---|
| CCSD | -38.316534487916066 | -38.316534487916 (ECC) | <1e-12 |
| CCSDT | -38.317565634349435 | -38.317565634349 (VCC) | <1e-12 |

(CFOUR ROHF-CCSDT works with `CC_PROG=VCC`; ECC and NCC fail.)

## Not covered

ROHF CC3 (non-HF reference: the CC3 dressing assumes f_ov = 0), dynamic
beta, other ROHF systems.
