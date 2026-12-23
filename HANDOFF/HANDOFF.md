# HANDOFF: CCSDT quadratic-response β (branch `tce-qr-ccsdt-dynamic-beta`)

Temporary file. Remove `HANDOFF/` (this file, `PR_ccsdt_qr_report.md`, `logs/`) with a
rebase before merging. Written 2026-12-23.

## Status at disconnect (2026-12-23 ~09:25 kermit time)

- Kermit HF CCSDT test job: 3 of 7 frequencies done (ω = 0, 0.05, 0.075 reproduce the paper
  and the earlier runs), ~1.5 h per frequency, ETA ~15:00-16:00 kermit time. Check
  `/raid/jehammond/qa_kg/tce_oneill_hf_beta_ccsdt/DONE`.
- No jobs are running on the local machine. `/tmp/.../scratchpad` data (inputs, other logs)
  is not durable; everything needed is in `HANDOFF/logs/` and the test inputs.
- Upstream issue filed: nwchemgit/nwchem#1322 (d-aug-cc-pvdz library stores rounded diffuse
  exponents; HF CCSD β comparison with DALTON/CFOUR). Draft text: `~/NWChem/issue_daug_basis.md`.
  Earlier issues: #1318 (CCSD dynamic β), #1319, #1320 (QA).
- The user pushed `tce-qr-ccsdt-dynamic-beta` to `origin` at `a75c78c971`. Local commits made
  after that are NOT pushed: `ab901ef741`, `25919c88f1`, `c9d9e645fd`, `bc1cfc8df2`
  (comments in the test inputs, HANDOFF text). Plus whatever this commit adds.
- Test inputs carry notes: Olsen paper prints 4231.61 for the first C s exponent (inputs use
  4232.61, believed immaterial); HF inputs use the unrounded d-aug exponents because the
  NWChem library `d-aug-cc-pvdz` is rounded (see #1322).
- No reference `.out` has been installed in `QA/tests/*` yet. Not registered in the QA lists.
  The PR report in this directory still lacks the HF CCSDT column from the kermit log and the
  full CH⁺ ω = 0.05 numbers (take them from the CCSDT β test log).

## Where things stand

CCSDT quadratic-response β at ω ≠ 0 is fixed (regenerated `ccsdt_lr_beta_1..4`, Λ
convergence test fix, makefile fix) and validated:
- 3-electron systems (CCSDT = FCI): 28 cases cc-pVDZ + 28 aug-cc-pVDZ agree with DALTON-
  validated FCI β to ~1e-9.
- CH⁺ (Olsen basis, spherical d, R = 2.13713): CCSD and CCSDT β_zzz match O'Neill/Kállay/Gauss
  2007 (J. Chem. Phys. 127, 134109) Table I at ω = 0, 0.025, 0.05, 0.1; β_xxz, β_zxx match
  where run.
- HF (d-aug-cc-pVDZ "formula" basis, frozen core, R = 1.7328): CCSD and CCSDT β_zzz, β_xxz,
  β_zxx match Table II at ω = 0, 0.05, 0.075 (CCSDT), CCSD up to 0.175.
- gfortran (local) and nvfortran (kermit) give identical CCSDT results to all printed digits.
- CH⁺ α (CCSD, CCSDT) matches Kállay–Gauss 2006 Table 1 (Cartesian d).
Full report: `PR_ccsdt_qr_report.md` (PR text; keep references to CFOUR/DALTON/papers only,
never the in-house cross-check code).

## Commits on this branch (top first)

`e5e2f91a71` makefile fix (nonexistent `OFFSET_ccsdt_lr_beta_4_5_3_4_1`; broke clean builds),
`fe83804c19` QA references for HeH⁺ CCSDT SHG/EOPE, `ebc44f5f2f` regenerated terms,
`2d58761328` generator driver, `a49205388f` tce.py fixes, then the CCSD-side work
(`fea233b2dd`, `98c6d107fc`, `c140f9e2ab`, `6a2c346a13`, `9a467c167b`, `124bf08980`,
`d586f7e6b7`, `02642b6677`). Nothing has been pushed upstream. The CCSD branch
`tce-qr-dynamic-beta` should be moved to `02642b6677` (not done).

## New QA tests (inputs committed; reference .out not yet installed)

`QA/tests/{tce_kg_CHplus_alpha_ccsd, tce_kg_CHplus_alpha_ccsdt, tce_okg_CHplus_beta_ccsd,
tce_okg_CHplus_beta_ccsdt, tce_okg_HF_beta_ccsd, tce_okg_HF_beta_ccsdt}/*.nw`.
Paper tables are in `#` comments. Logs from my runs are in `HANDOFF/logs/`:
- `tce_kg_CHplus_alpha_ccsd.out`, `tce_kg_CHplus_alpha_ccsdt.out`, `tce_okg_CHplus_beta_ccsd.out`
  (local gfortran, 1 rank); `tce_okg_CHplus_beta_ccsdt.out`, `tce_okg_HF_beta_ccsd.out`
  (kermit nvfortran, 8 ranks). Check each against the paper comments, then install as
  `QA/tests/<name>/<name>.out` (show the user the reference first).
- **`tce_okg_HF_beta_ccsdt` has no log yet**: it is running on kermit (see below).
- HF ω = 0.2 is deliberately not run: 2ω = 0.4 is above the ¹Π pole (0.378), the CCSD
  response solver hits maxiter. CCSDT tests use thresh 1e-10 (1e-12 / 1e-11 hit maxiter near
  the pole in CH⁺ ω = 0.05 / 0.1).
- Not yet registered in `QA/dotcetests` / `doqmtests*`: CCSD ones can be active; CCSDT and
  HF ones should be commented like the existing `tce_hyperpolar_ccsdt_*` lines (need
  `CCSDTLR=1 CCSDTQ=1`; runtimes are hours).

## Test naming

Tests were renamed after the runs: `chp`->`CHplus`, `oneill`->`okg`, `hf`->`HF`. The logs in
`HANDOFF/logs/` carry the new file names but contain the old `start` names inside; that is fine
(start names need not match the test name). Kermit run directories keep the old names.

## Kermit state

Everything is under `/raid/jehammond` (root FS is full; do not touch `~/NWCHEM/github`,
the user builds there).
- Build tree `/raid/jehammond/tce_ccsdt` (HEAD fe83804c19 plus the makefile fix copied in),
  env `/raid/jehammond/setup_ccsdt.sh`, binary `bin/LINUX64/nwchem` (nvfortran, optimized,
  `CCSDTLR CCSDTQ EACCSD IPCCSD MRCC_METHODS`). Use `NWCHEM_MODULES="smallqm tce"` for faster
  builds. Runtime needs `LD_LIBRARY_PATH=/opt/nvidia/hpc_sdk/Linux_x86_64/26.3/compilers/lib`.
- Running (nohup, independent of any session): `/raid/jehammond/qa_kg/tce_okg_HF_beta_ccsdt/`
  (8 ranks, cores 164-171, started 2026-12-23 04:46 kermit time, ~1.2-1.5 h per frequency,
  7 frequencies; ETA ~13:00-15:00 kermit time). Done when `DONE` exists; output
  `tce_oneill_hf_beta_ccsdt.out` (old name; the test was renamed afterwards). A trailing `cache_put_flush assert` MPI warning is harmless.
- Finished: `/raid/jehammond/qa_kg/{tce_oneill_chp_beta_ccsdt,tce_oneill_hf_beta_ccsd}` (old names),
  `/raid/jehammond/hf28_run/*` (HF CCSDT all axes at 0, 0.05, 0.075 and dynamic α).

## Remaining work

1. When the kermit HF CCSDT log finishes: verify against the Table II comments in the input,
   copy to `HANDOFF/logs/` and `QA/tests/tce_okg_HF_beta_ccsdt/`.
2. Install the `.out` references (after the user has seen them), register tests, commit.
3. Fill the HF CCSDT column and the CH⁺ ω = 0.05 xxz/zxx and ω = 0.1 zxx CCSDT numbers into
   `PR_ccsdt_qr_report.md` (CH⁺ ω = 0.1 CCSDT: zzz −16.652754112, zxx 18.455069651,
   xxz −10.566831244; the CCSDT β test log has the ω = 0.05 values).
4. Run the full 59-test `tce_*` QA (skip `tce_eomccsd_dplot`, `tce_vdw`) plus the new tests
   on both machines with `CCSDTLR CCSDTQ EACCSD IPCCSD MRCC_METHODS` defined. Not done.
5. Wiki PR #47 (nwchemgit/nwchem-wiki) text still says "CCSDT β is static only".
6. Fix or guard `tr1_restart_save` for index > 9 with multiple `afreq`.
7. Run bandit/flake8 on `tce.py` and `src/tce/ccsdt_qr_gen/`.
8. Optional: CN α (Kállay–Gauss Table 2, open shell) not attempted; H₂O d-aug comparison not started.

## Working rules the user set

Only the user pushes; name the remote (`origin` = the user's fork) and never push to
`upstream`. No `make 64_to_32`, no `make clean` in `src/NWints`. Do not touch `nrep` jobs
or the user's untracked `bin/`, `external-armci/`, `QA/mynewinput.nw`, `QA/testoutputs/`.
Commits end with `Co-Authored-By: Claude Sonnet 5.5 <noreply@anthropic.com>`; PR bodies end
with `🤖 Generated with [Claude Code](https://claude.com/claude-code)`. Anything posted
upstream may cite only CFOUR, DALTON and the papers. Do not use NWChem itself as the
reference for ω > 0. Use gfortran for development, nvfortran for validation on kermit.
Run NWChem in fresh directories; show reference-output changes before committing.
