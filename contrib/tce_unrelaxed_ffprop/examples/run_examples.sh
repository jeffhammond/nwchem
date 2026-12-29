#!/bin/sh
# Finite-field vs linear-response alpha_zz for LiH (RHF) and the CH radical (UHF).
# NWCHEM must point to a build with tce:ffield (this branch); NP = MPI ranks.
NWCHEM=${NWCHEM:-nwchem}
NP=${NP:-2}
export CCSDTLR=1 CCSDTQ=1
HERE=$(cd "$(dirname "$0")" && pwd)
RUN="mpirun -np $NP $NWCHEM in.nw > out.log"
cd "$HERE"
for m in lih_ccsd lih_ccsdt lih_cc3 ch_uhf_ccsd ch_uhf_cc3; do
  echo "== $m: unrelaxed finite field"
  ../ffprop.py $m.nw --props alpha_zz mu_z --steps 0.001 0.002 0.004 \
      --run "$RUN" --workdir run_$m --reuse
done
# linear response reference (prints ALPHA_DEBUG with full precision)
for m in lih_ccsd; do
  mkdir -p run_lr_$m; cp ${m}_lr.nw run_lr_$m/in.nw
  (cd run_lr_$m && sh -c "$RUN"; grep "ALPHA_DEBUG row 3" out.log | tail -1)
done
