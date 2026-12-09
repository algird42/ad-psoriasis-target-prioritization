#!/bin/bash
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
DATA=${ADPRIO_DATA:-$(awk '/^data_dir:/{print $2}' "$ROOT/config.yaml")}
# usage: run_coloc_list.sh LISTFILE — run 03b+03c (under run_limited.sh, 6G) per dataset once downloaded, then 04.
L=$1; W=$ROOT; LOG=$DATA/download.log
cd $W
for ds in $(cut -d'|' -f2 $L | sed 's#.*/##; s#\.lbf_variable\.parquet##'); do
  until grep -qE "OK [0-9]+ genetics/qtl/lbf/$ds\.lbf_variable\.parquet" $LOG; do sleep 60; done
  [ -s work/coloc_lbf/$ds.tsv ] && continue
  echo "$(date -Is) start $ds (run_limited 6G)" >> work/coloc_v2.log
  scripts/run_limited.sh /usr/bin/time -f "03b peak %M KB, %e s" python scripts/03b_prep_eqtl_lbf.py $ds >> work/coloc_v2.log 2>&1 \
   && scripts/run_limited.sh /usr/bin/time -f "03c peak %M KB, %e s" Rscript scripts/03c_coloc_bf_bf.R $ds >> work/coloc_v2.log 2>&1 \
   || echo "FAIL $ds rc=$?" >> work/coloc_v2.log
done
scripts/run_limited.sh python scripts/04_summarize_coloc_v2.py > work/summary_v2.log 2>&1
echo "$(date -Is) DONE $(basename $L)" >> work/coloc_v2.log
