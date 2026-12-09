#!/bin/bash
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
DATA=${ADPRIO_DATA:-$(awk '/^data_dir:/{print $2}' "$ROOT/config.yaml")}
# Public FinnGen pQTL (release 2023_03_02; Olink Explore 3072 n=619, SomaScan v4.1 n=828; hg38), no registration.
# For every candidate probe in work/finngen_pqtl_probes.tsv: SuSiE snp/cred files + tabix window
# (gene start-1Mb .. end+1Mb) of the full pQTL summary stats read remotely over https.
set -u
exec 9>${TMPDIR:-/tmp}/adprio_fg_pqtl.lock; flock -n 9 || { echo "already running"; exit 0; }
P=$ROOT
D=$DATA/genetics/pqtl/finngen; mkdir -p "$D/susie" "$D/windows"
B=https://storage.googleapis.com/finngen-public-data-r10/omics/proteomics/release_2023_03_02/data
TB=tabix
LOG=$DATA/download.log
cd "$D/windows"   # tabix caches the remote .tbi in the working dir
# re-emit with "|" so empty columns (AptName for Olink) do not collapse under IFS
awk -F'\t' 'NR>1{print $1"|"$5"|"$3"|"$4"|"$6"|"$7}' "$P/work/finngen_pqtl_probes.tsv" | while IFS='|' read -r gene chr2 start end platform probe; do
  [ "$platform" = "Olink" ] && pf="Olink" || pf="Somascan"
  for ext in SUSIE.snp.bgz SUSIE.snp.bgz.tbi SUSIE.cred.bgz; do
    f="$D/susie/${platform}_${probe}.$ext"
    [ -s "$f" ] || wget -q -c -O "$f" "$B/$pf/Finemap/Susie/all/${probe}.$ext" || rm -f "$f"
  done
  [ "$platform" = "Olink" ] && full="$B/Olink/pQTL/Olink_Batch1_${probe}.txt.gz" || full="$B/Somascan/pQTL/SomaScan_Batch2_${probe}.txt.gz"
  w="$D/windows/${platform}_${probe}_${gene}.tsv"
  if [ ! -s "$w" ]; then
    lo=$((start-1000000)); [ $lo -lt 1 ] && lo=1
    $TB "$full" "${chr2}:${lo}-$((end+1000000))" > "$w.part" 2>/dev/null || $TB "$full" "chr${chr2}:${lo}-$((end+1000000))" > "$w.part" 2>/dev/null
    [ -s "$w.part" ] && mv "$w.part" "$w" || { rm -f "$w.part"; echo "$(date -Is) fg-pqtl: no window $platform $probe" >> "$LOG"; }
  fi
  echo "$(date -Is) fg-pqtl: $platform $probe $gene susie=$(ls "$D/susie/${platform}_${probe}.SUSIE.snp.bgz" 2>/dev/null | wc -l) window=$(wc -l < "$w" 2>/dev/null)" >> "$LOG"
done
rm -f "$D/windows/"*.tbi
echo "$(date -Is) fg-pqtl: === done" >> "$LOG"
