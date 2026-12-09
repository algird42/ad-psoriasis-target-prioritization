#!/bin/bash
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
DATA=${ADPRIO_DATA:-$(awk '/^data_dir:/{print $2}' "$ROOT/config.yaml")}
# Download selected deCODE (Ferkingstad 2021) pQTL files using the emailed link saved by the user
# in ~/.decode_link (one line, chmod 600). The token is never printed or logged (masked).
# For each SeqId in work/pqtl_targets.tsv: list folder -> download -> cut +-1 Mb windows
# (08a, under run_limited.sh) -> delete the full file if > 1 GB.  Run detached:
#   setsid nohup scripts/download/decode_pqtl.sh > /dev/null 2>&1 &
set -u
P=$ROOT
D=$DATA/genetics/pqtl/decode_tmp; mkdir -p "$D"
LOG=$DATA/download.log
PY=python
API=https://download.decode.is
chmod 600 ~/.decode_link
TOKEN=$(grep -oE 'token=[^&[:space:]]+' ~/.decode_link | head -1 | cut -d= -f2)
[ -z "$TOKEN" ] && { echo "$(date -Is) decode: no token in ~/.decode_link" >> "$LOG"; exit 1; }
log(){ echo "$(date -Is) decode: $*" >> "$LOG"; }
# file list (JSON) for this token
curl -s -m 120 "$API/s3/folder?token=$TOKEN" -o "$D/folder.json" || { log "folder listing failed"; exit 1; }
log "folder listing: $(wc -c < "$D/folder.json") bytes"
tail -n +2 "$P/work/pqtl_targets.tsv" | while IFS=$'\t' read -r gene seqid chrom tss; do
  ls $DATA/genetics/pqtl/windows/${seqid}_${gene}.pqtl.tsv >/dev/null 2>&1 && { log "$gene done before"; continue; }
  f=$(grep -oE '"[^"]*'"${seqid}"'_[^"]*\.gz"' "$D/folder.json" | tr -d '"' | head -1)
  [ -z "$f" ] && { log "$gene ($seqid): not in folder list"; continue; }
  out="$D/$(basename "$f")"
  for i in 1 2 3 4; do
    curl -sL -C - -m 7200 --get --data-urlencode "file=$f" --data-urlencode "token=$TOKEN" "$API/s3/download" -o "$out" && break
    log "$gene retry $i"; sleep $((60*i))
  done
  if ! gzip -t "$out" 2>/dev/null; then log "$gene: bad gzip ($(stat -c %s "$out") bytes)"; continue; fi
  log "OK $(stat -c %s "$out") $gene $(basename "$f")"
  "$P/scripts/run_limited.sh" -m 2G "$PY" "$P/scripts/08a_cut_pqtl_window.py" "$seqid" "$out" --delete-if-gt-1gb >> "$P/work/coloc_pqtl.log" 2>&1 \
    && log "$gene window cut" || log "$gene cut FAILED"
done
"$P/scripts/run_limited.sh" -m 4G Rscript "$P/scripts/08_coloc_pqtl_decode.R" >> "$P/work/coloc_pqtl.log" 2>&1 && log "coloc_pqtl done" || log "coloc_pqtl FAILED"
log "=== done decode_pqtl"
