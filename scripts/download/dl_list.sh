#!/bin/bash
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
DATA=${ADPRIO_DATA:-$(awk '/^data_dir:/{print $2}' "$ROOT/config.yaml")}
# usage: dl_list.sh LISTFILE   (lines: subdir|url|expected_size|md5)
# Resumable download (wget -c) to the flash drive, size/md5/archive checks, log in download.log.
B=$DATA; LOG=$B/download.log; fail=0
echo "=== start $(date -Is) $(basename $1)" >> $LOG
while IFS='|' read -r d u sz md5; do
  [ -z "$d" ] && continue; [[ "$d" == \#* ]] && continue
  mkdir -p "$B/$d"; f=$B/$d/$(basename "$u")
  for try in 1 2 3 4 5 6; do
    [ "$(stat -c %s "$f" 2>/dev/null)" = "$sz" ] && break
    wget -c -q --tries=5 --timeout=60 -O "$f" "$u" 2>>$LOG && break
    echo "retry $try $u" >> $LOG; sleep $((try*15))
  done
  act=$(stat -c %s "$f" 2>/dev/null || echo 0)
  st=OK; [ "$act" = "$sz" ] || st="SIZE_MISMATCH($act!=$sz)"
  if [ "$st" = OK ] && [ -n "$md5" ]; then [ "$(md5sum "$f"|cut -d' ' -f1)" = "$md5" ] && st="OK md5" || st=MD5_MISMATCH; fi
  [[ "$st" == OK* ]] || fail=1
  echo "$(date -Is) $st $act $d/$(basename "$u")" >> $LOG
done < "$1"
echo "=== done $(date -Is) fail=$fail $(basename $1)" >> $LOG
du -sh $B >> $LOG; df -h $DATA | tail -1 >> $LOG
