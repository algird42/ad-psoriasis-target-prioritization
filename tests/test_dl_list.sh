#!/bin/bash
# Test scripts/download/dl_list.sh offline: a stub `wget` copies files from a local "server" directory.
# Run: bash tests/test_dl_list.sh
set -u
ROOT=$(cd "$(dirname "$0")/.." && pwd)
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
mkdir -p "$T/bin" "$T/server"
cat > "$T/bin/wget" <<'STUB'
#!/bin/bash
# minimal wget stub: wget [opts] -O FILE URL; URL http://test/NAME -> $SERVER/NAME
while [ $# -gt 1 ]; do [ "$1" = -O ] && { out=$2; shift; }; shift; done
cp "$SERVER/${1##*/}" "$out"
STUB
chmod +x "$T/bin/wget"
export PATH="$T/bin:$PATH" SERVER="$T/server"

printf 'good content\n' > "$T/server/good.txt"
printf 'evil content\n' > "$T/server/bad.txt"        # same length as good.txt, different MD5
SZ=$(stat -c %s "$T/server/good.txt"); MD5=$(md5sum "$T/server/good.txt" | cut -d' ' -f1)
nfail=0
run() {  # run NAME EXPECTED_EXIT LISTLINE [SETUP]
  local name=$1 want=$2 line=$3 setup=${4:-}
  export ADPRIO_DATA="$T/data_$name"; rm -rf "$ADPRIO_DATA"; mkdir -p "$ADPRIO_DATA"
  echo "$line" > "$T/list.txt"
  [ -n "$setup" ] && eval "$setup"
  bash "$ROOT/scripts/download/dl_list.sh" "$T/list.txt"; local got=$?
  if [ "$got" = "$want" ]; then echo "ok   $name (exit $got)"
  else echo "FAIL $name: exit $got, expected $want"; cat "$ADPRIO_DATA/download.log"; nfail=$((nfail+1)); fi
}

run good 0 "d|http://test/good.txt|$SZ|$MD5"
# a corrupted file of the right size is already on disk: it must be re-downloaded and pass
run stale_corrupt 0 "d|http://test/good.txt|$SZ|$MD5" \
  'mkdir -p "$ADPRIO_DATA/d"; cp "$T/server/bad.txt" "$ADPRIO_DATA/d/good.txt"'
# the server keeps serving a corrupted file: the script must fail
run md5_mismatch 1 "d|http://test/bad.txt|$SZ|$MD5"
grep -q 'MD5_MISMATCH' "$ADPRIO_DATA/download.log" && grep -q 'fail=1' "$ADPRIO_DATA/download.log" \
  || { echo "FAIL md5_mismatch: log lacks MD5_MISMATCH / fail=1"; nfail=$((nfail+1)); }

[ "$nfail" = 0 ] && echo "all dl_list tests passed" || { echo "$nfail dl_list test(s) failed"; exit 1; }
