#!/bin/bash
# Run any command with a hard memory cap (default 6 GB, no swap) in its own systemd user scope.
# If the command exceeds the cap, the kernel OOM-kills only this scope, not the desktop.
# Usage: scripts/run_limited.sh [-m 8G] <command> [args...]    or   MEM_MAX=8G scripts/run_limited.sh ...
# Default 6G: the laptop has 15 GB with ~7 GB free, and it froze once before an 8 GB job was killed.
# No MemoryHigh on purpose: with swap off, MemoryHigh throttled a test job into a stall instead of killing it.
# Exit status 137 (or a line "OOM-KILLED" in stderr) means the cap was hit.
MAX=${MEM_MAX:-6G}
if [ "$1" = "-m" ]; then MAX=$2; shift 2; fi
name="adprio-$(date +%s)-$$"
systemd-run --user --scope --quiet --unit="$name" \
    -p MemoryMax="$MAX" -p MemorySwapMax=0 -- "$@"
rc=$?
if [ $rc -eq 137 ] || [ $rc -eq 9 ]; then
    echo "OOM-KILLED: '$*' exceeded MemoryMax=$MAX (scope $name)" >&2
fi
exit $rc
