#!/bin/sh
set -eu
cd "$(dirname "$0")"
for tag in exact bounded matched winding; do
  printf '%s\n' "=== $tag ==="
  out=$(python3 "$tag-check.py")
  printf '%s\n' "$out" | cmp - "$tag-replay.txt"
  printf '%s\n' "$out"
done
