#!/usr/bin/env bash
# Create the issue labels the candidate workflow uses. usage: tools/labels.sh owner/repo
set -euo pipefail
for l in "candidate:5b7cff" "lead:ffe14d" "known:3ddc97" "needs-check:ff9f43" "needs-info:8a8f9c" "accepted:ff6b5b"; do
  gh api "repos/$1/labels" -f name="${l%%:*}" -f color="${l##*:}" >/dev/null 2>&1 || true
done
