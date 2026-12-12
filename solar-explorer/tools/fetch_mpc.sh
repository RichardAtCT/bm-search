#!/usr/bin/env bash
# Download the MPC orbit files (unless cached) and build site/data.
# FRESH=1 forces a new download. Records the fetch time beside the files.
set -euo pipefail
cd "$(dirname "$0")/.."
RAW=${RAW:-.mpc}; mkdir -p "$RAW" site/data
if [[ "${FRESH:-0}" == 1 || ! -s "$RAW/MPCORB.DAT.gz" ]]; then
  curl -fsSL --retry 4 -o "$RAW/MPCORB.DAT.gz" https://minorplanetcenter.net/iau/MPCORB/MPCORB.DAT.gz
  curl -fsSL --retry 4 -o "$RAW/CometEls.txt" https://minorplanetcenter.net/iau/MPCORB/CometEls.txt
  date -u +"%Y-%m-%d %H:%M UTC" > "$RAW/MPCORB.fetched"
fi
if [[ "${FRESH:-0}" == 1 || ! -s site/data/meta.json ]]; then
  ORRERY_REPO="${GITHUB_REPOSITORY:-}" python3 build/build_data.py "$RAW" site/data
fi
