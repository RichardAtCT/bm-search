#!/usr/bin/env bash
# Copy the Everything Orrery into a standalone repo layout at $1.
set -euo pipefail
src="$(cd "$(dirname "$0")/.." && pwd)"; dst="$1"; mkdir -p "$dst"
cp -r "$src/site" "$src/build" "$src/tools" "$src/test" "$dst/"
rm -rf "$dst/site/data"
cp -r "$src/deploy/github/.github" "$dst/"
cp "$src/deploy/github/README.md" "$dst/DEPLOY.md"; cp "$src/README.md" "$dst/README.md"
printf 'site/data/\n.mpc/\nout/\nnode_modules/\n' > "$dst/.gitignore"
echo "copied to $dst"
