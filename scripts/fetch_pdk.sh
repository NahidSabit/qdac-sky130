#!/usr/bin/env bash
# Fetch only the SKY130 primitive-device models this project needs
# (nfet_01v8, pfet_01v8 and the shared parameter files), about 30 MB.
set -euo pipefail
DEST="${1:-$(dirname "$0")/../pdk/sky130_fd_pr}"
if [ -d "$DEST/cells/nfet_01v8" ]; then
  echo "SKY130 models already present in $DEST"; exit 0
fi
mkdir -p "$(dirname "$DEST")"
git clone --depth 1 --filter=blob:none --sparse \
  https://github.com/google/skywater-pdk-libs-sky130_fd_pr.git "$DEST"
git -C "$DEST" sparse-checkout set models cells/nfet_01v8 cells/pfet_01v8
echo "SKY130 models ready in $DEST"
