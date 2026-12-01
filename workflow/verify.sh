#!/bin/bash
# Checks that the tables written by workflow/run.sh are identical to the published ones (results/SHA256SUMS).
set -euo pipefail
cd "$(dirname "$0")/.."
if command -v sha256sum >/dev/null; then sha256sum -c results/SHA256SUMS; else shasum -a 256 -c results/SHA256SUMS; fi
