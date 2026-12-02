#!/usr/bin/env bash
# Run in a disposable application container with the release source tree.
set -euo pipefail
cd /opt/happy-source
export HCDIR=/opt/happy/bin PYTHON=/opt/python/bin/python3.14
export TMPDIR=/opt/happy-tmp
actual=$(hap.py --version 2>&1)
[[ ${actual#*"$1"} != "$actual" ]] || { echo "Unexpected version: $actual" >&2; exit 1; }
work=$(mktemp -d "$TMPDIR/release.XXXXXXXX")
cp -R src example "$work/"
cd "$work"
ln -s "$HCDIR" bin
bash src/sh/run_germline_gt_test.sh
"$PYTHON" src/sh/run_germline_phase_test.py
bash src/sh/run_tests.sh
