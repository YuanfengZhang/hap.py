#!/usr/bin/env bash
set -euo pipefail
: "${PYTHON314:?Absolute managed Python 3.14 interpreter required}"
: "${DEPENDENCY_PREFIX:?Persistent dependency prefix required}"
: "${TOOLCHAIN_PREFIX:?Locked toolchain prefix required}"
: "${RTG_ROOT:?Audited RTG distribution required}"
: "${JAVA_HOME:?Managed JDK required}"
: "${WORKSPACE:?CI workspace required}"
: "${BUILD_NUMBER:?Unique CI build number required}"
export TMPDIR="${TMPDIR:-$WORKSPACE/.work/tmp}"
mkdir -p "$TMPDIR"
probe=$(mktemp "$TMPDIR/happy-ci-write.XXXXXXXX")
rm -- "$probe"
printf 'CI temporary filesystem: %s\n' "$TMPDIR"
stat -f -c 'type=%T block_size=%S available_blocks=%a' "$TMPDIR"
df -Pk "$TMPDIR"
# Provenance record only; this prints an identity, not an expected-value check.
sha256sum "$WORKSPACE/example/happy/hg38.chr21.fa.fai"
"$PYTHON314" -I "$WORKSPACE/install.py" "$WORKSPACE/.work/install-$BUILD_NUMBER" --python-interpreter "$PYTHON314" --dependency-prefix "$DEPENDENCY_PREFIX" --toolchain-prefix "$TOOLCHAIN_PREFIX" --with-rtgtools --rtg-root "$RTG_ROOT" --scratch-path "$WORKSPACE/.work/build"
