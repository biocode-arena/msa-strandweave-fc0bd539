#!/bin/sh
set -eu
base=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$base/strandweave" ]; then "$base/build.sh"; fi
exec "$base/strandweave" "$@"
