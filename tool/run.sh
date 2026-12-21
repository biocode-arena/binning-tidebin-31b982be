#!/bin/sh
# TideBin launcher: run.sh <contigs.fna> <depth.tsv> <bams_manifest> <out.tsv> <threads>
set -eu
SCRIPT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if command -v python3 >/dev/null 2>&1; then
    PY=python3
elif [ -x /opt/nbb-agent-env/bin/python3 ]; then
    PY=/opt/nbb-agent-env/bin/python3
else
    echo "python3 not found" >&2
    exit 1
fi
exec "$PY" "$SCRIPT_DIR/bin.py" "$@"
