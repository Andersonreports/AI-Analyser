#!/usr/bin/env bash
# Install CNVkit into the project virtual environment for CNV analysis.
# CNV analysis is entirely optional — the main SNV pipeline runs without it.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$SCRIPT_DIR")"
VENV="$ROOT/.venv"

if [[ ! -d "$VENV" ]]; then
  echo "No .venv found at $ROOT. Run scripts/setup_tools.sh first." >&2
  exit 1
fi

echo "==> Installing CNVkit into $VENV"
"$VENV/bin/pip" install cnvkit --quiet

echo "==> Verifying cnvkit.py ..."
if "$VENV/bin/python" -c "import cnvlib; print('cnvlib', cnvlib.__version__)"; then
  echo "CNVkit installed successfully."
else
  echo "Installation check failed." >&2
  exit 1
fi

echo ""
echo "CNV analysis is now available. When creating a case, enter the BAM file"
echo "path (server-side absolute path) in the BAM file path field for each"
echo "sample. CNVkit uses a flat reference (no matched normal required)."
