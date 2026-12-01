#!/usr/bin/env bash
# Install SpliceAI Python package for on-the-fly variant scoring.
# This is the recommended approach when precomputed score files (~32 GB)
# are not available. The package includes trained models (~80 MB) and uses
# the reference genome already installed in resources/fasta/.
#
# Runtime: ~15-30 seconds to load models + ~0.5s per variant on CPU.
# A typical WES case with 100-300 variants needing SpliceAI adds ~2-5 min.
#
# Alternative (high-volume labs): download precomputed files from Illumina
# BaseSpace (free account required):
#   https://basespace.illumina.com/s/otSPW8hnhaZR
#   pip install bs-python-utils && bs auth
#   bs download dataset -i 4613b92c-fe91-4f0e-acfb-7a04d19f21e3 -o resources/plugins
#   bs download dataset -i f47f7a97-accd-4b78-bb89-6fa76e3c46e5 -o resources/plugins
#   tabix -p vcf resources/plugins/spliceai_scores.raw.snv.hg38.vcf.gz
#   tabix -p vcf resources/plugins/spliceai_scores.raw.indel.hg38.vcf.gz
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$SCRIPT_DIR")"
VENV="$ROOT/.venv"

if [[ ! -d "$VENV" ]]; then
  echo "No .venv found — run the app once first to create it." >&2
  exit 1
fi

echo "==> Installing SpliceAI + tensorflow-cpu (~300 MB download) …"
"$VENV/bin/pip" install --quiet "spliceai>=1.3.1" "tensorflow-cpu" "pyfaidx" "keras"

# setuptools 70+ no longer ships top-level pkg_resources; SpliceAI 1.3.1 needs it.
# Symlink the system-provided version into the venv if missing.
PKG_RES="$VENV/lib/python3.12/site-packages/pkg_resources"
SYS_PKG_RES="/usr/lib/python3/dist-packages/pkg_resources"
if [ ! -e "$PKG_RES" ] && [ -d "$SYS_PKG_RES" ]; then
  echo "[fix ] linking system pkg_resources into venv (setuptools 70+ compat)"
  ln -sf "$SYS_PKG_RES" "$PKG_RES"
fi

echo "==> Verifying …"
"$VENV/bin/python" -c "
import spliceai, keras
print('spliceai', spliceai.__version__)
print('keras   ', keras.__version__)
# Check models are bundled
from pkg_resources import resource_filename
import os
models = [resource_filename('spliceai', 'models/spliceai{}.h5'.format(i)) for i in range(1,6)]
missing = [m for m in models if not os.path.exists(m)]
if missing:
    print('WARNING: model files missing:', missing)
else:
    print('All 5 SpliceAI model files present')
"
echo ""
echo "SpliceAI realtime scoring is now active."
echo "The pipeline will use it automatically when precomputed score files are absent."
echo "Check System status at /system in the web UI to confirm."
