#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
source env/bin/activate
export PATH="$PWD/bin:$PATH"
python scripts/01_preprocess.py
python scripts/02_obitools_pipeline.py
python scripts/03_vsearch_pipeline.py
python scripts/04_compare_and_document.py
echo "Done. Open notes/ in Obsidian."
