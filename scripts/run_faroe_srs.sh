#!/usr/bin/env bash
set -euo pipefail

DATA_DIR="${1:-/Users/macuizhu/Library/CloudStorage/GoogleDrive-cuizhum@ldeo.columbia.edu/My Drive/Faroe islands/SRS}"

python3 "$(dirname "$0")/../src/srs_pipeline.py" all --data-dir "$DATA_DIR"

