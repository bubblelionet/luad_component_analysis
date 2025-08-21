#!/usr/bin/env bash
set -euo pipefail

# usage: bash run.sh [CONFIG]
CONFIG_PATH="${1:-config.yaml}"

python luad_component_analysis.py --config "$CONFIG_PATH"
