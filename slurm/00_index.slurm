#!/usr/bin/env bash
# Auto-generated SLURM wrapper (global step) -> steps/00_build_index.sh
set -euo pipefail
: "${PIPELINE_DIR:?PIPELINE_DIR not exported by submit.sh}"
source "${PIPELINE_DIR}/config.sh"
source "${PIPELINE_DIR}/common.sh"
log "SLURM wrapper -> steps/00_build_index.sh (global)"
exec bash "${PIPELINE_DIR}/steps/00_build_index.sh"
