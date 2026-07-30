#!/usr/bin/env bash
# Auto-generated SLURM wrapper (global step) -> steps/07_breseq_multi.sh
set -euo pipefail
: "${PIPELINE_DIR:?PIPELINE_DIR not exported by submit.sh}"
source "${PIPELINE_DIR}/config.sh"
source "${PIPELINE_DIR}/common.sh"
log "SLURM wrapper -> steps/07_breseq_multi.sh (global)"
exec bash "${PIPELINE_DIR}/steps/07_breseq_multi.sh"
