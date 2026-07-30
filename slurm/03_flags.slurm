#!/usr/bin/env bash
# Auto-generated SLURM wrapper (per-sample array step) -> steps/03_flags_contamination.sh
set -euo pipefail
: "${PIPELINE_DIR:?PIPELINE_DIR not exported by submit.sh}"
: "${SAMPLES_TSV:?SAMPLES_TSV not exported by submit.sh}"
source "${PIPELINE_DIR}/config.sh"
source "${PIPELINE_DIR}/common.sh"
IDX="${SLURM_ARRAY_TASK_ID:?not running inside a job array}"
LINE="$(sample_line_at "${IDX}" "${SAMPLES_TSV}")"
[[ -n "${LINE}" ]] || die "No sample at array index ${IDX} in ${SAMPLES_TSV}"
SAMPLE="$(printf '%s' "${LINE}" | cut -f1)"
export SAMPLE
log "Array task ${IDX} -> sample ${SAMPLE} -> steps/03_flags_contamination.sh"
exec bash "${PIPELINE_DIR}/steps/03_flags_contamination.sh"
