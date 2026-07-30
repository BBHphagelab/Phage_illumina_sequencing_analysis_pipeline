#!/usr/bin/env bash
# =============================================================================
# 00_build_index.sh -- Build the Bowtie2 index from the bacterial multifasta.
# =============================================================================
# Inputs  (from environment):
#   REF_BACTERIA   absolute path to the multifasta
#   OUT_DIR        pipeline output root
#   THREADS        integer
#
# Output:
#   $(index_dir)/$(index_prefix).{1..4}.bt2 and .rev.{1,2}.bt2
#
# Idempotent: if the index already exists it is NOT rebuilt.
# To force a rebuild, delete the 00_index directory or use --force (which
# wipes the whole OUT_DIR yourself before rerunning).
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config.sh"
source "${SCRIPT_DIR}/common.sh"

step_banner "Step 00 -- Build bacterial index"

load_modules_align
require_tool bowtie2-build

check_file "$REF_BACTERIA"

IDX_DIR="$(index_dir)"
IDX_PREFIX="$(index_prefix)"
mkdir -p "$IDX_DIR"

# ---- Skip if already built ---------------------------------------------------
if [[ -s "${IDX_PREFIX}.1.bt2" && -s "${IDX_PREFIX}.rev.1.bt2" ]]; then
    log "Index already exists at ${IDX_PREFIX}.*.bt2 -- skipping build."
    log "(Delete ${IDX_DIR}/ to force a rebuild.)"
    exit 0
fi

# ---- Build -------------------------------------------------------------------
log "Building bowtie2 index from:"
log "    $REF_BACTERIA"
log "  -> ${IDX_PREFIX}.*.bt2"
log "  (threads=${THREADS})"

bowtie2-build \
    --threads "${THREADS}" \
    "${REF_BACTERIA}" \
    "${IDX_PREFIX}" \
    2>&1 | tee "${IDX_DIR}/bowtie2-build.log"

# ---- Sanity ------------------------------------------------------------------
for suffix in 1.bt2 2.bt2 3.bt2 4.bt2 rev.1.bt2 rev.2.bt2; do
    f="${IDX_PREFIX}.${suffix}"
    [[ -s "$f" ]] || die "Expected index file missing/empty: $f"
done

log "Index built successfully."
