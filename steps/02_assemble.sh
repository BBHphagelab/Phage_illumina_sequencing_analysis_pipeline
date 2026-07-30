#!/usr/bin/env bash
# =============================================================================
# 02_assemble.sh -- SPAdes de novo assembly + best-contig extraction.
# =============================================================================
# One sample at a time.
#
# Expected environment:
#   SAMPLE         OMXXX
#   OUT_DIR        pipeline output root
#   THREADS, MEMORY_GB
#   SAMPLES_TSV    read to resolve reads paths
#   RESUME         true|false
#
# Steps:
#   1. SPAdes --careful on phage_R1/R2.fastq.gz from step 01.
#   2. Select the best contig via scripts/select_best_contig.py
#      Rule: largest contig with SPAdes coverage >= ${COV_TARGET_MIN} (20x).
#   3. Write best_contig.fasta + audit TSV.
#
# Outputs (in $(assemble_dir "$SAMPLE")):
#   spades/                    full SPAdes output (scaffolds.fasta etc.)
#   best_contig.fasta          selected contig (handed to step 04 dnaapler)
#   best_contig.fasta.selection.tsv   audit: all candidates considered
#   selection_summary.tsv      one-line sample\tlength\tcov\theader
#   step02.log
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config.sh"
source "${SCRIPT_DIR}/common.sh"

[[ -n "${SAMPLE:-}" ]] || die "02_assemble.sh: \$SAMPLE env var is required"

step_banner "Step 02 -- Assemble [${SAMPLE}]"

load_modules_assemble
require_tool spades.py
require_tool seqkit   # used downstream; verify now to fail early if missing
require_tool python3

read_samples_tsv "${SAMPLES_TSV}"
R1="$(demix_dir "$SAMPLE")/phage_R1.fastq.gz"
R2="$(demix_dir "$SAMPLE")/phage_R2.fastq.gz"
check_file "$R1"
check_file "$R2"

OUT="$(assemble_dir "$SAMPLE")"
SPADES_OUT="${OUT}/spades"
BEST="${OUT}/best_contig.fasta"
STEP_LOG="${OUT}/step02.log"
mkdir -p "${OUT}"

# ---- Idempotence ------------------------------------------------------------
if [[ "${RESUME:-false}" == "true" && -s "${BEST}" ]]; then
    log "best_contig.fasta already exists for ${SAMPLE} -- skipping."
    log "  (Delete ${BEST} to force rerun; delete ${SPADES_OUT} to redo SPAdes.)"
    exit 0
fi

# ---- SPAdes -----------------------------------------------------------------
# We skip SPAdes itself if scaffolds.fasta already exists (resume-friendly).
if [[ -s "${SPADES_OUT}/scaffolds.fasta" ]]; then
    log "scaffolds.fasta already exists -- skipping SPAdes, reusing."
else
    log "Running SPAdes --careful (threads=${THREADS}, mem=${MEMORY_GB} GB)..." \
        | tee -a "${STEP_LOG}"
    # --careful: invokes mismatch correction (good for Illumina isolate assembly)
    # Note: --careful is incompatible with --meta / --rna / etc. For a
    # haploid phage this is exactly what we want.
    spades.py \
        --careful \
        -1 "$R1" \
        -2 "$R2" \
        -o "${SPADES_OUT}" \
        --threads "${THREADS}" \
        --memory  "${MEMORY_GB}" \
        2>&1 | tee -a "${STEP_LOG}"
fi

if [[ ! -s "${SPADES_OUT}/scaffolds.fasta" ]]; then
    die "SPAdes did not produce scaffolds.fasta for ${SAMPLE}.
         See ${STEP_LOG} for details."
fi

CONTIG_COUNT=$(grep -c "^>" "${SPADES_OUT}/scaffolds.fasta")
log "SPAdes produced ${CONTIG_COUNT} scaffold(s)." | tee -a "${STEP_LOG}"

# ---- Best-contig selection --------------------------------------------------
log "Selecting best contig: largest with cov >= ${COV_TARGET_MIN}x..." \
    | tee -a "${STEP_LOG}"

SUMMARY="${OUT}/selection_summary.tsv"

# The python script exits 2 (not 1) when no contig passes the filter.
# We catch that specifically so the error message is clear and actionable.
set +e
python3 "${SCRIPT_DIR}/scripts/select_best_contig.py" \
    --in  "${SPADES_OUT}/scaffolds.fasta" \
    --out "${BEST}" \
    --min-length "${MIN_CONTIG_SIZE}" \
    --min-cov    "${COV_TARGET_MIN}" \
    --sample     "${SAMPLE}" \
    > "${SUMMARY}" 2>> "${STEP_LOG}"
rc=$?
set -e

if [[ $rc -eq 2 ]]; then
    die "No contig >= ${MIN_CONTIG_SIZE} bp AND cov >= ${COV_TARGET_MIN}x for ${SAMPLE}.
         See ${BEST}.selection.tsv for the candidate list.
         Possible causes: too few phage reads, wrong bacterial reference,
         or the phage genome needs different assembly parameters."
fi
[[ $rc -eq 0 ]] || die "select_best_contig.py failed (rc=$rc). See ${STEP_LOG}."

# ---- Announce selection -----------------------------------------------------
log "Selection:" | tee -a "${STEP_LOG}"
cat "${SUMMARY}"  | sed 's/^/    /' | tee -a "${STEP_LOG}"
log "Audit file: ${BEST}.selection.tsv" | tee -a "${STEP_LOG}"

log "Done: ${BEST}"
