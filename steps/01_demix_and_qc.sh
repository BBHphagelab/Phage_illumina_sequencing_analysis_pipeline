#!/usr/bin/env bash
# =============================================================================
# 01_demix_and_qc.sh -- Per-sample demixing from bacterial reference + fastp.
# =============================================================================
# Runs the read-separation logic for ONE sample at a time.
#
# Expected environment:
#   SAMPLE         OMXXX (string) -- which sample to process
#   READS_DIR      where R1/R2 live
#   OUT_DIR        pipeline output root
#   THREADS        integer
#   SAMPLES_TSV    authoritative sample map (written by run.sh / submit.sh)
#   RESUME         true|false
#
# Flow (verbatim from the validated "colleague" pipeline):
#   bowtie2 --sensitive           ... align R1/R2 to bacteria
#   | samtools view -f 12 -F 256   ... keep only pairs where BOTH mates
#                                      are unmapped, exclude secondary hits
#                                      (guarantees R1 count == R2 count)
#   | samtools sort -n             ... name-sort so pairs stay adjacent
#   samtools fastq                  ... back to paired FASTQ
#   fastp                           ... Q20 / len>=30 / adapter + correction
#
# Outputs (in $(demix_dir "$SAMPLE")):
#   phage_R1.fastq.gz   phage_R2.fastq.gz   (post-fastp, ready for assembly)
#   fastp.html  fastp.json                  (QC report)
#   bowtie2.log  fastp.log  step01.log      (logs)
#   read_counts.tsv                         (per-step pair counts for audit)
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config.sh"
source "${SCRIPT_DIR}/common.sh"

[[ -n "${SAMPLE:-}" ]] || die "01_demix_and_qc.sh: \$SAMPLE env var is required"

step_banner "Step 01 -- Demix + QC [${SAMPLE}]"

load_modules_demix
require_tool bowtie2
require_tool samtools
require_tool fastp

read_samples_tsv "${SAMPLES_TSV}"
R1="${SAMPLE_R1[$SAMPLE]:-}"
R2="${SAMPLE_R2[$SAMPLE]:-}"
[[ -n "$R1" && -n "$R2" ]] || die "Sample ${SAMPLE} not in ${SAMPLES_TSV}"
check_file "$R1"
check_file "$R2"
[[ -s "$R1" ]] || die "R1 is empty: $R1"
[[ -s "$R2" ]] || die "R2 is empty: $R2"

IDX_PREFIX="$(index_prefix)"
[[ -s "${IDX_PREFIX}.1.bt2" ]] \
    || die "Bacterial index not found at ${IDX_PREFIX}.*.bt2 -- run step 00 first."

OUT="$(demix_dir "$SAMPLE")"
TMP="${OUT}/tmp"
mkdir -p "${TMP}"
STEP_LOG="${OUT}/step01.log"
COUNTS="${OUT}/read_counts.tsv"

# ---- Idempotence: both final outputs exist and non-empty? skip ---------------
if [[ "${RESUME:-false}" == "true" \
      && -s "${OUT}/phage_R1.fastq.gz" \
      && -s "${OUT}/phage_R2.fastq.gz" ]]; then
    log "Final demix outputs already present for ${SAMPLE} -- skipping."
    log "  Delete ${OUT}/phage_R[12].fastq.gz to force rerun."
    exit 0
fi

log "  Inputs:" | tee -a "$STEP_LOG"
log "    R1: $R1" | tee -a "$STEP_LOG"
log "    R2: $R2" | tee -a "$STEP_LOG"

# -----------------------------------------------------------------------------
# Count input reads (for audit trail)
# -----------------------------------------------------------------------------
IN_N=$(count_reads "$R1")
log "  Input pairs: ${IN_N}" | tee -a "$STEP_LOG"

# -----------------------------------------------------------------------------
# bowtie2 -> samtools view -f 12 -F 256 -> samtools sort -n -> unmapped.bam
# -----------------------------------------------------------------------------
log "  Aligning to bacterial reference (bowtie2 --sensitive)..." | tee -a "$STEP_LOG"
bowtie2 \
    -x "${IDX_PREFIX}" \
    -1 "${R1}" \
    -2 "${R2}" \
    --threads "${THREADS}" \
    --sensitive \
    2> "${OUT}/bowtie2.log" \
| samtools view -f 12 -F 256 -b - \
| samtools sort -n -@ "${THREADS}" \
    -o "${TMP}/unmapped_pairs.bam" \
    -

# Summarise alignment rate for visibility in the log
overall_rate=$(grep -E "overall alignment rate" "${OUT}/bowtie2.log" | awk '{print $1}' | head -1)
log "  Bowtie2 overall alignment rate (reads mapping to bacteria): ${overall_rate:-?}" | tee -a "$STEP_LOG"

# -----------------------------------------------------------------------------
# samtools fastq -> paired gzipped FASTQ
# -----------------------------------------------------------------------------
log "  Extracting unmapped pairs to FASTQ..." | tee -a "$STEP_LOG"
samtools fastq \
    -1 "${TMP}/phage_R1_raw.fastq.gz" \
    -2 "${TMP}/phage_R2_raw.fastq.gz" \
    -0 /dev/null \
    -s /dev/null \
    -n \
    "${TMP}/unmapped_pairs.bam" \
    2>> "${OUT}/bowtie2.log"

assert_equal_read_counts \
    "${TMP}/phage_R1_raw.fastq.gz" \
    "${TMP}/phage_R2_raw.fastq.gz" \
    "${SAMPLE} post-demix"

DEMIX_N=$(count_reads "${TMP}/phage_R1_raw.fastq.gz")
pct=$(awk -v a="$DEMIX_N" -v b="$IN_N" 'BEGIN{ printf "%.2f", (b>0)?(a*100/b):0 }')
log "  Phage-candidate pairs after demix: ${DEMIX_N} (${pct}% of input)" | tee -a "$STEP_LOG"

# -----------------------------------------------------------------------------
# fastp QC
# -----------------------------------------------------------------------------
log "  Running fastp (Q>=${FASTP_Q}, len>=${FASTP_LEN}, adapter+correction)..." | tee -a "$STEP_LOG"
fastp \
    -i "${TMP}/phage_R1_raw.fastq.gz" \
    -I "${TMP}/phage_R2_raw.fastq.gz" \
    -o "${OUT}/phage_R1.fastq.gz" \
    -O "${OUT}/phage_R2.fastq.gz" \
    --qualified_quality_phred "${FASTP_Q}" \
    --length_required         "${FASTP_LEN}" \
    --detect_adapter_for_pe \
    --correction \
    --thread "${THREADS}" \
    --json "${OUT}/fastp.json" \
    --html "${OUT}/fastp.html" \
    2> "${OUT}/fastp.log"

assert_equal_read_counts \
    "${OUT}/phage_R1.fastq.gz" \
    "${OUT}/phage_R2.fastq.gz" \
    "${SAMPLE} post-fastp"

OUT_N=$(count_reads "${OUT}/phage_R1.fastq.gz")
log "  Pairs after QC: ${OUT_N}" | tee -a "$STEP_LOG"

if [[ "${OUT_N}" -lt 1000 ]]; then
    warn "Very few pairs remaining (${OUT_N} < 1000) for ${SAMPLE}."
    warn "Downstream assembly may fail or be unreliable."
fi

# -----------------------------------------------------------------------------
# Audit TSV + cleanup
# -----------------------------------------------------------------------------
{
    printf "%s\t%s\n" "stage" "pairs"
    printf "input\t%s\n"         "$IN_N"
    printf "post_demix\t%s\n"    "$DEMIX_N"
    printf "post_fastp\t%s\n"    "$OUT_N"
} > "$COUNTS"

rm -f "${TMP}/unmapped_pairs.bam" \
      "${TMP}/phage_R1_raw.fastq.gz" \
      "${TMP}/phage_R2_raw.fastq.gz"
rmdir "${TMP}" 2>/dev/null || true

log "  Done: ${OUT}/phage_R[12].fastq.gz"
