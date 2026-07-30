#!/usr/bin/env bash
# =============================================================================
# 06_breseq_single.sh -- breseq variant calling for ONE clone vs reference.
# =============================================================================
# Per-sample. Only runs in modes:
#     denovo-with-breseq-single   (every sample, independent calls)
#     denovo-with-breseq-multi    (every sample; step 07 then aggregates)
#
# breseq aligns the QC'd phage reads (post-fastp output of step 01) back
# to a CLEAN reference phage genome (--breseq-ref) and reports SNPs / MNPs
# / indels. The resulting GenomeDiff (.gd) file is the canonical input for
# step 07 (gdtools INTERSECT / SUBTRACT / COMPARE).
#
# Reference handling:
#   - If --breseq-gbk is provided, breseq uses gene-level annotations
#     (much more useful: tells you which CDS each mutation hits).
#   - Otherwise, breseq uses --breseq-ref (fasta) and reports nucleotide
#     changes only.
#   - We feed both via -r if both are provided (breseq accepts -r multiple
#     times and combines them; gbk is preferred when overlapping).
#
# Expected environment:
#   SAMPLE         OMXXX
#   OUT_DIR        pipeline output root
#   THREADS        integer
#   SAMPLES_TSV    used to resolve r1, r2, phage_name
#   BRESEQ_REF     mandatory (fasta of the reference phage)
#   BRESEQ_GBK     optional (genbank of the reference phage)
#   BRESEQ_EXTRA_ARGS  optional extras (e.g. "--polymorphism-prediction")
#   RESUME         true|false
#
# Inputs:
#   <demix_dir>/phage_R1.fastq.gz, phage_R2.fastq.gz   (post-fastp QC)
#
# Outputs (in $(breseq_dir "$SAMPLE")):
#   breseq_output/                     full breseq folder (BAM, evidence, etc.)
#   breseq_output/output/output.gd     GenomeDiff (consumed by step 07)
#   breseq_output/output/index.html    breseq's own per-sample report
#   ${SAMPLE}.gd                       symlink/copy at the top of breseq_dir
#   step06.log
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config.sh"
source "${SCRIPT_DIR}/common.sh"

[[ -n "${SAMPLE:-}" ]] || die "06_breseq_single.sh: \$SAMPLE is required"

step_banner "Step 06 -- breseq single [${SAMPLE}]"

load_modules_breseq
require_tool breseq
require_tool gdtools

read_samples_tsv "${SAMPLES_TSV}"

# Resolve per-sample reference: samples.tsv value wins, then global env var.
SAMPLE_REF="${SAMPLE_BRESEQ_REF[$SAMPLE]:-${BRESEQ_REF:-}}"
SAMPLE_GBK="${SAMPLE_BRESEQ_GBK[$SAMPLE]:-${BRESEQ_GBK:-}}"
[[ -n "${SAMPLE_REF}" ]] \
    || die "Step 06: no breseq reference for ${SAMPLE}.
         Pass --breseq-ref <ref.fasta> or --breseq-refs ${SAMPLE}:<path>."
check_file "${SAMPLE_REF}"
[[ -z "${SAMPLE_GBK}" ]] || check_file "${SAMPLE_GBK}"
log "Sample ${SAMPLE} reference: ${SAMPLE_REF}"
[[ -n "${SAMPLE_GBK}" ]] && log "Sample ${SAMPLE} GenBank:   ${SAMPLE_GBK}"

OUT="$(breseq_dir "$SAMPLE")"
WORK="${OUT}/breseq_output"
GD_INNER="${WORK}/output/output.gd"
GD_TOP="${OUT}/${SAMPLE}.gd"
STEP_LOG="${OUT}/step06.log"

mkdir -p "${OUT}"

R1="$(demix_dir "$SAMPLE")/phage_R1.fastq.gz"
R2="$(demix_dir "$SAMPLE")/phage_R2.fastq.gz"
check_file "${R1}"
check_file "${R2}"

# ---- Idempotence ------------------------------------------------------------
if [[ "${RESUME:-false}" == "true" && -s "${GD_TOP}" && -s "${GD_INNER}" ]]; then
    log "breseq output already exists for ${SAMPLE} -- skipping."
    log "  Delete ${GD_TOP} (and ${WORK}) to force rerun."
    exit 0
fi

# ---- Build -r flags ---------------------------------------------------------
# breseq accepts multiple -r flags and merges them, BUT it refuses to load the
# same sequence ID twice. If the .gbk already embeds its own DNA sequence
# (an ORIGIN block with bases), passing the fasta on top would trigger:
#   "Duplicate information for sequence ... DNA sequence for 'X' was already
#    loaded from '...fasta'."
# So we choose ONE source per case:
#   - gbk with embedded sequence  -> -r gbk only (sequence + annotations)
#   - gbk without sequence        -> -r fasta + -r gbk (annotations only)
#   - no gbk                      -> -r fasta only (no gene context)
if [[ -n "${SAMPLE_GBK}" ]] && gbk_has_sequence "${SAMPLE_GBK}"; then
    REF_ARGS=( -r "${SAMPLE_GBK}" )
    log "GenBank '${SAMPLE_GBK}' embeds its own DNA sequence -- using gbk alone." \
        | tee -a "${STEP_LOG}"
    log "  (Skipping fasta to avoid breseq 'Duplicate information for sequence'.)" \
        | tee -a "${STEP_LOG}"
elif [[ -n "${SAMPLE_GBK}" ]]; then
    REF_ARGS=( -r "${SAMPLE_REF}" -r "${SAMPLE_GBK}" )
    log "Using fasta reference + gbk annotations (gbk has no embedded sequence)." \
        | tee -a "${STEP_LOG}"
else
    REF_ARGS=( -r "${SAMPLE_REF}" )
    log "Using only fasta reference. Mutations will lack gene context." \
        | tee -a "${STEP_LOG}"
fi

# ---- Run breseq -------------------------------------------------------------
EXTRA=()
if [[ -n "${BRESEQ_EXTRA_ARGS:-}" ]]; then
    # shellcheck disable=SC2206
    EXTRA=( ${BRESEQ_EXTRA_ARGS} )
fi

# breseq does not like a non-empty target dir; clean it.
rm -rf "${WORK}"
mkdir -p "${WORK}"

log "Running breseq (threads=${THREADS}, polymorphism=${BRESEQ_EXTRA_ARGS:-default})..." \
    | tee -a "${STEP_LOG}"

breseq \
    "${REF_ARGS[@]}" \
    -j "${THREADS}" \
    -o "${WORK}" \
    "${EXTRA[@]}" \
    "${R1}" "${R2}" \
    2>&1 | tee -a "${STEP_LOG}"

[[ -s "${GD_INNER}" ]] || die "breseq did not produce ${GD_INNER}.
                                See ${STEP_LOG}."

# ---- Promote the .gd to the top of the sample's breseq dir ------------------
# Step 07 (multi-clone) globs ${OUT_DIR}/*/06_breseq/*.gd
cp "${GD_INNER}" "${GD_TOP}"
log "GenomeDiff: ${GD_TOP}" | tee -a "${STEP_LOG}"

# Quick mutation-count summary
if command -v gdtools &>/dev/null; then
    NMUT=$(grep -cE "^(SNP|SUB|INS|DEL|AMP|CON|INV|MOB)" "${GD_TOP}" || true)
    log "  ${SAMPLE}: ${NMUT} putative mutation(s) called" | tee -a "${STEP_LOG}"
fi

log "Step 06 done. breseq report: ${WORK}/output/index.html"
