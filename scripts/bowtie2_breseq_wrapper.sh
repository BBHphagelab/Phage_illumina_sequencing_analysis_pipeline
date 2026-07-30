#!/usr/bin/env bash
# =============================================================================
# bowtie2_breseq_wrapper.sh -- Manual standalone breseq + bowtie2 inspection.
# =============================================================================
# This script is OUTSIDE the main pipeline. It is meant for the user (Ivann)
# to re-run breseq quickly on an already-existing assembly when:
#
#   * step 03 flagged a sample and you want to manually compare reads
#     against ONE chosen contig (not the auto-picked best_contig).
#   * you tweaked --breseq-ref / --breseq-gbk and want to redo only step 06
#     for a single sample, with extra options (e.g. polymorphism mode).
#   * you want a quick bowtie2 alignment + samtools depth on top of breseq
#     output, for visual inspection in IGV.
#
# The script does NOT touch the regular pipeline output structure: it writes
# everything to <out-dir>/manual_breseq/<sample>/.
#
# Usage:
#   bash scripts/bowtie2_breseq_wrapper.sh \
#       --sample OM144 \
#       --reads-r1 /path/to/phage_R1.fastq.gz \
#       --reads-r2 /path/to/phage_R2.fastq.gz \
#       --reference /path/to/phage_ref.fasta \
#       [--gbk /path/to/phage_ref.gbk] \
#       [--out-dir /path/to/results] \
#       [--threads 12] \
#       [--polymorphism]
#
# Outputs (in <out-dir>/manual_breseq/<sample>/):
#   bowtie2/aln.bam, aln.bam.bai           sorted, indexed alignment
#   bowtie2/depth.tsv                      samtools depth -a
#   breseq/output/index.html               breseq HTML report
#   breseq/output/output.gd                GenomeDiff
#   wrapper.log                            this script's log
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config.sh"
source "${SCRIPT_DIR}/common.sh"

# ---- Defaults ---------------------------------------------------------------
SAMPLE=""
R1=""
R2=""
REF=""
GBK=""
OUT_DIR="${PWD}"
THREADS="${DEFAULT_THREADS}"
POLY="false"

print_help() {
    sed -n '3,40p' "$0"
}

# ---- Argument parsing -------------------------------------------------------
while [[ $# -gt 0 ]]; do
    case "$1" in
        --sample)        SAMPLE="$2";   shift 2 ;;
        --reads-r1)      R1="$2";       shift 2 ;;
        --reads-r2)      R2="$2";       shift 2 ;;
        --reference)     REF="$2";      shift 2 ;;
        --gbk)           GBK="$2";      shift 2 ;;
        --out-dir)       OUT_DIR="$2";  shift 2 ;;
        --threads)       THREADS="$2";  shift 2 ;;
        --polymorphism)  POLY="true";   shift ;;
        -h|--help)       print_help; exit 0 ;;
        *) die "Unknown arg: $1   (run with -h for help)" ;;
    esac
done

[[ -n "${SAMPLE}" ]] || die "--sample is required"
[[ -n "${R1}" ]]     || die "--reads-r1 is required"
[[ -n "${R2}" ]]     || die "--reads-r2 is required"
[[ -n "${REF}" ]]    || die "--reference is required"
check_file "${R1}"
check_file "${R2}"
check_file "${REF}"
[[ -z "${GBK}" ]] || check_file "${GBK}"

WORK="${OUT_DIR}/manual_breseq/${SAMPLE}"
BT2="${WORK}/bowtie2"
BRES="${WORK}/breseq"
LOG="${WORK}/wrapper.log"
mkdir -p "${BT2}" "${BRES}"

step_banner "Manual breseq wrapper [${SAMPLE}]"
log "Reference:  ${REF}"
log "GenBank:    ${GBK:-<none>}"
log "Reads:      ${R1} / ${R2}"
log "Output:     ${WORK}"
log "Polymorph.: ${POLY}"

# ---- 1. bowtie2 alignment for visual inspection -----------------------------
load_modules_align
require_tool bowtie2
require_tool samtools

REF_PREFIX="${BT2}/ref"
if [[ ! -s "${REF_PREFIX}.1.bt2" ]]; then
    log "Building bowtie2 index..."
    bowtie2-build --threads "${THREADS}" "${REF}" "${REF_PREFIX}" \
        2>&1 | tee -a "${LOG}"
fi

BAM="${BT2}/aln.bam"
log "Aligning reads with bowtie2..."
bowtie2 \
    -x "${REF_PREFIX}" \
    -1 "${R1}" -2 "${R2}" \
    -p "${THREADS}" \
    --very-sensitive \
    2>>"${LOG}" \
| samtools sort -@ "${THREADS}" -o "${BAM}" - \
    2>>"${LOG}"

samtools index "${BAM}"
log "Computing depth (samtools depth -a)..."
samtools depth -a "${BAM}" > "${BT2}/depth.tsv"

# Quick coverage summary
awk 'NR>0 { sum+=$3; n++ } END { if (n>0) printf "  mean depth: %.1fx over %d positions\n", sum/n, n }' \
    "${BT2}/depth.tsv" | tee -a "${LOG}"

# ---- 2. breseq variant calling ----------------------------------------------
load_modules_breseq
require_tool breseq

# Choose ONE source per sequence so breseq does not abort with
# "Duplicate information for sequence ... already loaded from '...fasta'".
# (Same logic as steps/06_breseq_single.sh -- see TROUBLESHOOTING.md
#  -> [INPUT] breseq duplicate sequence error.)
if [[ -n "${GBK}" ]] && gbk_has_sequence "${GBK}"; then
    REF_ARGS=( -r "${GBK}" )
    log "GenBank embeds DNA sequence -- using gbk alone (no fasta)."
elif [[ -n "${GBK}" ]]; then
    REF_ARGS=( -r "${REF}" -r "${GBK}" )
    log "Using fasta + gbk (gbk has annotations only, no embedded sequence)."
else
    REF_ARGS=( -r "${REF}" )
fi
EXTRA=()
[[ "${POLY}" == "true" ]] && EXTRA+=( --polymorphism-prediction )

# breseq refuses to write into a non-empty dir
rm -rf "${BRES}"
mkdir -p "${BRES}"

log "Running breseq..."
breseq \
    "${REF_ARGS[@]}" \
    -j "${THREADS}" \
    -o "${BRES}" \
    "${EXTRA[@]}" \
    "${R1}" "${R2}" \
    2>&1 | tee -a "${LOG}"

GD="${BRES}/output/output.gd"
[[ -s "${GD}" ]] || die "breseq did not produce ${GD}"

NMUT=$(grep -cE "^(SNP|SUB|INS|DEL|AMP|CON|INV|MOB)" "${GD}" || true)
log "  ${NMUT} putative mutation(s)"

# ---- 3. Friendly summary ----------------------------------------------------
log ""
log "Done."
log "  bowtie2 BAM:      ${BAM}"
log "  bowtie2 depth:    ${BT2}/depth.tsv"
log "  breseq HTML:      ${BRES}/output/index.html"
log "  GenomeDiff:       ${GD}"
log ""
log "To open in IGV: load ${REF} as the reference, then ${BAM}."
