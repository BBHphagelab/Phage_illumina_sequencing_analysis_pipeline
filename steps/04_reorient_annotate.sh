#!/usr/bin/env bash
# =============================================================================
# 04_reorient_annotate.sh -- dnaapler reorientation + pharokka annotation.
# =============================================================================
# Per-sample. Two-stage chain (option B from the original spec):
#
#   1. dnaapler ${DNAAPLER_MODE}  -- rotates the contig so that terL (or the
#                                    chosen marker gene) starts at position 1.
#                                    This makes the assembled phage genome
#                                    directly comparable to reference phages
#                                    in databases.
#   2. pharokka.py                -- annotates the reoriented contig
#                                    (CDSs via prodigal, tRNAs, CRISPR, etc.).
#                                    We do NOT pass --dnaapler to pharokka
#                                    because dnaapler already ran in step 1.
#
# Expected environment:
#   SAMPLE         OMXXX
#   OUT_DIR        pipeline output root
#   THREADS        integer
#   SAMPLES_TSV    used to resolve phage_name (for output prefix)
#   RESUME         true|false
#
# Inputs:
#   <assemble_dir>/best_contig.fasta        (from step 02)
#
# Outputs (in $(annotate_dir "$SAMPLE")):
#   dnaapler/                       full dnaapler output
#   dnaapler/${SAMPLE}_reoriented.fasta   the reoriented contig (input to pharokka)
#   pharokka/                       full pharokka output
#   pharokka/${SAMPLE}.gbk          annotated GenBank file (used by breseq)
#   pharokka/${SAMPLE}.gff
#   pharokka/${SAMPLE}_summary.tsv
#   step04.log
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config.sh"
source "${SCRIPT_DIR}/common.sh"

[[ -n "${SAMPLE:-}" ]] || die "04_reorient_annotate.sh: \$SAMPLE is required"

step_banner "Step 04 -- dnaapler + pharokka [${SAMPLE}]"

load_modules_annotate
require_tool dnaapler
require_tool pharokka.py

read_samples_tsv "${SAMPLES_TSV}"
PHAGE_NAME="${SAMPLE_PHAGE[$SAMPLE]:-$SAMPLE}"

OUT="$(annotate_dir "$SAMPLE")"
DNA_OUT="${OUT}/dnaapler"
PHA_OUT="${OUT}/pharokka"
STEP_LOG="${OUT}/step04.log"
mkdir -p "${OUT}"

BEST="$(assemble_dir "$SAMPLE")/best_contig.fasta"
check_file "${BEST}"

REORIENTED="${DNA_OUT}/${SAMPLE}_reoriented.fasta"
GBK_FINAL="${PHA_OUT}/${SAMPLE}.gbk"

# ---- Idempotence ------------------------------------------------------------
if [[ "${RESUME:-false}" == "true" && -s "${GBK_FINAL}" ]]; then
    log "Annotation already exists for ${SAMPLE} (${GBK_FINAL}) -- skipping."
    log "  Delete ${PHA_OUT} to force rerun."
    exit 0
fi

# ---- 1. dnaapler reorient ---------------------------------------------------
if [[ "${RESUME:-false}" == "true" && -s "${REORIENTED}" ]]; then
    log "Reoriented contig already exists -- skipping dnaapler." \
        | tee -a "${STEP_LOG}"
else
    log "Running dnaapler ${DNAAPLER_MODE} on ${BEST}..." | tee -a "${STEP_LOG}"
    rm -rf "${DNA_OUT}"
    set +e
    dnaapler "${DNAAPLER_MODE}" \
        --input  "${BEST}" \
        --output "${DNA_OUT}" \
        --prefix "${SAMPLE}" \
        --threads "${THREADS}" \
        2>&1 | tee -a "${STEP_LOG}"
    rc=${PIPESTATUS[0]}
    set -e

    if [[ $rc -ne 0 || ! -s "${REORIENTED}" ]]; then
        warn "dnaapler ${DNAAPLER_MODE} could not reorient ${SAMPLE} " \
             "(rc=$rc, no marker gene found?)."
        warn "Falling back to the un-reoriented best_contig.fasta for pharokka."
        mkdir -p "${DNA_OUT}"
        cp "${BEST}" "${REORIENTED}"
        echo "DNAAPLER_FALLBACK=true" >> "${STEP_LOG}"
    fi
fi

[[ -s "${REORIENTED}" ]] || die "Reoriented FASTA missing: ${REORIENTED}"

# ---- 2. pharokka annotate ---------------------------------------------------
# Resolve PHAROKKA_DB: explicit config wins, then env var set by the module,
# then a sane default.
PHA_DB="${PHAROKKA_DB_DIR:-${PHAROKKA_DB:-${HOME}/pharokka_db}}"
if [[ ! -d "${PHA_DB}" ]]; then
    die "pharokka database not found: ${PHA_DB}
         Set PHAROKKA_DB_DIR in config.sh or export PHAROKKA_DB.
         Build it once with:
             install_databases.py -o /path/to/pharokka_db"
fi
log "pharokka DB: ${PHA_DB}" | tee -a "${STEP_LOG}"

# Wipe a stale pharokka output (it refuses to write into a non-empty folder)
rm -rf "${PHA_OUT}"
mkdir -p "${PHA_OUT}"

log "Running pharokka.py (gene predictor: ${PHAROKKA_GENE_PREDICTOR})..." \
    | tee -a "${STEP_LOG}"
pharokka.py \
    --infile  "${REORIENTED}" \
    --outdir  "${PHA_OUT}" \
    --prefix  "${SAMPLE}" \
    --database "${PHA_DB}" \
    --threads "${THREADS}" \
    --gene_predictor "${PHAROKKA_GENE_PREDICTOR}" \
    --force \
    2>&1 | tee -a "${STEP_LOG}"

[[ -s "${GBK_FINAL}" ]] || die "pharokka did not produce ${GBK_FINAL}.
                                 See ${STEP_LOG}."

# Compact summary line for quick scanning
NCDS=$(grep -c "^     CDS" "${GBK_FINAL}" || true)
NTRNA=$(grep -c "^     tRNA" "${GBK_FINAL}" || true)
log "Annotation OK -- ${NCDS} CDS, ${NTRNA} tRNA in ${GBK_FINAL}" \
    | tee -a "${STEP_LOG}"

log "Step 04 done: ${PHA_OUT}/${SAMPLE}.{gbk,gff,faa,ffn}"
log "  dnaapler: ${DNA_OUT}/${SAMPLE}_reoriented.fasta"
log "  pharokka: ${GBK_FINAL}"
