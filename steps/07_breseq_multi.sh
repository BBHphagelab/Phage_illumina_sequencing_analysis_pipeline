#!/usr/bin/env bash
# =============================================================================
# 07_breseq_multi.sh -- Cross-sample comparison of breseq mutations.
# =============================================================================
# GLOBAL step (runs once for all samples). Only invoked in mode
# denovo-with-breseq-multi. Aggregates the per-sample .gd files produced
# by step 06 and computes:
#
#   INTERSECT   -- mutations present in EVERY clone (parental / common)
#   UNIQUE_X    -- mutations present in clone X but in no other clone
#                  (computed via SUBTRACT)
#   COMPARE     -- multi-sample HTML table with each clone as a column
#
# Inputs (already in place from step 06):
#   ${OUT_DIR}/<sample>/06_breseq/<sample>.gd          per-sample GD
#   ${BRESEQ_REF} (and optionally ${BRESEQ_GBK})       reference for COMPARE
#
# Outputs (in $(compare_dir)):
#   intersect.gd                            mutations common to all clones
#   unique/<sample>.gd                      mutations specific to <sample>
#   compare.html                            gdtools COMPARE multi-sample table
#   compare_summary.tsv                     one row per (sample, mutation) with type
#   step07.log
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config.sh"
source "${SCRIPT_DIR}/common.sh"

step_banner "Step 07 -- breseq multi-clone comparison"

load_modules_breseq
require_tool gdtools

read_samples_tsv "${SAMPLES_TSV}"

# ---- Validate that all samples share the SAME reference --------------------
# gdtools COMPARE / INTERSECT / SUBTRACT only make biological sense when every
# clone was called against the same parental genome. If a mixed cohort is
# detected (different references in samples.tsv), refuse with a clear hint.
declare -A _REFS_SEEN=() _GBKS_SEEN=()
for s in "${SAMPLES[@]}"; do
    r="${SAMPLE_BRESEQ_REF[$s]:-${BRESEQ_REF:-}}"
    g="${SAMPLE_BRESEQ_GBK[$s]:-${BRESEQ_GBK:-}}"
    [[ -n "$r" ]] && _REFS_SEEN["$r"]=1
    [[ -n "$g" ]] && _GBKS_SEEN["$g"]=1
done

if [[ ${#_REFS_SEEN[@]} -eq 0 ]]; then
    die "Step 07: no breseq reference found for any sample.
         Pass --breseq-ref or --breseq-refs."
fi
if [[ ${#_REFS_SEEN[@]} -gt 1 ]]; then
    {
        echo "[ERROR] Step 07 refuses to run on a mixed-reference cohort."
        echo "  ${#_REFS_SEEN[@]} distinct breseq references detected:"
        for r in "${!_REFS_SEEN[@]}"; do echo "    $r"; done
        echo "  gdtools INTERSECT / SUBTRACT / COMPARE only make sense"
        echo "  for clones of the SAME phage. Run one cohort per phage:"
        echo "    bash submit.sh --samples OM144,OM145 --breseq-ref /path/LF73_P4.fa ..."
        echo "    bash submit.sh --samples OM147,OM148 --breseq-ref /path/LI10_P4.fa ..."
    } >&2
    exit 1
fi

# Single canonical ref/gbk for the COMPARE call below.
BRESEQ_REF=$(printf "%s" "${!_REFS_SEEN[@]}")
check_file "${BRESEQ_REF}"
if [[ ${#_GBKS_SEEN[@]} -eq 1 ]]; then
    BRESEQ_GBK=$(printf "%s" "${!_GBKS_SEEN[@]}")
    check_file "${BRESEQ_GBK}"
else
    BRESEQ_GBK=""
fi
log "Step 07 reference: ${BRESEQ_REF}"
[[ -n "${BRESEQ_GBK}" ]] && log "Step 07 GenBank:   ${BRESEQ_GBK}"

OUT="$(compare_dir)"
UNIQUE_DIR="${OUT}/unique"
INTERSECT_GD="${OUT}/intersect.gd"
COMPARE_HTML="${OUT}/compare.html"
SUMMARY_TSV="${OUT}/compare_summary.tsv"
STEP_LOG="${OUT}/step07.log"

mkdir -p "${OUT}" "${UNIQUE_DIR}"

# ---- Collect per-sample .gd paths -------------------------------------------
GD_FILES=()
MISSING=()
for s in "${SAMPLES[@]}"; do
    f="$(breseq_dir "$s")/${s}.gd"
    if [[ -s "${f}" ]]; then
        GD_FILES+=( "${f}" )
    else
        MISSING+=( "${s}" )
    fi
done

if [[ ${#MISSING[@]} -gt 0 ]]; then
    die "Missing per-sample .gd files for: ${MISSING[*]}
         Run step 06 (breseq single) for these samples first.
         Example: bash run.sh --steps 6 --samples ${MISSING[*]} ..."
fi
[[ ${#GD_FILES[@]} -ge 2 ]] \
    || die "Multi-clone comparison needs at least 2 samples; got ${#GD_FILES[@]}."

log "Comparing ${#GD_FILES[@]} clones: ${SAMPLES[*]}" | tee -a "${STEP_LOG}"

# ---- Idempotence ------------------------------------------------------------
if [[ "${RESUME:-false}" == "true" && -s "${COMPARE_HTML}" && -s "${INTERSECT_GD}" ]]; then
    log "Multi-clone outputs already exist -- skipping. Delete ${OUT} to rerun."
    exit 0
fi

# ---- INTERSECT: mutations common to all clones ------------------------------
log "Computing INTERSECT (mutations common to all clones)..." \
    | tee -a "${STEP_LOG}"
gdtools INTERSECT \
    -o "${INTERSECT_GD}" \
    "${GD_FILES[@]}" \
    2>&1 | tee -a "${STEP_LOG}"

NCOMMON=$(grep -cE "^(SNP|SUB|INS|DEL|AMP|CON|INV|MOB)" "${INTERSECT_GD}" || true)
log "  ${NCOMMON} common mutation(s) (likely parental background)." \
    | tee -a "${STEP_LOG}"

# ---- SUBTRACT per sample: mutations unique to one clone ---------------------
log "Computing SUBTRACT (mutations unique to each clone)..." \
    | tee -a "${STEP_LOG}"

for i in "${!GD_FILES[@]}"; do
    me="${GD_FILES[$i]}"
    sample_name="${SAMPLES[$i]}"
    others=()
    for j in "${!GD_FILES[@]}"; do
        [[ "$j" != "$i" ]] && others+=( "${GD_FILES[$j]}" )
    done
    out_gd="${UNIQUE_DIR}/${sample_name}.gd"

    # gdtools SUBTRACT  : mutations in ME but not in ANY of the OTHERS.
    # Syntax: gdtools SUBTRACT -o out.gd ME.gd OTHER1.gd OTHER2.gd ...
    gdtools SUBTRACT \
        -o "${out_gd}" \
        "${me}" "${others[@]}" \
        2>&1 | tee -a "${STEP_LOG}" >/dev/null

    NUNIQ=$(grep -cE "^(SNP|SUB|INS|DEL|AMP|CON|INV|MOB)" "${out_gd}" || true)
    log "  ${sample_name}: ${NUNIQ} unique mutation(s)" | tee -a "${STEP_LOG}"
done

# ---- COMPARE: multi-sample HTML table ---------------------------------------
# COMPARE needs a reference. Use gbk if available (gives gene context).
COMPARE_REF=( -r "${BRESEQ_REF}" )
[[ -n "${BRESEQ_GBK:-}" ]] && COMPARE_REF=( -r "${BRESEQ_GBK}" )

log "Building gdtools COMPARE table -> ${COMPARE_HTML}" \
    | tee -a "${STEP_LOG}"

gdtools COMPARE \
    "${COMPARE_REF[@]}" \
    -o "${COMPARE_HTML}" \
    "${GD_FILES[@]}" \
    2>&1 | tee -a "${STEP_LOG}"

[[ -s "${COMPARE_HTML}" ]] || die "gdtools COMPARE did not produce ${COMPARE_HTML}"

# ---- Flat TSV (sample, type, position, gene, etc.) for piping --------------
# We re-walk every .gd, including unique/* and intersect, to produce a long-
# format TSV easy to grep / load into pandas.
{
    printf "sample\tstatus\ttype\tposition\tdetails\n"
    for i in "${!GD_FILES[@]}"; do
        s="${SAMPLES[$i]}"
        gd="${GD_FILES[$i]}"
        awk -v s="$s" -v st="all" '
            /^(SNP|SUB|INS|DEL|AMP|CON|INV|MOB)\t/ {
                printf "%s\t%s\t%s\t%s\t%s\n", s, st, $1, $4,
                       substr($0, index($0,$5))
            }' "${gd}"
        gdu="${UNIQUE_DIR}/${s}.gd"
        if [[ -s "${gdu}" ]]; then
            awk -v s="$s" -v st="unique" '
                /^(SNP|SUB|INS|DEL|AMP|CON|INV|MOB)\t/ {
                    printf "%s\t%s\t%s\t%s\t%s\n", s, st, $1, $4,
                           substr($0, index($0,$5))
                }' "${gdu}"
        fi
    done
    if [[ -s "${INTERSECT_GD}" ]]; then
        awk -v s="ALL" -v st="intersect" '
            /^(SNP|SUB|INS|DEL|AMP|CON|INV|MOB)\t/ {
                printf "%s\t%s\t%s\t%s\t%s\n", s, st, $1, $4,
                       substr($0, index($0,$5))
            }' "${INTERSECT_GD}"
    fi
} > "${SUMMARY_TSV}"

log "Step 07 done."
log "  COMPARE (HTML):  ${COMPARE_HTML}"
log "  INTERSECT (GD):  ${INTERSECT_GD}    (${NCOMMON} common mutations)"
log "  Per-clone unique: ${UNIQUE_DIR}/<sample>.gd"
log "  Long-format TSV:  ${SUMMARY_TSV}"
