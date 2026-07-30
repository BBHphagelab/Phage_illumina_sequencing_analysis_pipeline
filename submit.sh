#!/usr/bin/env bash
# =============================================================================
# submit.sh -- SLURM submission for pipeline_phage_withAI
# =============================================================================
# Same CLI as run.sh, but instead of running each step inline we submit:
#   - step 00 / 07 as single jobs (global)
#   - steps 01..06 as job arrays (one task per sample)
#   - chained with --dependency=afterok so each step waits on the previous one.
#
# Usage example (mirror of run.sh):
#   bash submit.sh \
#       --samples OM144,OM147 \
#       --reads-dir /pasteur/.../B5034 \
#       --ref       /pasteur/.../OMM12_multifasta.fasta \
#       --out-dir   /pasteur/.../results_run1 \
#       --phage-names OM144:LF73_P4,OM147:LI10_P4 \
#       --mode      denovo-with-breseq-multi \
#       --breseq-ref /pasteur/.../LF73_P4.fasta \
#       --breseq-gbk /pasteur/.../LF73_P4.gbk \
#       --partition fast \
#       --account my_account \
#       --threads 12 --memory-gb 60 \
#       [--blast-db /pasteur/.../inphared.fa] \
#       [--steps 0,1,2 | --from 3] \
#       [--resume]
#
# What gets printed:
#   - The sbatch job id of every submission, with its dependency
#   - The full chain so you can copy it for later --dependency=afterany linking
#
# Notes:
#   * MANDATORY flags: --samples, --reads-dir, --ref, --out-dir
#   * --partition / --account default to config.sh values; can be overridden.
#   * Each job inherits its time/memory/CPUs from config.sh (TIME_*, MEM_*).
#   * --dry-run prints the sbatch lines but does NOT submit.
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/config.sh"
source "${SCRIPT_DIR}/common.sh"

# ---------------------------------------------------------------------------
# Defaults (mirrored from run.sh + SLURM extras)
# ---------------------------------------------------------------------------
SAMPLES_CSV=""
READS_DIR=""
REF_BACTERIA=""
OUT_DIR=""
PHAGE_NAMES_CSV=""
THREADS="${DEFAULT_THREADS}"
MEMORY_GB="${DEFAULT_MEMORY_GB}"
MODE="${DEFAULT_MODE}"
BRESEQ_REF=""
BRESEQ_GBK=""
BRESEQ_REFS_CSV=""
BRESEQ_GBKS_CSV=""
BLAST_DB_ARG="${BLAST_DB_FASTA}"
STEPS_ARG=""
FROM_ARG=""
RESUME="false"
DRY_RUN="false"
SHOW_HELP="false"

PARTITION="${SLURM_PARTITION}"
ACCOUNT="${SLURM_ACCOUNT}"
EMAIL="${SLURM_EMAIL}"
MAIL_TYPE="${SLURM_MAIL_TYPE}"

print_help() {
    sed -n '3,40p' "$0"
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --samples)       SAMPLES_CSV="$2";     shift 2 ;;
        --reads-dir)     READS_DIR="$2";       shift 2 ;;
        --ref)           REF_BACTERIA="$2";    shift 2 ;;
        --out-dir)       OUT_DIR="$2";         shift 2 ;;
        --phage-names)   PHAGE_NAMES_CSV="$2"; shift 2 ;;
        --threads)       THREADS="$2";         shift 2 ;;
        --memory-gb)     MEMORY_GB="$2";       shift 2 ;;
        --mode)          MODE="$2";            shift 2 ;;
        --breseq-ref)    BRESEQ_REF="$2";      shift 2 ;;
        --breseq-gbk)    BRESEQ_GBK="$2";      shift 2 ;;
        --breseq-refs)   BRESEQ_REFS_CSV="$2"; shift 2 ;;
        --breseq-gbks)   BRESEQ_GBKS_CSV="$2"; shift 2 ;;
        --blast-db)      BLAST_DB_ARG="$2";    shift 2 ;;
        --steps)         STEPS_ARG="$2";       shift 2 ;;
        --from)          FROM_ARG="$2";        shift 2 ;;
        --partition)     PARTITION="$2";       shift 2 ;;
        --account)       ACCOUNT="$2";         shift 2 ;;
        --email)         EMAIL="$2";           shift 2 ;;
        --mail-type)     MAIL_TYPE="$2";       shift 2 ;;
        --resume)        RESUME="true";        shift ;;
        --dry-run)       DRY_RUN="true";       shift ;;
        -h|--help)       SHOW_HELP="true";     shift ;;
        *)               echo "Unknown arg: $1" >&2; SHOW_HELP="true"; shift ;;
    esac
done

if [[ "$SHOW_HELP" == "true" ]]; then
    print_help; exit 0
fi

# ---------------------------------------------------------------------------
# Validation (same as run.sh)
# ---------------------------------------------------------------------------
[[ -n "$SAMPLES_CSV"  ]] || die "--samples is required"
[[ -n "$READS_DIR"    ]] || die "--reads-dir is required"
[[ -n "$REF_BACTERIA" ]] || die "--ref is required"
[[ -n "$OUT_DIR"      ]] || die "--out-dir is required"
check_dir  "$READS_DIR"
check_file "$REF_BACTERIA"

case "$MODE" in
    denovo|denovo-with-breseq-single|denovo-with-breseq-multi) ;;
    *) die "Unknown --mode '$MODE'" ;;
esac

declare -A BRESEQ_REF_MAP=() BRESEQ_GBK_MAP=()
parse_kv_list "$BRESEQ_REFS_CSV" BRESEQ_REF_MAP
parse_kv_list "$BRESEQ_GBKS_CSV" BRESEQ_GBK_MAP

if [[ "$MODE" != "denovo" ]]; then
    if [[ -n "$BRESEQ_REF" ]]; then
        check_file "$BRESEQ_REF"
        [[ -z "$BRESEQ_GBK" ]] || check_file "$BRESEQ_GBK"
    elif [[ ${#BRESEQ_REF_MAP[@]} -eq 0 ]]; then
        die "--mode '$MODE' requires either --breseq-ref <ref.fasta> (one for all)
         or --breseq-refs OM144:/path/to/A.fa,OM147:/path/to/B.fa (per-sample)."
    fi
    for k in "${!BRESEQ_REF_MAP[@]}"; do check_file "${BRESEQ_REF_MAP[$k]}"; done
    for k in "${!BRESEQ_GBK_MAP[@]}"; do check_file "${BRESEQ_GBK_MAP[$k]}"; done
fi

command -v sbatch &>/dev/null || die "sbatch not found -- are you on a SLURM cluster?"

# ---------------------------------------------------------------------------
# Resolve samples + write samples.tsv (same logic as run.sh)
# ---------------------------------------------------------------------------
IFS=',' read -ra SAMPLES <<< "$SAMPLES_CSV"

declare -A PHAGE_NAME_MAP=()
parse_kv_list "$PHAGE_NAMES_CSV" PHAGE_NAME_MAP

declare -A _R1_MAP=() _R2_MAP=()
log "Resolving sample reads from ${READS_DIR}..."
for s in "${SAMPLES[@]}"; do
    find_sample_reads "$s" "$READS_DIR"
    _R1_MAP[$s]="$_FOUND_R1"
    _R2_MAP[$s]="$_FOUND_R2"
done

# Auto-downgrade -multi to -single when only 1 sample is requested
if [[ "$MODE" == "denovo-with-breseq-multi" && ${#SAMPLES[@]} -lt 2 ]]; then
    warn "Mode 'denovo-with-breseq-multi' requires >=2 clones; got ${#SAMPLES[@]}."
    warn "Auto-downgrading to 'denovo-with-breseq-single' (step 07 will be skipped)."
    MODE="denovo-with-breseq-single"
fi

# Per-sample breseq ref/gbk resolution + final validation
declare -A _SREF_MAP=() _SGBK_MAP=()
if [[ "$MODE" != "denovo" ]]; then
    for s in "${SAMPLES[@]}"; do
        sref="${BRESEQ_REF_MAP[$s]:-${BRESEQ_REF:-}}"
        sgbk="${BRESEQ_GBK_MAP[$s]:-${BRESEQ_GBK:-}}"
        [[ -n "$sref" ]] || die "Sample '$s' has no breseq reference.
         Provide --breseq-ref <global.fa> or --breseq-refs ${s}:<path>"
        check_file "$sref"
        [[ -z "$sgbk" ]] || check_file "$sgbk"
        _SREF_MAP[$s]="$sref"
        _SGBK_MAP[$s]="$sgbk"
    done
fi

mkdir -p "$OUT_DIR"
SAMPLES_TSV="${OUT_DIR}/samples.tsv"
{
    echo "# Generated by submit.sh on $(date '+%Y-%m-%d %H:%M:%S')"
    echo "# Columns: sample<TAB>r1<TAB>r2<TAB>phage_name<TAB>breseq_ref<TAB>breseq_gbk"
    for s in "${SAMPLES[@]}"; do
        local_phage="${PHAGE_NAME_MAP[$s]:-unknown}"
        printf "%s\t%s\t%s\t%s\t%s\t%s\n" \
            "$s" "${_R1_MAP[$s]}" "${_R2_MAP[$s]}" "$local_phage" \
            "${_SREF_MAP[$s]:-}" "${_SGBK_MAP[$s]:-}"
    done
} > "$SAMPLES_TSV"
log "Wrote ${SAMPLES_TSV} (${#SAMPLES[@]} samples)"

NSAMPLES=${#SAMPLES[@]}
ARRAY_RANGE="0-$((NSAMPLES - 1))"

# ---------------------------------------------------------------------------
# Resolve list of steps to submit
# ---------------------------------------------------------------------------
case "$MODE" in
    denovo)                       ALL_STEPS=(0 1 2 3 4 5) ;;
    denovo-with-breseq-single)    ALL_STEPS=(0 1 2 3 4 5 6) ;;
    denovo-with-breseq-multi)     ALL_STEPS=(0 1 2 3 4 5 6 7) ;;
esac

if [[ -n "$STEPS_ARG" ]]; then
    IFS=',' read -ra STEPS_TO_RUN <<< "$STEPS_ARG"
elif [[ -n "$FROM_ARG" ]]; then
    STEPS_TO_RUN=()
    for s in "${ALL_STEPS[@]}"; do
        [[ "$s" -ge "$FROM_ARG" ]] && STEPS_TO_RUN+=("$s")
    done
else
    STEPS_TO_RUN=( "${ALL_STEPS[@]}" )
fi

contains_step() {
    local t="$1" s
    for s in "${STEPS_TO_RUN[@]}"; do [[ "$s" == "$t" ]] && return 0; done
    return 1
}

# ---------------------------------------------------------------------------
# Common sbatch flags: partition, account, mail
# ---------------------------------------------------------------------------
COMMON_FLAGS=()
[[ -n "$PARTITION" ]] && COMMON_FLAGS+=( --partition="$PARTITION" )
[[ -n "$ACCOUNT"   ]] && COMMON_FLAGS+=( --account="$ACCOUNT" )
[[ -n "$EMAIL"     ]] && COMMON_FLAGS+=( --mail-user="$EMAIL" --mail-type="$MAIL_TYPE" )

# Environment passed to every job. Putting it in --export keeps each
# slurm script free of CLI parsing.
EXPORT_VARS="ALL,PIPELINE_DIR=${SCRIPT_DIR},READS_DIR=${READS_DIR},"
EXPORT_VARS+="REF_BACTERIA=${REF_BACTERIA},OUT_DIR=${OUT_DIR},"
EXPORT_VARS+="THREADS=${THREADS},MEMORY_GB=${MEMORY_GB},MODE=${MODE},"
EXPORT_VARS+="BRESEQ_REF=${BRESEQ_REF},BRESEQ_GBK=${BRESEQ_GBK},"
EXPORT_VARS+="BLAST_DB_ARG=${BLAST_DB_ARG},SAMPLES_TSV=${SAMPLES_TSV},"
EXPORT_VARS+="RESUME=${RESUME}"

# Logs dir for SLURM stdout/err
LOG_DIR="${OUT_DIR}/slurm_logs"
mkdir -p "${LOG_DIR}"

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
do_submit() {
    # Echo the command, optionally execute it. Returns the job id on stdout.
    local cmd="$*"
    echo "  + ${cmd}" >&2
    if [[ "${DRY_RUN}" == "true" ]]; then
        echo "DRYRUN_$RANDOM"   # placeholder id so dependency chains keep going
        return 0
    fi
    local out
    out=$(eval "${cmd}")
    # sbatch prints "Submitted batch job <id>"
    echo "${out}" | awk '{print $NF}'
}

submit_array() {
    local NUM="$1" NAME="$2" SLURM_FILE="$3" TIME="$4" MEM="$5"
    local PREV_DEP="$6"
    local depflag=""
    [[ -n "$PREV_DEP" ]] && depflag="--dependency=afterok:${PREV_DEP}"

    local id
    id=$(do_submit sbatch \
        --job-name="phage_${NUM}_${NAME}" \
        --array="${ARRAY_RANGE}" \
        --time="${TIME}" \
        --mem="${MEM}G" \
        --cpus-per-task="${THREADS}" \
        --output="${LOG_DIR}/%x-%A_%a.out" \
        --error="${LOG_DIR}/%x-%A_%a.out" \
        --export="${EXPORT_VARS}" \
        "${COMMON_FLAGS[@]}" \
        ${depflag} \
        "${SCRIPT_DIR}/slurm/${SLURM_FILE}" )
    echo "  => job id ${id}  (array ${ARRAY_RANGE})" >&2
    echo "${id}"
}

submit_single() {
    local NUM="$1" NAME="$2" SLURM_FILE="$3" TIME="$4" MEM="$5"
    local PREV_DEP="$6"
    local depflag=""
    [[ -n "$PREV_DEP" ]] && depflag="--dependency=afterok:${PREV_DEP}"

    local id
    id=$(do_submit sbatch \
        --job-name="phage_${NUM}_${NAME}" \
        --time="${TIME}" \
        --mem="${MEM}G" \
        --cpus-per-task="${THREADS}" \
        --output="${LOG_DIR}/%x-%j.out" \
        --error="${LOG_DIR}/%x-%j.out" \
        --export="${EXPORT_VARS}" \
        "${COMMON_FLAGS[@]}" \
        ${depflag} \
        "${SCRIPT_DIR}/slurm/${SLURM_FILE}" )
    echo "  => job id ${id}" >&2
    echo "${id}"
}

# ---------------------------------------------------------------------------
# Banner
# ---------------------------------------------------------------------------
echo ""
echo "============================================================"
echo "  pipeline_phage_withAI -- SLURM submission"
echo "  Date:       $(date '+%Y-%m-%d %H:%M:%S')"
echo "  Mode:       ${MODE}"
echo "  Samples:    ${SAMPLES[*]}    (array ${ARRAY_RANGE})"
echo "  Reads dir:  ${READS_DIR}"
echo "  Ref:        ${REF_BACTERIA}"
echo "  Out dir:    ${OUT_DIR}"
echo "  Steps:      ${STEPS_TO_RUN[*]}"
echo "  Partition:  ${PARTITION:-<cluster default>}"
echo "  Account:    ${ACCOUNT:-<none>}"
echo "  Threads:    ${THREADS}   Memory: ${MEMORY_GB} GB"
echo "  Logs dir:   ${LOG_DIR}"
[[ "${DRY_RUN}" == "true" ]] && echo "  DRY-RUN mode (no jobs will be submitted)"
echo "============================================================"
echo ""

# ---------------------------------------------------------------------------
# Submit each step
# ---------------------------------------------------------------------------
PREV=""
declare -A SUBMITTED_IDS=()

if contains_step 0; then
    echo "-- Step 0: build bacterial index"
    PREV=$(submit_single  0 "index"    "00_index.slurm"    "${TIME_INDEX}"    "${MEM_INDEX}"    "${PREV}")
    SUBMITTED_IDS[0]="${PREV}"
fi
if contains_step 1; then
    echo "-- Step 1: demix + fastp QC (array)"
    PREV=$(submit_array   1 "demix"    "01_demix.slurm"    "${TIME_DEMIX}"    "${MEM_DEMIX}"    "${PREV}")
    SUBMITTED_IDS[1]="${PREV}"
fi
if contains_step 2; then
    echo "-- Step 2: SPAdes assembly (array)"
    PREV=$(submit_array   2 "assemble" "02_assemble.slurm" "${TIME_ASSEMBLE}" "${MEM_ASSEMBLE}" "${PREV}")
    SUBMITTED_IDS[2]="${PREV}"
fi
if contains_step 3; then
    echo "-- Step 3: contamination flags (array)"
    PREV=$(submit_array   3 "flags"    "03_flags.slurm"    "${TIME_FLAGS}"    "${MEM_FLAGS}"    "${PREV}")
    SUBMITTED_IDS[3]="${PREV}"
fi
if contains_step 4; then
    echo "-- Step 4: dnaapler + pharokka (array)"
    PREV=$(submit_array   4 "annotate" "04_annotate.slurm" "${TIME_ANNOTATE}" "${MEM_ANNOTATE}" "${PREV}")
    SUBMITTED_IDS[4]="${PREV}"
fi
if contains_step 5; then
    echo "-- Step 5: BLAST vs phage DB (array)"
    PREV=$(submit_array   5 "blast"    "05_blast.slurm"    "${TIME_BLAST}"    "${MEM_BLAST}"    "${PREV}")
    SUBMITTED_IDS[5]="${PREV}"
fi
if contains_step 6 && [[ "${MODE}" != "denovo" ]]; then
    echo "-- Step 6: breseq single (array)"
    PREV=$(submit_array   6 "breseq"   "06_breseq.slurm"   "${TIME_BRESEQ}"   "${MEM_BRESEQ}"   "${PREV}")
    SUBMITTED_IDS[6]="${PREV}"
fi
if contains_step 7 && [[ "${MODE}" == "denovo-with-breseq-multi" ]]; then
    echo "-- Step 7: multi-clone comparison (single)"
    PREV=$(submit_single  7 "compare"  "07_compare.slurm"  "${TIME_COMPARE}"  "${MEM_COMPARE}"  "${PREV}")
    SUBMITTED_IDS[7]="${PREV}"
fi

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
echo ""
echo "============================================================"
echo "  Submitted job chain"
echo "============================================================"
for N in 0 1 2 3 4 5 6 7; do
    if [[ -n "${SUBMITTED_IDS[$N]:-}" ]]; then
        printf "  step %s -> %s\n" "$N" "${SUBMITTED_IDS[$N]}"
    fi
done
echo ""
echo "  Watch progress:    squeue -u \$USER"
echo "  Watch logs:        tail -F ${LOG_DIR}/*.out"
echo "  Cancel everything: scancel -u \$USER -n phage_00_index,phage_01_demix,..."
echo ""
[[ "${DRY_RUN}" == "true" ]] && echo "  (dry-run -- no jobs were actually submitted)"
echo ""
