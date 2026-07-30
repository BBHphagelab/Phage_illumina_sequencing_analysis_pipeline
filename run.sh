#!/usr/bin/env bash
# =============================================================================
# run.sh -- Local / interactive pipeline runner for pipeline_phage_withAI
# =============================================================================
# For cluster submission with SLURM job arrays, use submit.sh instead.
# This script runs every sample sequentially in the current shell session.
#
# Usage:
#   bash run.sh \
#       --samples OM144,OM147 \
#       --reads-dir /path/to/reads/ \
#       --ref /path/to/OMM12_multifasta.fasta \
#       --out-dir /path/to/results/ \
#       --phage-names OM144:LF73_P4,OM147:LI10_P4 \
#       [--threads 12] [--memory-gb 60] \
#       [--mode denovo | denovo-with-breseq-single | denovo-with-breseq-multi] \
#       [--breseq-ref /path/to/phage_ref.fasta] \
#       [--breseq-gbk /path/to/phage_ref.gbk] \
#       [--blast-db /path/to/inphared.fa] \
#       [--steps 0,1,2] [--from 3] \
#       [--resume] [--force] [--dry-run]
#
# MANDATORY FLAGS: --samples, --reads-dir, --ref, --out-dir
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/config.sh"
source "${SCRIPT_DIR}/common.sh"

# ---------------------------------------------------------------------------
# Defaults (from config.sh) -- may be overridden by CLI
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
BRESEQ_REFS_CSV=""           # per-sample: "OM144:/path/to/LF73.fa,OM147:/path/to/LI10.fa"
BRESEQ_GBKS_CSV=""           # per-sample: same syntax for .gbk
BLAST_DB_ARG="${BLAST_DB_FASTA}"
STEPS_ARG=""
FROM_ARG=""
RESUME="false"
FORCE="false"
DRY_RUN="false"
SHOW_HELP="false"

print_help() {
    sed -n '3,25p' "$0"
    cat <<EOF

MODES
  denovo                       Steps 0..5: index, demix, assemble, flags,
                               annotate, BLAST. Produces the annotated phage
                               genome and a homology report.

  denovo-with-breseq-single    Same as denovo + step 06 breseq variant calling
                               for every sample against --breseq-ref.

  denovo-with-breseq-multi     Same as above + step 07 cross-clone comparison
                               (gdtools INTERSECT / SUBTRACT).

RESUME / RERUN
  --resume    Skip any step whose marker file shows it already completed.
  --force     Ignore existing outputs and rerun everything.
  --steps X   Comma-separated list: --steps 1,2,4
  --from N    Run step N and all later steps: --from 3

EXAMPLES
  bash run.sh --samples OM144 --reads-dir \$PWD/reads \\
              --ref \$PWD/ref/multifasta.fasta --out-dir \$PWD/results \\
              --phage-names OM144:LF73_P4

  bash run.sh --samples OM144,OM147 --reads-dir /data/B5034 \\
              --ref /refs/OMM12/multifasta.fasta --out-dir /scratch/run1 \\
              --phage-names OM144:LF73_P4,OM147:LI10_P4 \\
              --mode denovo-with-breseq-multi \\
              --breseq-ref /refs/phage/LF73P4.fasta \\
              --breseq-gbk /refs/phage/LF73P4_pharokka.gbk
EOF
}

# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------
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
        --resume)        RESUME="true";        shift ;;
        --force)         FORCE="true";         shift ;;
        --dry-run)       DRY_RUN="true";       shift ;;
        -h|--help)       SHOW_HELP="true";     shift ;;
        *)               echo "Unknown arg: $1" >&2; SHOW_HELP="true"; shift ;;
    esac
done

if [[ "$SHOW_HELP" == "true" ]]; then
    print_help
    exit 0
fi

# ---------------------------------------------------------------------------
# Validate mandatory args
# ---------------------------------------------------------------------------
[[ -n "$SAMPLES_CSV"  ]] || die "--samples is required (e.g. --samples OM144,OM147)"
[[ -n "$READS_DIR"    ]] || die "--reads-dir is required"
[[ -n "$REF_BACTERIA" ]] || die "--ref is required (bacterial multifasta)"
[[ -n "$OUT_DIR"      ]] || die "--out-dir is required (no default, by design)"

check_dir  "$READS_DIR"
check_file "$REF_BACTERIA"

case "$MODE" in
    denovo|denovo-with-breseq-single|denovo-with-breseq-multi) ;;
    *) die "Unknown --mode '$MODE'. Expected one of:
             denovo
             denovo-with-breseq-single
             denovo-with-breseq-multi" ;;
esac

# Per-sample breseq refs: parse CSV maps if provided. They override the global
# --breseq-ref / --breseq-gbk for the listed samples; samples not listed fall
# back to the global value.
declare -A BRESEQ_REF_MAP=() BRESEQ_GBK_MAP=()
parse_kv_list "$BRESEQ_REFS_CSV" BRESEQ_REF_MAP
parse_kv_list "$BRESEQ_GBKS_CSV" BRESEQ_GBK_MAP

if [[ "$MODE" != "denovo" ]]; then
    if [[ -n "$BRESEQ_REF" ]]; then
        check_file "$BRESEQ_REF"
        [[ -z "$BRESEQ_GBK" ]] || check_file "$BRESEQ_GBK"
    elif [[ ${#BRESEQ_REF_MAP[@]} -eq 0 ]]; then
        die "--mode '$MODE' requires either --breseq-ref <ref.fasta> (one for all)
         or --breseq-refs OM144:/path/to/A.fa,OM147:/path/to/B.fa (per-sample).
         A run with mixed phages MUST use --breseq-refs."
    fi
    # Validate each per-sample ref/gbk exists.
    for k in "${!BRESEQ_REF_MAP[@]}"; do check_file "${BRESEQ_REF_MAP[$k]}"; done
    for k in "${!BRESEQ_GBK_MAP[@]}"; do check_file "${BRESEQ_GBK_MAP[$k]}"; done
fi

if [[ "$RESUME" == "true" && "$FORCE" == "true" ]]; then
    die "--resume and --force are mutually exclusive."
fi

# ---------------------------------------------------------------------------
# Resolve samples + phage names
# ---------------------------------------------------------------------------
IFS=',' read -ra SAMPLES <<< "$SAMPLES_CSV"

declare -A PHAGE_NAME_MAP=()
parse_kv_list "$PHAGE_NAMES_CSV" PHAGE_NAME_MAP

# Locate R1/R2 for every requested sample BEFORE starting any step.
# Failing early avoids launching expensive jobs with broken inputs.
declare -A _R1_MAP=() _R2_MAP=()
log "Resolving sample reads from ${READS_DIR}..."
for s in "${SAMPLES[@]}"; do
    find_sample_reads "$s" "$READS_DIR"
    _R1_MAP[$s]="$_FOUND_R1"
    _R2_MAP[$s]="$_FOUND_R2"
    log "  ${s}  R1: $(basename "$_FOUND_R1")  R2: $(basename "$_FOUND_R2")"
done

# ---------------------------------------------------------------------------
# Auto-downgrade -multi to -single when only 1 sample is requested
# ---------------------------------------------------------------------------
if [[ "$MODE" == "denovo-with-breseq-multi" && ${#SAMPLES[@]} -lt 2 ]]; then
    warn "Mode 'denovo-with-breseq-multi' requires >=2 clones; got ${#SAMPLES[@]}."
    warn "Auto-downgrading to 'denovo-with-breseq-single' (step 07 will be skipped)."
    MODE="denovo-with-breseq-single"
fi

# ---------------------------------------------------------------------------
# Per-sample breseq ref/gbk resolution + final validation
# ---------------------------------------------------------------------------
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

# ---------------------------------------------------------------------------
# Write authoritative samples.tsv (6 columns; cols 5/6 empty in denovo mode)
# ---------------------------------------------------------------------------
mkdir -p "$OUT_DIR"
SAMPLES_TSV="${OUT_DIR}/samples.tsv"

{
    echo "# Generated by run.sh on $(date '+%Y-%m-%d %H:%M:%S')"
    echo "# Columns: sample<TAB>r1<TAB>r2<TAB>phage_name<TAB>breseq_ref<TAB>breseq_gbk"
    for s in "${SAMPLES[@]}"; do
        local_phage="${PHAGE_NAME_MAP[$s]:-unknown}"
        printf "%s\t%s\t%s\t%s\t%s\t%s\n" \
            "$s" "${_R1_MAP[$s]}" "${_R2_MAP[$s]}" "$local_phage" \
            "${_SREF_MAP[$s]:-}" "${_SGBK_MAP[$s]:-}"
    done
} > "$SAMPLES_TSV"

log "Wrote ${SAMPLES_TSV} (${#SAMPLES[@]} samples)"

# ---------------------------------------------------------------------------
# Resolve list of steps to run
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
# Export everything the step scripts need
# ---------------------------------------------------------------------------
export READS_DIR REF_BACTERIA OUT_DIR THREADS MEMORY_GB MODE
export BRESEQ_REF BRESEQ_GBK BLAST_DB_ARG
export SAMPLES_TSV RESUME FORCE DRY_RUN
export SCRIPT_DIR

# ---------------------------------------------------------------------------
# Banner
# ---------------------------------------------------------------------------
PIPELINE_LOG="${OUT_DIR}/pipeline.log"
exec > >(tee -a "$PIPELINE_LOG") 2>&1

echo ""
echo "============================================================"
echo "  pipeline_phage_withAI"
echo "  Date:       $(date '+%Y-%m-%d %H:%M:%S')"
echo "  Mode:       ${MODE}"
echo "  Samples:    ${SAMPLES[*]}"
echo "  Reads dir:  ${READS_DIR}"
echo "  Ref:        ${REF_BACTERIA}"
echo "  Out dir:    ${OUT_DIR}"
echo "  Steps:      ${STEPS_TO_RUN[*]}"
echo "  Threads:    ${THREADS}   Memory: ${MEMORY_GB} GB"
echo "============================================================"
echo ""

if [[ "$DRY_RUN" == "true" ]]; then
    log "[DRY-RUN] Nothing will be executed."
    exit 0
fi

# ---------------------------------------------------------------------------
# Step runner
# ---------------------------------------------------------------------------
PIPELINE_START=$(date +%s)
declare -A STEP_STATUS=() STEP_TIME=()

run_step_global() {
    # Steps that run once for the whole pipeline (index, compare).
    local NUM="$1" NAME="$2" SCRIPT="$3"

    if ! contains_step "$NUM"; then
        echo "  [SKIP] Step ${NUM}: ${NAME} (not selected)"; STEP_STATUS[$NUM]="skipped"; return
    fi

    echo ""
    echo "|-- Step ${NUM}: ${NAME} (global)"
    local t0; t0=$(date +%s)

    if bash "${SCRIPT_DIR}/steps/${SCRIPT}"; then
        STEP_STATUS[$NUM]="OK"; STEP_TIME[$NUM]=$(elapsed "$t0")
        echo "    Step ${NUM} OK in ${STEP_TIME[$NUM]}"
    else
        STEP_STATUS[$NUM]="FAILED"
        die "Step ${NUM} failed. To resume: bash run.sh --from ${NUM} ..."
    fi
}

run_step_per_sample() {
    # Steps that run independently for each sample (01, 02, 03, 04, 05, 06).
    local NUM="$1" NAME="$2" SCRIPT="$3"

    if ! contains_step "$NUM"; then
        echo "  [SKIP] Step ${NUM}: ${NAME} (not selected)"; STEP_STATUS[$NUM]="skipped"; return
    fi

    echo ""
    echo "|-- Step ${NUM}: ${NAME} (per-sample loop)"
    local t0; t0=$(date +%s)
    local failed_samples=()
    local s
    for s in "${SAMPLES[@]}"; do
        echo "    [${s}]"
        if ! SAMPLE="$s" bash "${SCRIPT_DIR}/steps/${SCRIPT}"; then
            failed_samples+=("$s")
        fi
    done

    if [[ ${#failed_samples[@]} -eq 0 ]]; then
        STEP_STATUS[$NUM]="OK"; STEP_TIME[$NUM]=$(elapsed "$t0")
        echo "    Step ${NUM} OK in ${STEP_TIME[$NUM]}"
    else
        STEP_STATUS[$NUM]="FAILED"
        die "Step ${NUM} failed for: ${failed_samples[*]}"
    fi
}

# ---------------------------------------------------------------------------
# Dispatch
# ---------------------------------------------------------------------------
run_step_global     0 "Build bacterial index"        "00_build_index.sh"
run_step_per_sample 1 "Demix + fastp QC"             "01_demix_and_qc.sh"
run_step_per_sample 2 "SPAdes assembly + best contig" "02_assemble.sh"
run_step_per_sample 3 "Contamination flags"          "03_flags_contamination.sh"
run_step_per_sample 4 "dnaapler + pharokka"          "04_reorient_annotate.sh"
run_step_per_sample 5 "BLAST vs phage DB"            "05_blast.sh"
run_step_per_sample 6 "breseq variant calling"       "06_breseq_single.sh"
run_step_global     7 "Multi-clone comparison"       "07_breseq_multi.sh"

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
TOTAL=$(elapsed "$PIPELINE_START")
echo ""
echo "============================================================"
echo "  Pipeline done -- total ${TOTAL}"
echo "============================================================"
printf "  %-4s  %-10s  %s\n" "Step" "Status" "Time"
for N in 0 1 2 3 4 5 6 7; do
    S="${STEP_STATUS[$N]:-}"
    [[ -z "$S" ]] && continue
    printf "  %-4s  %-10s  %s\n" "$N" "$S" "${STEP_TIME[$N]:-}"
done
echo ""
echo "  Key outputs: ${OUT_DIR}"
echo "  Full log:    ${PIPELINE_LOG}"
echo ""
