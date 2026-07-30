#!/usr/bin/env bash
# =============================================================================
# 03_flags_contamination.sh -- Per-sample flag detection + HTML report.
# =============================================================================
# For ONE sample at a time.
#
# Expected environment:
#   SAMPLE         OMXXX
#   OUT_DIR        pipeline output root
#   THREADS        integer
#   SAMPLES_TSV    read to resolve phage_name
#   RESUME         true|false
#   BLAST_DB_ARG   optional path to a BLAST nucleotide DB (fasta);
#                  triggers BLAST of top-2 contigs if a flag is raised.
#
# Goal:
#   - Run scripts/flag_contigs.py to compute connectivity / coverage / GC /
#     read-pair / terminal-overlap signals and decide a verdict:
#     clean | split_assembly | contamination | mixed | ambiguous
#   - If verdict != clean AND BLAST DB available, BLAST the top-2 largest
#     contigs against it (helps identify "same phage" vs "different thing").
#   - Feed everything into scripts/render_flags_html.py to write a
#     self-contained flags_report.html.
#   - Update ${OUT_DIR}/flags_index.html with a one-line entry per sample.
#
# Outputs (in $(flags_dir "$SAMPLE")):
#   flag_metrics.json          machine-parseable signals + verdict
#   flag_summary.tsv           one-line sample verdict (for aggregation)
#   flags_report.html          self-contained HTML, open in any browser
#   blast_top2.tsv             (only if flag) BLAST of top-2 contigs
#   step03.log                 step-specific log
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config.sh"
source "${SCRIPT_DIR}/common.sh"

[[ -n "${SAMPLE:-}" ]] || die "03_flags_contamination.sh: \$SAMPLE is required"

step_banner "Step 03 -- Flags / contamination [${SAMPLE}]"

load_modules_flags
require_tool python3
# bowtie2 is optional here (step 01 already loaded it once; we load it again
# so read-bridging works in a fresh shell). Same for samtools. blastn is
# loaded if BLAST_DB_ARG is set.
module load bowtie2/2.5.4 samtools/1.21 2>/dev/null || true

read_samples_tsv "${SAMPLES_TSV}"
PHAGE_NAME="${SAMPLE_PHAGE[$SAMPLE]:-unknown}"

OUT="$(flags_dir "$SAMPLE")"
ASM="$(assemble_dir "$SAMPLE")"
DEMIX="$(demix_dir "$SAMPLE")"
SPADES_OUT="${ASM}/spades"
BEST="${ASM}/best_contig.fasta"
STEP_LOG="${OUT}/step03.log"
JSON="${OUT}/flag_metrics.json"
HTML="${OUT}/flags_report.html"
SUMMARY="${OUT}/flag_summary.tsv"
BLAST_TSV="${OUT}/blast_top2.tsv"

mkdir -p "${OUT}"

check_file "${SPADES_OUT}/scaffolds.fasta"
check_file "${SPADES_OUT}/scaffolds.paths"
check_file "${SPADES_OUT}/assembly_graph_with_scaffolds.gfa"
check_file "${BEST}"
check_file "${DEMIX}/phage_R1.fastq.gz"
check_file "${DEMIX}/phage_R2.fastq.gz"

# ---- Idempotence ------------------------------------------------------------
if [[ "${RESUME:-false}" == "true" && -s "${HTML}" && -s "${JSON}" ]]; then
    log "Flags report already exists for ${SAMPLE} -- skipping."
    log "  (Delete ${HTML} to force rerun.)"
    exit 0
fi

# ---- Resolve best-contig header (without leading '>') -----------------------
BEST_NAME=$(head -1 "${BEST}" | sed 's/^>//')
log "best_contig header: ${BEST_NAME}" | tee -a "${STEP_LOG}"

# ---- 1. Run flag_contigs.py -------------------------------------------------
log "Computing flag signals (Python)..." | tee -a "${STEP_LOG}"
python3 "${SCRIPT_DIR}/scripts/flag_contigs.py" \
    --sample     "${SAMPLE}" \
    --scaffolds  "${SPADES_OUT}/scaffolds.fasta" \
    --paths      "${SPADES_OUT}/scaffolds.paths" \
    --gfa        "${SPADES_OUT}/assembly_graph_with_scaffolds.gfa" \
    --best-name  "${BEST_NAME}" \
    --reads-r1   "${DEMIX}/phage_R1.fastq.gz" \
    --reads-r2   "${DEMIX}/phage_R2.fastq.gz" \
    --out-dir    "${OUT}" \
    --top-n       "${FLAG_TOP_N}" \
    --min-length  "${MIN_CONTIG_SIZE}" \
    --cov-sim     "${FLAG_COV_SIMILARITY}" \
    --gc-sim      "${FLAG_GC_SIMILARITY}" \
    --min-bridge-pairs "${FLAG_BRIDGE_PAIRS_MIN}" \
    --terminal-window    "${FLAG_TERMINAL_WINDOW}" \
    --terminal-identity  "${FLAG_TERMINAL_IDENTITY}" \
    --terminal-length    "${FLAG_TERMINAL_LENGTH}" \
    --threads   "${THREADS}" \
    2>&1 | tee -a "${STEP_LOG}"

[[ -s "${JSON}" ]] || die "flag_contigs.py did not produce ${JSON}"

# ---- 2. Extract verdict from the JSON (tiny python one-liner) ---------------
VERDICT=$(python3 -c "import json,sys; print(json.load(open('${JSON}'))['verdict'])")
log "Verdict: ${VERDICT}" | tee -a "${STEP_LOG}"

# ---- 3. BLAST top-2 (always, when DB available and BLAST_TOP2_IN_STEP03=true) ---
# We BLAST the top-2 contigs independently of the flag verdict, so the report
# always shows hits and the user never sees a "BLAST skipped" message just
# because the verdict happens to be "clean". This costs a few BLAST minutes
# per sample. To skip BLAST in step 03 entirely (e.g. to save time on a
# large cohort), set BLAST_TOP2_IN_STEP03="false" in config.sh.
RUN_BLAST="false"
RESOLVED_BLAST_DB=""
if [[ "${BLAST_TOP2_IN_STEP03}" == "true" ]]; then
    if RESOLVED_BLAST_DB="$(resolve_blast_db)"; then
        RUN_BLAST="true"
        log "BLAST DB resolved: ${RESOLVED_BLAST_DB}" | tee -a "${STEP_LOG}"
    else
        log "BLAST_TOP2_IN_STEP03=true but no BLAST DB resolved." \
            "Skipping BLAST in step 03. To enable, choose one:" \
            "  - pass --blast-db <fasta-or-prefix> on the CLI;" \
            "  - set BLAST_SYSTEM_DB_PREFIX in config.sh to a prebuilt cluster DB" \
            "    (Maestro default: /local/databases/index/blast2/refseqn);" \
            "  - set BLAST_DB_FASTA in config.sh to a fasta to be indexed; or" \
            "  - install INPHARED via scripts/setup_inphared_db.sh." \
            | tee -a "${STEP_LOG}"
    fi
fi

if [[ "${RUN_BLAST}" == "true" ]]; then
    log "BLASTing top-2 contigs vs ${RESOLVED_BLAST_DB} (verdict=${VERDICT})" \
        | tee -a "${STEP_LOG}"
    load_modules_blast
    require_tool blastn

    # resolve_blast_db can return EITHER a fasta (we makeblastdb it once) OR
    # an already-built BLAST DB prefix (cluster system DB, INPHARED prebuilt,
    # etc.). Detect which and skip makeblastdb when not needed.
    if is_blast_index_prefix "${RESOLVED_BLAST_DB}"; then
        DB_PREFIX="${RESOLVED_BLAST_DB}"
        log "Using prebuilt BLAST DB: ${DB_PREFIX} (no makeblastdb needed)" \
            | tee -a "${STEP_LOG}"
    else
        require_tool makeblastdb
        DB_PREFIX="${RESOLVED_BLAST_DB%.*}"
        if ! is_blast_index_prefix "${DB_PREFIX}"; then
            log "Building BLAST nucleotide DB from ${RESOLVED_BLAST_DB}" \
                | tee -a "${STEP_LOG}"
            makeblastdb -dbtype nucl -in "${RESOLVED_BLAST_DB}" -out "${DB_PREFIX}" \
                2>&1 | tee -a "${STEP_LOG}"
        fi
    fi

    # Extract top-2 contigs (by length) from scaffolds.fasta using the names
    # recorded in flag_metrics.json (order is length-desc).
    TOP2_FA="${OUT}/tmp/top2.fasta"
    mkdir -p "$(dirname "${TOP2_FA}")"
    python3 - <<PYEOF
import json, re
j = json.load(open("${JSON}"))
targets = [c["name"] for c in j["top_contigs"][:2]]
keep = {n: True for n in targets}
write = False
with open("${SPADES_OUT}/scaffolds.fasta") as fi, open("${TOP2_FA}", "w") as fo:
    for line in fi:
        if line.startswith(">"):
            name = line[1:].rstrip()
            write = name in keep
        if write:
            fo.write(line)
PYEOF

    blastn \
        -query   "${TOP2_FA}" \
        -db      "${DB_PREFIX}" \
        -evalue  "${BLAST_EVALUE}" \
        -max_target_seqs "${BLAST_MAX_TARGETS}" \
        -num_threads "${THREADS}" \
        -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle" \
        -out     "${BLAST_TSV}" \
        2>&1 | tee -a "${STEP_LOG}"

    log "BLAST hits written to ${BLAST_TSV}" | tee -a "${STEP_LOG}"
    # Reload flags modules in case step 04 runs next
    load_modules_flags
fi

# ---- 4. Render the HTML report ----------------------------------------------
BLAST_ARG=""
[[ -s "${BLAST_TSV}" ]] && BLAST_ARG="--blast-top2 ${BLAST_TSV}"

log "Rendering HTML report..." | tee -a "${STEP_LOG}"
python3 "${SCRIPT_DIR}/scripts/render_flags_html.py" \
    --json "${JSON}" \
    --out  "${HTML}" \
    ${BLAST_ARG} \
    --sample "${SAMPLE}" \
    --phage-name "${PHAGE_NAME}" \
    --out-dir-hint "${OUT_DIR}" \
    2>&1 | tee -a "${STEP_LOG}"

[[ -s "${HTML}" ]] || die "render_flags_html.py did not produce ${HTML}"

# ---- 5. Update the global flags_index.html ----------------------------------
# Simple aggregator: rebuild from all existing flag_summary.tsv files.
INDEX_HTML="${OUT_DIR}/flags_index.html"
python3 "${SCRIPT_DIR}/scripts/build_flags_index.py" \
    --out-dir  "${OUT_DIR}" \
    --index    "${INDEX_HTML}" \
    2>&1 | tee -a "${STEP_LOG}" || \
    warn "Could not refresh ${INDEX_HTML} (non-fatal)."

log "Step 03 done: ${HTML}"
log "   Verdict: ${VERDICT}"
log "   Global index: ${INDEX_HTML}"
