#!/usr/bin/env bash
# =============================================================================
# 05_blast.sh -- BLAST the final reoriented contig against a phage DB.
# =============================================================================
# Per-sample. Runs blastn of the reoriented contig produced by step 04
# against BLAST_DB_ARG (typically INPHARED nucleotide). The goal is to
# confirm "this is phage X, related to phage Y" and provide a homology
# table the user can attach to a notebook entry.
#
# Note: step 03 may already have BLAST'd the top-2 contigs (if a flag was
# raised). Step 05 is the canonical "final" BLAST on the chosen, reoriented,
# annotated phage genome -- the artefact that is shared with biologists.
#
# Expected environment:
#   SAMPLE         OMXXX
#   BLAST_DB_ARG   path to fasta DB (built once by step 03 or here)
#   THREADS        integer
#   RESUME         true|false
#
# Inputs:
#   <annotate_dir>/dnaapler/${SAMPLE}_reoriented.fasta   (preferred)
#   <assemble_dir>/best_contig.fasta                     (fallback)
#
# Outputs (in $(blast_dir "$SAMPLE")):
#   blast_full.tsv         all hits (outfmt 6 with stitle)
#   blast_top10.tsv        the 10 best hits per query (parsed)
#   blast_summary.tsv      one-line: sample\tbest_hit_title\tpident\tlength\tevalue
#   blast_report.html      simple HTML showing the hits table
#   step05.log
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config.sh"
source "${SCRIPT_DIR}/common.sh"

[[ -n "${SAMPLE:-}" ]] || die "05_blast.sh: \$SAMPLE is required"

step_banner "Step 05 -- BLAST [${SAMPLE}]"

read_samples_tsv "${SAMPLES_TSV}"
PHAGE_NAME="${SAMPLE_PHAGE[$SAMPLE]:-$SAMPLE}"

OUT="$(blast_dir "$SAMPLE")"
STEP_LOG="${OUT}/step05.log"
HITS_TSV="${OUT}/blast_full.tsv"
TOP10_TSV="${OUT}/blast_top10.tsv"
SUMMARY="${OUT}/blast_summary.tsv"
REPORT_HTML="${OUT}/blast_report.html"

mkdir -p "${OUT}"

# ---- Resolve query (reoriented preferred, best_contig as fallback) ----------
REORIENTED="$(annotate_dir "$SAMPLE")/dnaapler/${SAMPLE}_reoriented.fasta"
BEST="$(assemble_dir "$SAMPLE")/best_contig.fasta"
if [[ -s "${REORIENTED}" ]]; then
    QRY="${REORIENTED}"
elif [[ -s "${BEST}" ]]; then
    QRY="${BEST}"
    warn "Reoriented FASTA missing -- BLASTing the un-reoriented best_contig."
else
    die "No query FASTA available. Run step 02 (and ideally step 04) first."
fi
log "Query: ${QRY}" | tee -a "${STEP_LOG}"

# ---- Idempotence ------------------------------------------------------------
if [[ "${RESUME:-false}" == "true" && -s "${REPORT_HTML}" && -s "${HITS_TSV}" ]]; then
    log "BLAST report already exists -- skipping. (Delete ${REPORT_HTML} to rerun.)"
    exit 0
fi

# ---- BLAST DB ---------------------------------------------------------------
RESOLVED_BLAST_DB=""
if ! RESOLVED_BLAST_DB="$(resolve_blast_db)"; then
    cat > "${REPORT_HTML}" <<EOF
<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>
<title>BLAST skipped &mdash; ${SAMPLE}</title>
<style>body{font-family:sans-serif;margin:2em 3em;color:#222}
h1{font-size:1.4em}code{background:#eee;padding:.05em .3em;border-radius:2px}
.box{background:#fff8d6;border-left:4px solid #c8a800;padding:.6em 1em;margin:1em 0}
</style></head><body>
<h1>BLAST not run for <code>${SAMPLE}</code></h1>
<div class="box"><b>Why:</b> no INPHARED / phage BLAST database was found
on this machine. The pipeline does not ship a database; it must be installed
once by you on the cluster.</div>
<p>To enable BLAST, choose <em>one</em> of:</p>
<ol>
  <li>Point the pipeline at a system-installed BLAST DB on the cluster
      (no download needed): set <code>BLAST_SYSTEM_DB_PREFIX</code> in
      <code>config.sh</code> to the DB <em>prefix</em> (no extension), or pass
      <code>--blast-db &lt;prefix&gt;</code>. On Pasteur Maestro, RefSeq
      nucleotide is at <code>/local/databases/index/blast2/refseqn</code>
      (run <code>ls /local/databases/index/blast2/*.nal</code> to see all
      multi-volume DBs available).</li>
  <li>Point the pipeline at a fasta you already have:<br>
      <code>--blast-db /path/to/your.fa</code> (or set
      <code>BLAST_DB_FASTA</code> in <code>config.sh</code>). The pipeline
      builds the index once.</li>
  <li>Run the bundled installer once on a login node:<br>
      <code>bash scripts/setup_inphared_db.sh</code><br>
      It will download INPHARED into <code>${INPHARED_DEFAULT_DIR:-~/databases/inphared}</code>
      and build the nucleotide BLAST DB. Future runs find it automatically.
      Note: the upstream URL has changed in the past -- if the download
      fails, override with <code>INPHARED_URL=https://millardlab-inphared.s3.climb.ac.uk/&lt;DATE&gt;_genomes_excluding_refseq.fa.gz</code>.</li>
  <li>Skip the database entirely and BLAST manually: upload<br>
      <code>${QRY}</code><br>
      to <a href="https://blast.ncbi.nlm.nih.gov/Blast.cgi">NCBI BLAST</a>
      or to a local Galaxy instance.</li>
</ol>
<p>Once a database is in place, rerun step 05 with:<br>
<code>bash run.sh --steps 5 --resume ...</code></p>
</body></html>
EOF
    echo -e "${SAMPLE}\tNO_BLAST_DB\t-\t-\t-" > "${SUMMARY}"
    warn "No BLAST DB resolvable -- step 05 produced a 'how to install' HTML for ${SAMPLE}."
    exit 0
fi

log "BLAST DB resolved: ${RESOLVED_BLAST_DB}" | tee -a "${STEP_LOG}"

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
        log "Building BLAST nucleotide DB from ${RESOLVED_BLAST_DB}..." \
            | tee -a "${STEP_LOG}"
        makeblastdb -dbtype nucl -in "${RESOLVED_BLAST_DB}" -out "${DB_PREFIX}" \
            2>&1 | tee -a "${STEP_LOG}"
    fi
fi

# ---- Run BLAST --------------------------------------------------------------
log "Running blastn (evalue=${BLAST_EVALUE}, max_targets=${BLAST_MAX_TARGETS})..." \
    | tee -a "${STEP_LOG}"

blastn \
    -query   "${QRY}" \
    -db      "${DB_PREFIX}" \
    -evalue  "${BLAST_EVALUE}" \
    -max_target_seqs "${BLAST_MAX_TARGETS}" \
    -num_threads "${THREADS}" \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle" \
    -out     "${HITS_TSV}" \
    2>&1 | tee -a "${STEP_LOG}"

if [[ ! -s "${HITS_TSV}" ]]; then
    warn "BLAST returned no hits for ${SAMPLE}."
    echo "${SAMPLE}	NO_HITS	-	-	-" > "${SUMMARY}"
fi

# ---- Top-10 + summary -------------------------------------------------------
# Sort by bitscore desc and keep top 10
sort -t $'\t' -k12,12gr "${HITS_TSV}" | head -10 > "${TOP10_TSV}" || true

if [[ -s "${TOP10_TSV}" ]]; then
    BEST_HIT=$(head -1 "${TOP10_TSV}")
    BEST_TITLE=$(echo "${BEST_HIT}" | cut -f13)
    BEST_IDENT=$(echo "${BEST_HIT}" | cut -f3)
    BEST_LEN=$(echo "${BEST_HIT}" | cut -f4)
    BEST_E=$(echo "${BEST_HIT}" | cut -f11)
    printf "%s\t%s\t%s\t%s\t%s\n" \
        "${SAMPLE}" "${BEST_TITLE}" "${BEST_IDENT}" "${BEST_LEN}" "${BEST_E}" \
        > "${SUMMARY}"
    log "Top hit: ${BEST_TITLE} (${BEST_IDENT}% over ${BEST_LEN} bp)" \
        | tee -a "${STEP_LOG}"
fi

# ---- Render minimal HTML report ---------------------------------------------
python3 - <<PYEOF > "${REPORT_HTML}"
import html, sys
sample = "${SAMPLE}"
phage_name = "${PHAGE_NAME:-}"
hits = []
try:
    with open("${TOP10_TSV}") as fh:
        for line in fh:
            parts = line.rstrip().split("\t")
            if len(parts) >= 12:
                hits.append(parts)
except FileNotFoundError:
    pass

print("<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>")
print(f"<title>BLAST report &mdash; {sample}</title>")
print("""<style>
body { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Arial,
       sans-serif; margin: 2em 3em; color: #222; }
h1 { font-size: 1.4em; margin-bottom: 0.3em; }
table { border-collapse: collapse; width: 100%; margin-top: 1em;
        font-size: 0.9em; }
th, td { padding: 0.35em 0.55em; border-bottom: 1px solid #ddd;
         text-align: left; }
th { background: #eee; }
td.num { text-align: right; font-variant-numeric: tabular-nums; }
.sub { color: #666; font-size: 0.9em; }
code { background: #eee; padding: 0.05em 0.3em; border-radius: 2px; }
</style></head><body>""")

print(f"<h1>BLAST hits &mdash; <code>{sample}</code></h1>")
print(f"<p class='sub'>Query: {html.escape('${QRY}')}<br>")
print(f"DB: {html.escape('${RESOLVED_BLAST_DB}')}</p>")

if not hits:
    print("<p>No BLAST hits returned. The query may be very divergent from the database.</p>")
else:
    print("<table><thead><tr>"
          "<th>Subject title</th>"
          "<th class='num'>% identity</th><th class='num'>Length</th>"
          "<th class='num'>Mismatches</th>"
          "<th class='num'>E-value</th><th class='num'>Bitscore</th>"
          "</tr></thead><tbody>")
    for r in hits:
        title = r[12] if len(r) >= 13 else r[1]
        print("<tr>"
              f"<td>{html.escape(title)[:140]}</td>"
              f"<td class='num'>{r[2]}</td>"
              f"<td class='num'>{r[3]}</td>"
              f"<td class='num'>{r[4]}</td>"
              f"<td class='num'>{r[10]}</td>"
              f"<td class='num'>{r[11]}</td>"
              "</tr>")
    print("</tbody></table>")

print("<p class='sub'>Top 10 hits, sorted by bitscore. See "
      "<code>blast_full.tsv</code> for the full output.</p>")
print("</body></html>")
PYEOF

log "Step 05 done: ${REPORT_HTML}"
