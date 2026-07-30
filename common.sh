#!/usr/bin/env bash
# =============================================================================
# common.sh -- Helpers shared by every step script.
# Source AFTER config.sh.
# =============================================================================

# ---------------------------------------------------------------------------
# Logging / banners
# ---------------------------------------------------------------------------
log()  { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
warn() { echo "[WARN  $(date '+%H:%M:%S')] $*" >&2; }
die()  { echo "[ERROR $(date '+%H:%M:%S')] $*" >&2; exit 1; }

step_banner() {
    echo ""
    echo "============================================================"
    echo "  $*"
    echo "  $(date '+%Y-%m-%d %H:%M:%S')"
    echo "============================================================"
    echo ""
}

# ---------------------------------------------------------------------------
# File / tool checks
# ---------------------------------------------------------------------------
check_file() {
    [[ -f "$1" ]] || die "Required file not found: $1"
}

check_dir() {
    [[ -d "$1" ]] || die "Required directory not found: $1"
}

require_tool() {
    command -v "$1" &>/dev/null \
        || die "Tool not found on PATH: $1
         Did the correct module load function run? Check config.sh."
}

# ---------------------------------------------------------------------------
# GenBank introspection
# ---------------------------------------------------------------------------
# gbk_has_sequence FILE
#   Returns 0 (true) if the .gbk file contains an ORIGIN block followed by
#   actual DNA bases, 1 otherwise.
#
# Why we need this:
#   breseq accepts -r multiple times and merges references. If we pass BOTH
#   a fasta and a gbk that hold the SAME sequence ID with their own DNA
#   sequence, breseq aborts with:
#     "Duplicate information for sequence found in file 'X.gbk'!
#      DNA sequence for sequence 'NAME' was already loaded from 'Y.fasta'."
#   See TROUBLESHOOTING.md -> [INPUT] breseq duplicate sequence error.
#
# Detection: an annotated GenBank with embedded sequence has an "ORIGIN"
# line followed by lines like "        1 atcgatcgat ...". An annotation-only
# GenBank either omits ORIGIN entirely or has an empty ORIGIN block.
gbk_has_sequence() {
    local gbk="$1"
    [[ -f "$gbk" ]] || return 1
    awk '
        /^ORIGIN/                        { in_origin = 1; next }
        in_origin && /^[[:space:]]+[0-9]+[[:space:]]+[acgtnACGTN]/ {
            print "yes"; exit
        }
    ' "$gbk" | grep -q "yes"
}

# ---------------------------------------------------------------------------
# FASTQ utilities
# ---------------------------------------------------------------------------
count_reads() {
    # Count reads (records) in a FASTQ file, gzipped or not.
    local fq="$1"
    if [[ "$fq" == *.gz ]]; then
        zcat "$fq" | awk 'NR%4==1' | wc -l
    else
        awk 'NR%4==1' "$fq" | wc -l
    fi
}

assert_equal_read_counts() {
    # Hard sanity check: R1 and R2 FASTQ must have identical read counts.
    local r1="$1" r2="$2" label="${3:-unnamed}"
    local n1 n2
    n1=$(count_reads "$r1")
    n2=$(count_reads "$r2")
    if [[ "$n1" -ne "$n2" ]]; then
        die "R1/R2 read count mismatch at '${label}':
              R1=${n1} (${r1})
              R2=${n2} (${r2})
           Paired integrity broken -- assembly would be invalid."
    fi
    log "  Pair check OK (${label}): ${n1} pairs"
}

# ---------------------------------------------------------------------------
# Sample discovery -- strict OMXXX matching
# ---------------------------------------------------------------------------
# Given a sample ID (OMXXX) and READS_DIR, locate the R1 and R2 files.
# Match pattern (strict, avoids naive OM144 matching OM1440):
#   ^OM[0-9]{3}_S[0-9]+_L001_R[12]_001\.fastq(\.gz)?$
# Sets two variables: _FOUND_R1 and _FOUND_R2 (caller reads them).
# Dies if 0 or >1 paths are found for either mate.
find_sample_reads() {
    local sample="$1"
    local reads_dir="$2"
    _FOUND_R1=""
    _FOUND_R2=""

    # OMXXX check -- 3 digits exactly
    if [[ ! "$sample" =~ ^OM[0-9]{3}$ ]]; then
        die "Sample ID must match OMXXX (3 digits): got '$sample'"
    fi

    local r1_matches r2_matches
    # Use find + regex to be strict. maxdepth=1 -- reads must be at the top level.
    mapfile -t r1_matches < <(
        find "$reads_dir" -maxdepth 1 -type f \
            -regextype posix-extended \
            -regex ".*/${sample}_S[0-9]+_L001_R1_001\.fastq(\.gz)?$" \
            2>/dev/null | sort
    )
    mapfile -t r2_matches < <(
        find "$reads_dir" -maxdepth 1 -type f \
            -regextype posix-extended \
            -regex ".*/${sample}_S[0-9]+_L001_R2_001\.fastq(\.gz)?$" \
            2>/dev/null | sort
    )

    if [[ ${#r1_matches[@]} -eq 0 ]]; then
        echo "" >&2
        echo "[ERROR] Sample ${sample} not found in: ${reads_dir}" >&2
        echo "  Expected file matching: ${sample}_S<N>_L001_R1_001.fastq(.gz)?" >&2
        echo "  Files currently in the directory:" >&2
        find "$reads_dir" -maxdepth 1 -type f \
             \( -name "*_R1_001.fastq.gz" -o -name "*_R1_001.fastq" \) \
             -printf "    %f\n" 2>/dev/null \
             | sort | head -20 >&2
        echo "  Verify the OMXXX ID and the --reads-dir argument." >&2
        exit 1
    fi
    if [[ ${#r1_matches[@]} -gt 1 ]]; then
        die "Multiple R1 files match '${sample}' in ${reads_dir}:
$(printf '  %s\n' "${r1_matches[@]}")
         Keep only one per sample."
    fi
    if [[ ${#r2_matches[@]} -eq 0 ]]; then
        die "R1 found but R2 missing for '${sample}'.
         R1: ${r1_matches[0]}
         Expected R2: same filename with _R2_ instead of _R1_"
    fi
    if [[ ${#r2_matches[@]} -gt 1 ]]; then
        die "Multiple R2 files match '${sample}' in ${reads_dir}:
$(printf '  %s\n' "${r2_matches[@]}")"
    fi

    _FOUND_R1="${r1_matches[0]}"
    _FOUND_R2="${r2_matches[0]}"
}

# ---------------------------------------------------------------------------
# samples.tsv -- the authoritative map of every per-sample input the pipeline
# needs. Written once at the start of a run into OUT_DIR, read by every step.
#
# Columns (TAB-separated):
#   1. sample        (OMXXX)
#   2. r1            (absolute path to R1 fastq[.gz])
#   3. r2            (absolute path to R2 fastq[.gz])
#   4. phage_name    (e.g. LF73_P4 -- used as output prefix)
#   5. breseq_ref    (absolute path; per-sample reference for step 06; may be empty)
#   6. breseq_gbk    (absolute path; per-sample annotated reference; may be empty)
#
# Columns 5 and 6 are OPTIONAL and only consumed in breseq modes. Older
# 4-column TSV files remain readable: missing columns become empty strings.
# Line order == array index used by SLURM --array jobs.
# ---------------------------------------------------------------------------
read_samples_tsv() {
    # Populate SAMPLES / SAMPLE_R1 / SAMPLE_R2 / SAMPLE_PHAGE /
    # SAMPLE_BRESEQ_REF / SAMPLE_BRESEQ_GBK arrays.
    local tsv="${1:-${SAMPLES_TSV:-}}"
    [[ -f "$tsv" ]] || die "samples.tsv not found at: $tsv"
    SAMPLES=()
    declare -gA SAMPLE_R1=() SAMPLE_R2=() SAMPLE_PHAGE=() \
                SAMPLE_BRESEQ_REF=() SAMPLE_BRESEQ_GBK=()
    local sample r1 r2 phage bref bgbk
    while IFS=$'\t' read -r sample r1 r2 phage bref bgbk; do
        [[ -z "$sample" || "$sample" =~ ^# ]] && continue
        SAMPLES+=("$sample")
        SAMPLE_R1[$sample]="$r1"
        SAMPLE_R2[$sample]="$r2"
        SAMPLE_PHAGE[$sample]="$phage"
        SAMPLE_BRESEQ_REF[$sample]="${bref:-}"
        SAMPLE_BRESEQ_GBK[$sample]="${bgbk:-}"
    done < "$tsv"
    [[ ${#SAMPLES[@]} -gt 0 ]] || die "No sample entries found in $tsv"
}

# Given a sample index (0-based), echo "sample<TAB>r1<TAB>r2<TAB>phage".
# Used by SLURM array scripts: SAMPLE_LINE=$(sample_line_at $SLURM_ARRAY_TASK_ID)
sample_line_at() {
    local idx="$1"
    local tsv="${2:-${SAMPLES_TSV:-}}"
    [[ -f "$tsv" ]] || die "samples.tsv not found: $tsv"
    # Skip comment lines, pick the Nth data line (0-based)
    awk -v i="$idx" '!/^#/ && NF >= 3 { if (n==i) { print; exit } n++ }' "$tsv"
}

# ---------------------------------------------------------------------------
# Argument-parsing helpers
# ---------------------------------------------------------------------------
# Parse a "key:value,key:value" string into an associative array.
# Usage: parse_kv_list "OM144:LF73_P4,OM147:LI10_P4" MY_MAP
parse_kv_list() {
    local raw="$1"
    local -n _out_map="$2"
    _out_map=()
    [[ -z "$raw" ]] && return 0
    local pair
    IFS=',' read -ra PAIRS <<< "$raw"
    for pair in "${PAIRS[@]}"; do
        [[ "$pair" =~ ^([^:]+):(.+)$ ]] \
            || die "Invalid --phage-names entry: '$pair'. Expected OMXXX:NAME"
        _out_map["${BASH_REMATCH[1]}"]="${BASH_REMATCH[2]}"
    done
}

# ---------------------------------------------------------------------------
# Idempotence
# ---------------------------------------------------------------------------
should_skip() {
    # Returns 0 (skip) if RESUME=true AND the marker file exists AND non-empty.
    local marker="$1"
    [[ "${RESUME:-false}" == "true" && -s "$marker" ]]
}

# ---------------------------------------------------------------------------
# BLAST database resolver
# ---------------------------------------------------------------------------
# is_blast_index_prefix PREFIX
#   Returns 0 if PREFIX looks like an already-built BLAST nucleotide DB
#   (i.e., one of PREFIX.nhr / PREFIX.nin / PREFIX.nal / PREFIX.00.nhr exists).
#   The .nal sibling is what NCBI multi-volume DBs use (nt, RefSeq nuc, ...).
is_blast_index_prefix() {
    local p="$1"
    [[ -z "$p" ]] && return 1
    [[ -s "${p}.nhr"     ]] && return 0
    [[ -s "${p}.nin"     ]] && return 0
    [[ -s "${p}.nal"     ]] && return 0    # multi-volume alias
    [[ -s "${p}.00.nhr"  ]] && return 0    # first volume of multi-volume DB
    return 1
}

# resolve_blast_db
#   Prints to stdout a path the caller can pass to BLAST. The path is EITHER:
#     - a fasta file (caller will run makeblastdb on it once), OR
#     - an already-built BLAST DB *prefix* (no extension, with .nhr/.nal etc.
#       siblings); caller must skip makeblastdb for these.
#   Use is_blast_index_prefix() on the result to know which.
#
#   Resolution order:
#     1. $BLAST_DB_ARG          (CLI --blast-db; either fasta or prefix)
#     2. $BLAST_DB_FASTA        (config.sh; fasta to be indexed)
#     3. $BLAST_SYSTEM_DB_PREFIX (config.sh; prebuilt cluster DB, e.g.
#                                /local/databases/index/blast2/refseqn)
#     4. ${INPHARED_DEFAULT_DIR}/inphared.fa  (user-local INPHARED install)
#
#   Returns 1 (and prints nothing) if no candidate is usable.
resolve_blast_db() {
    local default_dir="${INPHARED_DEFAULT_DIR:-${HOME}/databases/inphared}"
    local c

    # 1 & 2: fasta or already-built index passed by user
    for c in "${BLAST_DB_ARG:-}" "${BLAST_DB_FASTA:-}"; do
        [[ -z "$c" ]] && continue
        if [[ -s "$c" ]]; then
            echo "$c"; return 0
        fi
        if is_blast_index_prefix "$c"; then
            echo "$c"; return 0
        fi
    done

    # 3: system-installed prebuilt DB (Pasteur Maestro defaults to refseqn)
    if [[ -n "${BLAST_SYSTEM_DB_PREFIX:-}" ]] \
       && is_blast_index_prefix "${BLAST_SYSTEM_DB_PREFIX}"; then
        echo "${BLAST_SYSTEM_DB_PREFIX}"; return 0
    fi

    # 4: user-local INPHARED install (built by scripts/setup_inphared_db.sh)
    if [[ -s "${default_dir}/inphared.fa" ]]; then
        echo "${default_dir}/inphared.fa"; return 0
    fi
    if is_blast_index_prefix "${default_dir}/inphared"; then
        echo "${default_dir}/inphared"; return 0
    fi

    return 1
}

# ---------------------------------------------------------------------------
# Elapsed-time helper
# ---------------------------------------------------------------------------
elapsed() {
    local s="$1" e
    e=$(date +%s)
    printf "%dm%ds" $(( (e-s)/60 )) $(( (e-s)%60 ))
}
