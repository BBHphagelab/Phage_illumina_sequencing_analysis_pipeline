#!/usr/bin/env bash
# =============================================================================
# config.sh -- Central configuration for pipeline_phage_withAI
# =============================================================================
# Sourced by run.sh, submit.sh and every step script.
# Edit the DEFAULTS block below to change global defaults; every value can
# also be overridden from the command line (see run.sh --help).
# =============================================================================

# ---------------------------------------------------------------------------
# DEFAULTS (can all be overridden via CLI flags in run.sh)
# ---------------------------------------------------------------------------

# Pipeline mode:
#   denovo                      -> 00,01,02,03,04,05 (assembly + annotation + BLAST)
#   denovo-with-breseq-single   -> denovo + 06 (one clone vs reference)
#   denovo-with-breseq-multi    -> denovo + 06 + 07 (many clones vs reference, INTERSECT/SUBTRACT)
DEFAULT_MODE="denovo"

# Compute resources
DEFAULT_THREADS=12
DEFAULT_MEMORY_GB=60          # SPAdes cap -- keep a few GB below node's total

# Contamination detection (step 03)
MIN_CONTIG_SIZE=10000         # bp -- below this, a contig is a k-mer artefact
CONTA_COV_THRESHOLD=0.10      # 10% -- a second contig at >=10% of the best
                              #        contig's coverage is a potential contaminant
COV_TARGET_MIN=20             # best_contig coverage must be >= this (best contig rule)
COV_TARGET_LOW=50             # info flag if best_contig cov < 50x
COV_TARGET_HIGH=200           # info flag if best_contig cov > 200x (possible artefact)

# Flag detection granular thresholds (step 03)
FLAG_TOP_N=5                  # number of top-by-length contigs to analyze in detail
FLAG_COV_SIMILARITY=0.25      # |cov_i-cov_best| / cov_best < this -> "same-population"
FLAG_GC_SIMILARITY=2.5        # |gc_i-gc_best| (percentage points) < this -> "same-genome"
FLAG_BRIDGE_PAIRS_MIN=20      # min read pairs with mates on different contigs -> "bridge"
FLAG_TERMINAL_WINDOW=2000     # bp at contig ends to check for terminal overlap
FLAG_TERMINAL_IDENTITY=95     # min % identity for terminal overlap
FLAG_TERMINAL_LENGTH=100      # min overlap length (bp)

# BLAST top-2 contigs inside step 03 (in addition to the final BLAST in step 05).
# When "true", step 03 BLASTs the two longest contigs against the resolved DB
# regardless of the flag verdict (clean / split_assembly / contamination / ...).
# This costs a few extra BLAST minutes per sample but means the flags HTML
# report ALWAYS shows BLAST hits for the top-2 contigs -- no "BLAST skipped"
# messages. Set to "false" to BLAST only in step 05.
BLAST_TOP2_IN_STEP03="true"

# fastp QC parameters (justified in README)
FASTP_Q="20"                  # --qualified_quality_phred
FASTP_LEN="30"                # --length_required (50bp reads, keep short-but-usable)

# SLURM defaults (empty = use cluster's own default).
# Pasteur Maestro: standard partition is "common"; "fast" is short jobs (<2h).
SLURM_PARTITION="common"      # override with --partition on submit.sh
SLURM_ACCOUNT=""              # empty -> no --account flag
SLURM_EMAIL="csivelle"        # mail user for --mail-user
SLURM_MAIL_TYPE="begin,end,fail"

# Walltimes per step (hh:mm:ss) -- tweak if your samples are unusually large
TIME_INDEX="00:30:00"
TIME_DEMIX="04:00:00"
TIME_ASSEMBLE="06:00:00"
TIME_FLAGS="00:30:00"
TIME_ANNOTATE="02:00:00"
TIME_BLAST="02:00:00"
TIME_BRESEQ="04:00:00"
TIME_COMPARE="00:30:00"

# Memory per step (GB)
MEM_INDEX=8
MEM_DEMIX=32
MEM_ASSEMBLE=60
MEM_FLAGS=4
MEM_ANNOTATE=16
MEM_BLAST=16
MEM_BRESEQ=32
MEM_COMPARE=4

# Pharokka annotation database (step 04). If empty, the pipeline will look
# for the env var PHAROKKA_DB set by the module, then fall back to ~/pharokka_db.
PHAROKKA_DB_DIR=""            # e.g. "/data/databases/pharokka_db"
PHAROKKA_GENE_PREDICTOR="prodigal"   # phanotate | prodigal | prodigal-gv

# dnaapler mode (step 04). "phage" looks for terL; "all" tries multiple markers.
DNAAPLER_MODE="phage"

# BLAST database (optional -- if no DB is found, step 05 will produce an
# HTML report stating that BLAST was skipped and pointing the user to NCBI/
# Galaxy for manual analysis).
#
# Resolution order (see common.sh::resolve_blast_db):
#   1. CLI flag           --blast-db /path/to/inphared.fa  (or prebuilt prefix)
#   2. config value       BLAST_DB_FASTA below             (fasta to be indexed)
#   3. config value       BLAST_SYSTEM_DB_PREFIX below     (prebuilt index)
#   4. Default install    ${INPHARED_DEFAULT_DIR}/inphared.fa
#                         (built once by scripts/setup_inphared_db.sh)
#
# resolve_blast_db accepts EITHER a fasta path (the pipeline will makeblastdb
# it once into siblings .nhr/.nin/.nsq) OR a BLAST nucleotide DB *prefix*
# (a path with no extension whose siblings are .nhr/.nin/.nsq, or .nal for
# multi-volume DBs like NCBI nt / RefSeq nucleotide).
BLAST_DB_FASTA=""             # e.g. "/data/databases/inphared/latest.fa"

# System BLAST DB prefix (no extension). Defaults to RefSeq nucleotide on
# Maestro: that DB lives at /local/databases/index/blast2/refseqn (multi-
# volume, indexed by refseqn.nal), set as $BLASTDB by the blast+ module.
# RefSeq nucleotide is curated and contains representative phage genomes
# (incl. LF73_P4 / LI10_P4 family hosts), so it is a reasonable default for
# step 05 phage identification. Override on a different cluster, or set to
# "" to disable this fallback.
BLAST_SYSTEM_DB_PREFIX="${BLAST_SYSTEM_DB_PREFIX:-/local/databases/index/blast2/refseqn}"

INPHARED_DEFAULT_DIR="${HOME}/databases/inphared"
BLAST_MAX_TARGETS=25
BLAST_EVALUE="1e-5"

# breseq (steps 06 / 07). Polymorphism mode is for clonal isolates evolved
# in lab -- use --polymorphism-prediction if you expect a heterogeneous
# population, otherwise leave empty for the default consensus mode.
BRESEQ_EXTRA_ARGS=""

# =============================================================================
# MODULE LOADING -- one function per step, to avoid loading conflicting
# modules when we do not need them. Every step calls module purge first.
# =============================================================================
# NOTE: versions below are the ones confirmed available on the cluster
# (2026-04-24). If the cluster admin changes defaults, update here.

load_modules_clean() {
    # Clean slate -- removes anything auto-loaded by the user profile.
    # Use --force in case some modules mark themselves as sticky.
    module purge 2>/dev/null || true
}

load_modules_align() {
    # bowtie2 alignment + samtools BAM manipulation
    load_modules_clean
    module load bowtie2/2.5.4 samtools/1.21
}

load_modules_qc() {
    # fastp quality / adapter trimming
    load_modules_clean
    module load fastp/1.0.1
}

load_modules_demix() {
    # Step 01 loads align + qc together (bowtie2 -> samtools -> fastp in pipe)
    load_modules_clean
    module load bowtie2/2.5.4 samtools/1.21 fastp/1.0.1
}

load_modules_assemble() {
    # SPAdes + SeqKit (for contig extraction) + Python (for selection script)
    load_modules_clean
    module load SPAdes/4.2.0 SeqKit/2.8.2 Python/3.13.2
}

load_modules_flags() {
    # Contamination flag computation: Python + SeqKit + Mash for k-mer distances.
    # Mash unversioned to match the cluster default (see load_modules_annotate).
    load_modules_clean
    module load Python/3.13.2 SeqKit/2.8.2 Mash
}

load_modules_annotate() {
    # Full pharokka stack -- order matters, dnaapler and pharokka depend on
    # everything listed before them. Module set confirmed working by Ivann
    # on Maestro 2026-04: Mash and dnaapler intentionally LEFT UNVERSIONED
    # because the cluster's defaults change occasionally and the pinned
    # versions have caused "module not found" in the past.
    load_modules_clean
    module load graalvm/ce-java11-20.0.0 infernal PHANOTATE/1.5.0 \
                MMseqs2/13-45111 tRNAscan-SE/2.0.12 minced/0.4.2 \
                aragorn/1.2.41 Mash dnaapler pharokka/1.7.5
}

load_modules_blast() {
    # BLAST+ (NOT the legacy "blast" module).
    # On Maestro, `module load blast` defaults to blast/2.2.26 (legacy 2011
    # blastall, no `blastdbcmd`, limited -outfmt). What we actually want for
    # step 03 / 05 is BLAST+, exposed under the `blast+` family.
    #
    # Resolution order (first match wins): pinned latest -> generic alias.
    # We keep a couple of fallbacks because Maestro renames defaults from
    # time to time. Versions confirmed available 2026-04-28: 2.17.0 (default),
    # 2.16.0, 2.15.0, 2.14.1, 2.13.0, 2.12.0, 2.10.x, 2.4.0, 2.2.31.
    load_modules_clean
    module load blast+/2.17.0 2>/dev/null \
        || module load blast+ 2>/dev/null \
        || module load blast+/2.16.0 2>/dev/null \
        || die "No blast+ module found on the cluster.
         Run 'module avail blast+' and update load_modules_blast in config.sh."
    module load SeqKit/2.8.2 Python/3.13.2
}

load_modules_breseq() {
    # breseq/0.39.0 declares HARD prerequisites on Maestro:
    #   - bowtie2/2.4.5  (NOT 2.5.4 -- the newer one triggers the modulefile
    #                    error "breseq requires module(s) < bowtie2/2.4.5 R >
    #                    to be loaded first")
    #   - R              (any version that the cluster ships)
    # Load those FIRST, then breseq, then the helpers we use ourselves
    # (samtools, Python). Order matters: breseq's modulefile checks the
    # currently-loaded set at the moment its own load is requested.
    load_modules_clean
    module load bowtie2/2.4.5 R
    module load breseq/0.39.0
    module load samtools/1.21 Python/3.13.2
}

# =============================================================================
# All variables below are populated by run.sh / submit.sh from CLI args
# BEFORE the step scripts are invoked. They are declared here for reference.
# =============================================================================
#   SAMPLES         -- bash array: ("OM144" "OM147")
#   PHAGE_NAMES     -- associative array: PHAGE_NAMES[OM144]="LF73_P4"
#   READS_DIR       -- folder containing OMXXX_S*_L001_R[12]_001.fastq(.gz)?
#   REF_BACTERIA    -- path to bacterial multifasta (e.g. OMM12 multifasta)
#   OUT_DIR         -- results directory (mandatory, --out-dir)
#   THREADS         -- integer
#   MEMORY_GB       -- integer
#   MODE            -- denovo | denovo-with-breseq-single | denovo-with-breseq-multi
#   BRESEQ_REF      -- path to reference phage fasta (breseq modes)
#   BRESEQ_GBK      -- path to reference phage gbk for gene annotation (optional)
#   SAMPLES_TSV     -- ${OUT_DIR}/samples.tsv (written at run start, read by array jobs)
#   RESUME          -- true|false (skip steps whose output exists)
#   DRY_RUN         -- true|false (print planned steps, do nothing)

# =============================================================================
# File-layout helpers -- any script can call these to get standard paths.
# =============================================================================

index_dir()      { echo "${OUT_DIR}/00_index"; }
index_prefix()   { echo "$(index_dir)/$(basename "${REF_BACTERIA%.*}")"; }

sample_dir()     { echo "${OUT_DIR}/${1}"; }            # ${1} = sample (OMXXX)
demix_dir()      { echo "$(sample_dir "$1")/01_demix"; }
assemble_dir()   { echo "$(sample_dir "$1")/02_assemble"; }
flags_dir()      { echo "$(sample_dir "$1")/03_flags"; }
annotate_dir()   { echo "$(sample_dir "$1")/04_annotate"; }
blast_dir()      { echo "$(sample_dir "$1")/05_blast"; }
breseq_dir()     { echo "$(sample_dir "$1")/06_breseq"; }
compare_dir()    { echo "${OUT_DIR}/07_compare"; }
