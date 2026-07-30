# Troubleshooting & lessons learned -- pipeline_phage_withAI

A running diary of every problem we hit while developing and testing this
pipeline, with the working fix and the reasoning. Skim this before opening
an issue or pinging anyone -- chances are you've already solved it once.

Entries are tagged so you can `grep` quickly:
- `[ENV]` cluster / SLURM environment
- `[INPUT]` sample / read / reference inputs
- `[MODULE]` module loading on Maestro
- `[BIO]` biological / interpretation issue
- `[CODE]` pipeline bug or design flaw

---

## [ENV] "Permission denied" when running a script via srun/sbatch

```text
srun scripts/setup_inphared_db.sh
[2026-04-27T...] error: execve(): scripts/setup_inphared_db.sh: Permission denied
srun: error: task 0: Exited with exit code 13
```

**Cause.** The repository was checked out (or copied) without preserving the
executable bit. SLURM's `srun` (and `execve` underneath it) refuses to run a
file that doesn't have `x` set.

**Fix (preferred).** Make every shell script executable once, in the repo
root on the cluster:

```bash
cd /pasteur/.../pipeline_phage_withAI
chmod +x run.sh submit.sh \
         scripts/*.sh \
         slurm/*.slurm \
         steps/*.sh
```

**Fix (workaround).** If you can't or don't want to chmod, always invoke the
script via an explicit interpreter -- the interpreter is what srun executes,
and it doesn't need `+x` on the target script:

```bash
srun bash scripts/setup_inphared_db.sh           # works without chmod
sbatch -p common --wrap="bash submit.sh ..."     # same idea
```

**Lesson.** All scripts in this repo are designed to be invoked as
`bash <script>` so the chmod is optional. The README and the launch examples
follow that convention. Only stop reading docs when you understand why.

---

## [ENV] "Required directory not found" when launching with `srun`

```text
srun submit.sh --reads-dir /pasteur/.../Claude/reads/ ...
[ERROR 09:56:30] Required directory not found:
                 /pasteur/.../Claude/reads/
```

The reads directory exists on the login node (`ls` works), but the same path
cannot be seen by the compute node srun chose.

**Cause.** On Maestro, `/pasteur/helix/projects/...` is a fuse-mounted
filesystem that is **only** auto-mounted on certain partitions / nodes. When
srun lands you on a node where the mount isn't active, every absolute path
under `/pasteur/...` looks empty -- including the project directory.

**Fix.** Don't use `srun` for `submit.sh`. submit.sh does not run any heavy
compute itself -- it just calls `sbatch` a few times to chain jobs. Run it
on the login node directly:

```bash
bash submit.sh --reads-dir /pasteur/.../reads/ ...
```

If running shell commands on login nodes is forbidden in your group, wrap
the orchestrator in a tiny sbatch instead:

```bash
sbatch -c 1 -p common -t 00:30:00 \
       --mail-user=csivelle --mail-type=fail \
       --wrap="bash submit.sh --reads-dir /pasteur/.../reads/ ..."
```

This 1-CPU 30-min job runs on a compute node that has the mount, and exits
as soon as it has submitted the chain.

**Diagnostic.** To confirm whether a partition has the mount, run:

```bash
srun -p common -t 00:01:00 ls /pasteur/helix/projects/Phage3C/
```

If that command lists the directory, the partition is fine. Otherwise pick a
different partition (ask your sysadmin which one mounts `/pasteur`).

**Lesson.** `submit.sh` is meant to be run from the login node. Never wrap
`submit.sh` itself in an sbatch unless your cluster forbids login-node
shell. The job ARRAY scripts under `slurm/` are the things that actually
need compute.

---

## [MODULE] `module: command not found` or `Lmod has detected the following error`

```text
ModuleCmd_Load.c(213):ERROR:105: Unable to locate a modulefile for 'Mash/2.3'
```

**Cause.** Pinned versions in `config.sh::load_modules_*` no longer exist on
the cluster. Maestro moves default versions every few months.

**Fix.** Two options:

1. Drop the version pin for that module (the loader will pick the cluster
   default):

   ```bash
   module load Mash dnaapler pharokka/1.7.5     # OK
   ```

2. Find a real version with `module avail Mash` and update the pin in
   `config.sh::load_modules_annotate` or `load_modules_flags`.

We deliberately kept `Mash` and `dnaapler` UNVERSIONED in
`load_modules_annotate` because their pins broke in the past. Keep them
unversioned unless you have a strong reason.

**Lesson.** `MODULES.md` lists every module the pipeline asks for and the
version we last validated. Always treat it as a *snapshot*, not a guarantee.

---

## [MODULE] breseq refuses to load: "requires module(s) < bowtie2/2.4.5 R >"

```text
error: breseq requires module(s) < bowtie2/2.4.5 R > to be loaded first
Loading breseq/0.39.0
  ERROR: Module evaluation aborted
```

**Cause.** The `breseq/0.39.0` modulefile on Maestro encodes hard
prerequisites: `bowtie2/2.4.5` (NOT a more recent bowtie2) and `R`. The
check fires at module-load time, not at runtime, and the two prerequisites
must be *already* loaded when `module load breseq/0.39.0` is requested.

**Fix shipped in `config.sh::load_modules_breseq`:**

```bash
load_modules_clean
module load bowtie2/2.4.5 R       # prerequisites first
module load breseq/0.39.0         # then breseq
module load samtools/1.21 Python/3.13.2
```

The order matters: bowtie2/2.4.5 + R BEFORE breseq.

**Why two different bowtie2 versions in the pipeline.**
Steps 00/01 use the modern `bowtie2/2.5.4` (host removal). Steps 06/07 use
`bowtie2/2.4.5` because breseq's modulefile demands it. They never coexist
in the same shell -- every step calls `module purge` first via
`load_modules_clean()`.

**Lesson.** Don't bump the bowtie2 version inside `load_modules_breseq` to
match steps 00/01. The version mismatch is intentional. If a future
breseq update relaxes the prerequisite, update both `config.sh` and
`MODULES.md` together.

---

## [MODULE] Pharokka stack: the full 10-module incantation

Pharokka does not pull its dependencies via `module load pharokka/1.7.5`.
Every dependency is a separate module that must be loaded BEFORE pharokka:

```bash
module load graalvm/ce-java11-20.0.0 infernal PHANOTATE/1.5.0 \
            MMseqs2/13-45111 tRNAscan-SE/2.0.12 minced/0.4.2 \
            aragorn/1.2.41 Mash dnaapler pharokka/1.7.5
```

This list is encoded in `config.sh::load_modules_annotate`. If pharokka
crashes with "X not found on PATH" inside step 04, the missing tool is
almost certainly here -- check that all 10 modules loaded successfully.

**Diagnostic.**

```bash
module purge
load_modules_annotate                    # source config.sh first
which pharokka.py dnaapler aragorn mmseqs trnascan-SE minced \
      cmscan phanotate.py mash java
```

All ten should resolve to a path under `/opt/gensoft/...`.

---

## [INPUT] Strict OMXXX matching catches typo / off-by-one

We deliberately match samples with the regex
`^OM[0-9]{3}_S[0-9]+_L001_R[12]_001\.fastq(\.gz)?$`.
This is strict on purpose:

- `OM144` MUST be exactly 3 digits -- it must NOT also match `OM1440`.
- The `_S<N>_L001_R[12]_001` suffix must be exactly the Illumina format.

**Symptom.** `Sample OMXXX not found` even though the file is right there.

**Fix.** Run `find_sample_reads` by hand to see what the regex thinks:

```bash
find /path/to/reads -maxdepth 1 -type f \
     -regextype posix-extended \
     -regex ".*/OM147_S[0-9]+_L001_R1_001\.fastq(\.gz)?$"
```

Common renaming bugs we've seen on Maestro:
- demultiplexer wrote `OM147_S4_L001_R1_001.fq.gz` (`.fq` vs `.fastq`) -> rename.
- BCL2FASTQ added an extra suffix `OM147_S4_L001_R1_001_trimmed.fastq.gz` -> rename.
- some users added a hyphen `OM-147` -> rename.

Don't loosen the regex; it's the only thing that prevents `OM144` from
silently swallowing `OM1440`.

---

## [INPUT] Mixed-phage cohort: multiple OMxxx samples, multiple references

Originally the pipeline assumed every sample in a run shares the same
breseq reference. That falls apart the moment the cohort contains two
different phages (e.g. `OM144 = LF73_P4`, `OM147 = LI10_P4`).

**Solution shipped in this version.** Per-sample references via:

```bash
--breseq-refs OM144:/path/to/LF73_P4.fasta,OM147:/path/to/LI10_P4.fasta
--breseq-gbks OM144:/path/to/LF73_P4.gbk,  OM147:/path/to/LI10_P4.gbk
```

These override the global `--breseq-ref` / `--breseq-gbk` for the listed
samples. Samples not listed fall back to the global value.

**Step 07 (multi-clone compare) refuses mixed cohorts.** If multiple
references are detected, step 07 prints the list and tells you to split:

```bash
bash submit.sh --samples OM144,OM145 --breseq-ref /path/LF73_P4.fasta ...
bash submit.sh --samples OM147,OM148 --breseq-ref /path/LI10_P4.fasta ...
```

This is by design: gdtools INTERSECT / SUBTRACT / COMPARE require the same
parental genome -- there is no biological meaning to comparing mutations
called against two different references.

**Auto-downgrade.** If only ONE sample is requested with
`--mode denovo-with-breseq-multi`, the pipeline auto-downgrades to
`denovo-with-breseq-single` and prints a warning. Step 07 needs >= 2 clones.

---

## [BIO] OM144's NODE_2: split assembly, not contamination

This was a real biological gotcha that drove the design of step 03.

When we first assembled OM144 we got two long contigs (NODE_1 ~85kb, NODE_2
~71kb) at very similar coverage. The naive interpretation was
"contamination". That was wrong: both contigs come from the same phage --
SPAdes simply couldn't bridge them because of low coverage in a repeat
region.

**How to tell them apart.** Step 03 computes six independent signals and
combines them into a verdict:

| Signal              | "Same phage" pattern              | "Contamination" pattern |
|---------------------|-----------------------------------|--------------------------|
| coverage similarity | within ~25% of each other         | very different |
| GC similarity       | within ~2.5 GC%                   | clearly different |
| shared GFA edges    | yes (paths share segments)        | no |
| same GFA component  | yes                               | no |
| read-pair bridging  | many pairs span both contigs      | zero pairs |
| terminal overlap    | contig ends BLAST onto each other | no overlap |

Verdict logic in `scripts/flag_contigs.py::decide_verdict`:

- `clean` -- only one contig above thresholds.
- `split_assembly` -- 2+ signals fire (the OM144 case).
- `contamination` -- 0 signals fire and contigs are large.
- `mixed` / `ambiguous` -- partial agreement; needs eyes.

If the verdict isn't `clean`, the per-sample HTML report (and a BLAST of
the top-2 contigs against INPHARED if available) is generated automatically.
That's the file you open to decide what to do next.

**Rescue when verdict is `split_assembly`.** The HTML embeds copy-pasteable
commands to:

1. Re-run SPAdes with different parameters (`--isolate` mode).
2. Subsample reads with `seqtk` to reduce coverage variability.
3. Optionally inspect the GFA in Bandage manually.

We deliberately do NOT auto-merge contigs -- that's a manual call.

---

## [ENV] Maestro BLAST setup -- system DB at /local/databases, blast+/2.17.0

The Pasteur Maestro cluster ships:

- A system BLAST DB directory at `/local/databases/index/blast2/` exposed
  via `$BLASTDB` when the BLAST module is loaded. Notably available:
    - `refseqn.*`           NCBI RefSeq nucleotide (multi-volume, has `refseqn.nal`)
    - `bacteria.*`          full bacterial genomes (host removal already
                            done in step 00, but useful for one-offs)
    - `embl_release_*`      EMBL nucleotide releases
    - `imgtrefseq.*`        IMGT
  **NO `inphared.*` and NO `nt.*`** -- those have to be installed
  separately if you need the broader phage / nucleotide collections.
- Two BLAST families:
    - `blast/2.2.26`  -- legacy 2011 "blastall". `module load blast` defaults
      to this one. It does NOT have `blastdbcmd`, has limited `-outfmt`,
      and is **not** what the pipeline wants.
    - `blast+/X.Y.Z`  -- modern BLAST+ with `blastn`, `makeblastdb`,
      `blastdbcmd`. Latest available 2026-04: `blast+/2.17.0` (default).
      `module load blast+` resolves to that.

**Pipeline configuration (already applied as of 2026-04-28):**

- `config.sh::load_modules_blast` loads `blast+/2.17.0` (with fallbacks),
  NOT the legacy `blast`. Don't switch back -- `blastdbcmd` is required
  by `step 03` / `step 05`.
- `config.sh::BLAST_SYSTEM_DB_PREFIX` defaults to
  `/local/databases/index/blast2/refseqn`. The pipeline picks it up via
  `resolve_blast_db()` when no `--blast-db` is passed and no INPHARED
  install exists. Step 05 detects that this is a *prebuilt* prefix
  (looks for `refseqn.nal` / `refseqn.00.nhr`) and skips `makeblastdb`.

**Why RefSeq nucleotide instead of INPHARED?** RefSeq is curated, multi-
volume, includes representative phage genomes (incl. the LF73_P4 / LI10_P4
host range). For known/published phages it is more than enough. For novel
or highly divergent phages, INPHARED is preferable -- install it via
`scripts/setup_inphared_db.sh` (after fixing the URL, see next entry).

**Diagnostic** if BLAST seems to use the wrong DB:

```bash
module purge && module load blast+/2.17.0
echo "BLASTDB=$BLASTDB"
ls /local/databases/index/blast2/*.nal | head        # multi-volume DBs
blastdbcmd -list "$BLASTDB" | head                   # alphabetical list
blastdbcmd -db refseqn -info | head                  # confirm DB readable
```

**To override on a different cluster**: set `BLAST_SYSTEM_DB_PREFIX=""`
in `config.sh` (or export it empty before running) and either pass
`--blast-db <fasta-or-prefix>` or install INPHARED locally.

---

## [INPUT] setup_inphared_db.sh: "latest" alias URL is fictional

```text
Downloading INPHARED from: https://millardlab.org/phage_genomes/latest_genomes_excluding_refseq.fa.gz
[ERROR ...] Download failed.
         Check that ... is reachable, or set INPHARED_URL ...
```

**Cause.** The default URL hardcoded in `scripts/setup_inphared_db.sh`
(`millardlab.org/phage_genomes/latest_*`) does not exist. INPHARED ships
**dated** release files only, hosted on the maintainers' S3:

```
https://millardlab-inphared.s3.climb.ac.uk/<DATE>_genomes_excluding_refseq.fa.gz
```

with `<DATE>` like `14Apr2025`, `5Sep2025`, etc. There is no symbolic
"latest" alias -- you must look at the GitHub README to find the most
recent dated release.

**Fix.** Override at runtime with the date of your choice:

```bash
INPHARED_URL=https://millardlab-inphared.s3.climb.ac.uk/14Apr2025_genomes_excluding_refseq.fa.gz \
    bash scripts/setup_inphared_db.sh
```

If you frequently need INPHARED, edit `DEFAULT_URL` at the top of
`scripts/setup_inphared_db.sh` to point at a known-good dated release;
just remember to bump it every few months as new releases come out.

**Lesson.** INPHARED's "latest" page on the millardlab website is a list
of links to dated files, not a redirect to a stable filename. Don't
hardcode "latest" -- always pin a date and document the bump in the
release notes.

---

## [BIO] BLAST is optional, not a blocker

Step 03 (top-2 BLAST) and step 05 (final BLAST) both look for a phage DB via
`common.sh::resolve_blast_db()`. Resolution order:

1. `--blast-db /path/to/inphared.fa`
2. `BLAST_DB_FASTA` in `config.sh`
3. `${INPHARED_DEFAULT_DIR}/inphared.fa`

If none of the three exist, the pipeline does NOT crash:
- Step 03 logs that it skipped the BLAST and continues.
- Step 05 produces a self-contained HTML page explaining how to install
  the DB and how to BLAST manually via NCBI / Galaxy in the meantime.

**To install once on a login node** (it needs internet, compute nodes
don't have it on Maestro):

```bash
bash scripts/setup_inphared_db.sh                 # ~/databases/inphared
# or pin the location:
bash scripts/setup_inphared_db.sh /scratch/$USER/inphared
```

If the upstream URL changes, override:

```bash
INPHARED_URL=https://...new_mirror... bash scripts/setup_inphared_db.sh
```

---

## [INPUT] breseq: "Duplicate information for sequence" when -r fasta + -r gbk

```text
+++   NOW PROCESSING Read and reference sequence file input
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!> FATAL ERROR <!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
Duplicate information for sequence found in file '/.../LI10_P4.genbank'!
DNA sequence for sequence 'LI10-P4' was already loaded from file '/.../LI10-P4.fasta'.
Check that you do not have duplicate sequence names/IDs in your reference files.
FILE: libbreseq/reference_sequence.h   LINE: 672
```

**Cause.** breseq accepts `-r` multiple times and merges sources, BUT it
refuses to load the same sequence ID twice. The `.gbk` file in this case
(LI10_P4.genbank) is a "full" GenBank: it has both the annotations AND the
DNA sequence in its `ORIGIN` block, and its LOCUS / sequence ID is
`LI10-P4` -- the same ID present in the companion `.fasta`. So passing
`-r LI10-P4.fasta -r LI10_P4.genbank` makes breseq see `LI10-P4` defined
twice, with different sources, and abort.

The filename underscore vs hyphen (`LI10_P4` vs `LI10-P4`) is irrelevant --
breseq deduplicates on the LOCUS line inside the file, not the filename.

**Fix shipped in `steps/06_breseq_single.sh` and
`scripts/bowtie2_breseq_wrapper.sh`.** Step 06 now inspects the .gbk and
chooses ONE source per case:

| .gbk provided?       | embeds DNA sequence? | breseq invocation               |
|----------------------|----------------------|---------------------------------|
| no                   | n/a                  | `-r fasta` (mutations have no gene context) |
| yes, ORIGIN present  | yes                  | `-r gbk`  (sequence + annotations from one file) |
| yes, no ORIGIN       | no                   | `-r fasta -r gbk` (annotations only on top of fasta) |

Detection lives in `common.sh::gbk_has_sequence`: an `ORIGIN` line followed
by at least one base-line (`        1 atcg...`). A "stub" GenBank with an
empty ORIGIN passes through as annotation-only.

**Workaround if you can't update the pipeline.** Either:

- Drop `--breseq-gbk` and run with the fasta only (you lose gene context).
- Strip the ORIGIN block from the gbk so it becomes annotation-only:

  ```bash
  awk 'BEGIN{keep=1} /^ORIGIN/{keep=0} keep; /^\/\//{keep=1}' \
      LI10_P4.genbank > LI10_P4.annot_only.gbk
  ```

  Then pass `--breseq-gbk LI10_P4.annot_only.gbk` together with the fasta.

**Lesson.** When a reference is provided as both a fasta and a "full" gbk,
they are interchangeable as far as the sequence is concerned -- pick the
gbk because it carries gene annotations on top. Only combine the two when
the gbk is annotation-only (no ORIGIN block).

---

## [CODE] breseq refuses to write into a non-empty directory

```text
breseq: ERROR: target directory exists and is not empty: ...
```

**Cause.** breseq is conservative; it won't risk overwriting prior output.

**Fix already in step 06.** Before launching, step 06 runs:

```bash
rm -rf "${WORK}"
mkdir -p "${WORK}"
```

If you're using the manual wrapper `scripts/bowtie2_breseq_wrapper.sh`,
the same wipe-and-recreate is built in.

**Symptom that this fix isn't enough.** Old breseq output left around AT THE
SAME LEVEL but under a different name (e.g. `breseq_output_old/`). Clean by
hand if you suspect lockfiles.

---

## [CODE] gdtools COMPARE needs the same gbk OR same fasta as every input

In step 07, COMPARE is given the same reference that breseq used to produce
the per-sample `.gd`. If you swap references mid-run (rebuild the .gbk after
re-annotating), gdtools will silently mis-locate mutations on the genome.

**Mitigation.** Step 07 reads the references that were stored in
`samples.tsv` at run start, not whatever happens to be on disk now. Don't
edit `samples.tsv` between step 06 and step 07.

If you NEED to swap references, delete the per-sample `.gd` files and
re-run step 06 first.

---

## [CODE] Idempotence: `--resume` vs deleting marker files

Every step has a small marker file (the main artefact it produces) and
checks it at start:

```bash
if [[ "${RESUME:-false}" == "true" && -s "${HTML}" && -s "${JSON}" ]]; then
    log "Already done -- skipping."
    exit 0
fi
```

**To redo one step**: delete its marker (or the entire output folder) and
re-run with `--resume`. Don't pass `--force` unless you want to nuke
everything; `--force` is global.

**Markers per step:**
- 00: `OUT_DIR/00_index/<basename>.1.bt2`
- 01: `OUT_DIR/<S>/01_demix/phage_R1.fastq.gz` + R2
- 02: `OUT_DIR/<S>/02_assemble/best_contig.fasta`
- 03: `OUT_DIR/<S>/03_flags/flags_report.html` + `flag_metrics.json`
- 04: `OUT_DIR/<S>/04_annotate/pharokka/<S>.gbk`
- 05: `OUT_DIR/<S>/05_blast/blast_report.html` + `blast_full.tsv`
- 06: `OUT_DIR/<S>/06_breseq/<S>.gd` + inner `output.gd`
- 07: `OUT_DIR/07_compare/compare.html` + `intersect.gd`

---

## [ENV] sbatch defaults you actually use on Maestro

The pattern Ivann uses for arbitrary commands:

```bash
sbatch -c 12 \
       --partition=common \
       --mail-user=csivelle \
       --mail-type=begin,end,fail \
       --wrap="<your command>"
```

`submit.sh` already injects all of these (read from `config.sh::SLURM_*` and
overridable via `--partition`, `--account`, `--email`, `--mail-type`). You
don't need to wrap submit.sh in another sbatch unless your cluster forbids
login-node shell (see "Required directory not found" above).

If wrapping is required, the outer wrap should be cheap (1 CPU, short walltime):

```bash
sbatch -c 1 -t 00:30:00 -p common --mail-user=csivelle --mail-type=fail \
       --wrap="bash submit.sh --samples OM147 ..."
```

The chain of step jobs gets its own --cpus-per-task / --mem from `config.sh`.

---

## How to add a new troubleshooting entry

When you hit something new and burn an hour solving it:

1. Capture the exact error text (not paraphrased).
2. Add a section at the bottom under one of the tags above.
3. Document the *cause* and the *fix*, not just the fix. Future-you needs to
   know why, to recognise variants of the same problem.
4. If the fix changed the codebase, link to the file/function.

This file is read-only at runtime. It's a sibling of the README and
`PROJECT_OVERVIEW.md` -- the three together should be enough for someone new
to pick up the project cold.
