# pipeline_phage_withAI

End-to-end SLURM-ready pipeline for **bacteriophage isolate sequencing**: from
raw paired-end Illumina reads to an annotated, BLAST-validated phage genome,
optionally with `breseq` variant calling and multi-clone comparison.

Designed for the Institut Pasteur cluster (modules listed in `MODULES.md`),
but the only cluster-specific bits are the module names; the logic is plain
bash + Python and runs on any Linux machine that has the underlying tools on
`$PATH`.

> **New here?** Read `PROJECT_OVERVIEW.md` first -- it explains the science
> and the architecture in plain language. Then come back to this README for
> the operational reference. If something blows up, `TROUBLESHOOTING.md` has
> the answer for every issue we've hit so far.

---

## Pipeline at a glance

```
00 build bacterial index            (bowtie2-build)            global
01 demix + QC                       (bowtie2 + samtools + fastp) per sample
02 SPAdes assembly + best contig    (SPAdes + SeqKit)          per sample
03 contamination / split flags      (Python + Mash + GFA parse) per sample
04 dnaapler + pharokka annotation   (dnaapler + pharokka)      per sample
05 BLAST vs phage DB (e.g. INPHARED)(blastn)                   per sample
06 breseq variant calling           (breseq)                   per sample (optional)
07 multi-clone comparison           (gdtools INTERSECT/COMPARE) global    (optional)
```

Three predefined modes:

- `denovo` -- runs steps 0..5. Output: annotated phage genome + BLAST report.
- `denovo-with-breseq-single` -- adds step 06 (each clone vs. a chosen reference).
- `denovo-with-breseq-multi` -- adds step 07 (INTERSECT / SUBTRACT / COMPARE
  across all clones to separate parental mutations from clone-specific ones).

Every step is **idempotent**: re-running with `--resume` skips anything whose
output already exists. To re-run a single step, delete its output folder or
pass `--steps N` / `--from N`.

---

## Repository layout

```
pipeline_phage_withAI/
|-- run.sh                       <- run interactively, sequential per sample
|-- submit.sh                    <- submit as a SLURM dependency chain
|-- config.sh                    <- defaults (modules, thresholds, walltimes)
|-- common.sh                    <- shared bash helpers (logging, lookups)
|-- README.md                    <- this file
|-- MODULES.md                   <- cluster modules memo
|
|-- steps/                       <- one script per pipeline step
|   |-- 00_build_index.sh
|   |-- 01_demix_and_qc.sh
|   |-- 02_assemble.sh
|   |-- 03_flags_contamination.sh
|   |-- 04_reorient_annotate.sh
|   |-- 05_blast.sh
|   |-- 06_breseq_single.sh
|   `-- 07_breseq_multi.sh
|
|-- slurm/                       <- thin SLURM wrappers around steps/
|   |-- 00_index.slurm
|   |-- 01_demix.slurm
|   |-- 02_assemble.slurm
|   |-- 03_flags.slurm
|   |-- 04_annotate.slurm
|   |-- 05_blast.slurm
|   |-- 06_breseq.slurm
|   `-- 07_compare.slurm
|
`-- scripts/                     <- helper Python + bash tools
    |-- select_best_contig.py
    |-- flag_contigs.py
    |-- render_flags_html.py
    |-- build_flags_index.py
    |-- setup_inphared_db.sh     <- one-shot installer for INPHARED BLAST DB
    `-- bowtie2_breseq_wrapper.sh<- standalone manual breseq run
```

---

## Inputs you must provide

| What | Where | Note |
|------|-------|------|
| Reads | `--reads-dir DIR` | Files must match `OMXXX_S<N>_L001_R[12]_001.fastq(.gz)?` exactly. The `OMXXX` prefix has 3 digits (strict). |
| Bacterial multifasta | `--ref FILE` | Used by step 00/01 to align-and-discard host reads. Should contain every contaminant you want to remove (e.g. all OMM12 strains). |
| Phage names map | `--phage-names "OM144:LF73_P4,..."` | Optional. Falls back to the OMXXX ID if missing. Used for output prefixes. |
| Output directory | `--out-dir DIR` | Required. No default by design -- prevents accidental clobber. |
| Phage reference (breseq modes only) | `--breseq-ref FILE.fasta` | Single global ref for all samples. Required in breseq modes UNLESS `--breseq-refs` is given. |
| Per-sample phage references | `--breseq-refs OM144:/path/A.fa,OM147:/path/B.fa` | Use this when the cohort contains different phages. Overrides `--breseq-ref` for the listed samples. |
| Phage GenBank (optional) | `--breseq-gbk FILE.gbk` | If provided, breseq reports gene-level mutation context. |
| Per-sample GenBanks | `--breseq-gbks OM144:/path/A.gbk,OM147:/path/B.gbk` | Same idea as `--breseq-refs`, for annotated references. |
| BLAST DB (optional) | `--blast-db FILE.fa` | If absent, the pipeline auto-detects via `resolve_blast_db()`. See "BLAST database" below. |

---

## How to launch

### Sequentially (login node / interactive)

```bash
bash run.sh \
    --samples OM144,OM147 \
    --reads-dir /pasteur/zeus/.../B5034 \
    --ref       /pasteur/zeus/.../OMM12_multifasta.fasta \
    --out-dir   /pasteur/zeus/.../results_run1 \
    --phage-names OM144:LF73_P4,OM147:LI10_P4 \
    --mode      denovo
```

### As a SLURM dependency chain (recommended)

`submit.sh` is meant to be run **directly on the login node** -- it does
not do heavy compute, it just submits jobs and exits.

```bash
bash submit.sh \
    --samples OM144,OM147 \
    --reads-dir /pasteur/.../reads/ \
    --ref       /pasteur/.../OMM12_multifasta.fasta \
    --out-dir   /pasteur/.../results_run1 \
    --phage-names OM144:LF73_P4,OM147:LI10_P4 \
    --mode      denovo-with-breseq-multi \
    --breseq-refs OM144:/pasteur/.../LF73_P4.fasta,OM147:/pasteur/.../LI10_P4.fasta \
    --breseq-gbks OM144:/pasteur/.../LF73_P4.gbk,OM147:/pasteur/.../LI10_P4.gbk \
    --partition common \
    --threads 12 --memory-gb 60
```

`submit.sh` prints the chain of job IDs. Watch progress with
`squeue -u $USER` and the logs in `OUT_DIR/slurm_logs/`.

> **NEVER run `submit.sh` itself with `srun` or `sbatch --wrap=...`** unless
> your cluster forbids login-node shell. On Maestro, srun lands on a
> compute node where `/pasteur/...` may not be mounted, and the very first
> `--reads-dir` check will fail with "Required directory not found"
> (see `TROUBLESHOOTING.md` -> [ENV] section).
>
> If you absolutely must wrap submit.sh:
> ```bash
> sbatch -c 1 -t 00:30:00 -p common --mail-user=csivelle --mail-type=fail \
>        --wrap="bash submit.sh --samples ..."
> ```

> **About per-sample references.** When the cohort contains different
> phages (e.g. OM144 = LF73_P4, OM147 = LI10_P4), use `--breseq-refs` /
> `--breseq-gbks`. In that case the multi-clone step (07) refuses to run
> because INTERSECT/COMPARE only make sense within a single phage. The
> pipeline auto-downgrades the mode if you started with `-multi` but only
> one phage is in scope. To do a real multi-clone comparison, run one
> cohort per phage separately.

### First-launch gotchas (Maestro)

If something fails immediately, check these in order before opening
`TROUBLESHOOTING.md`:

1. **chmod the scripts once.**
   ```bash
   chmod +x run.sh submit.sh scripts/*.sh slurm/*.slurm steps/*.sh
   ```
   Or always invoke with an explicit interpreter: `bash submit.sh ...`.

2. **`srun submit.sh` -> "Required directory not found"** -- the compute
   node srun chose doesn't have `/pasteur/...` mounted. Run on the login
   node with `bash submit.sh ...` instead.

3. **`module: command not found Mash/2.3`** -- the cluster default version
   moved. We already left `Mash` and `dnaapler` unversioned in
   `config.sh::load_modules_annotate`. If it happens for another module,
   drop the version pin or update it.

4. **No INPHARED database** -- not a bug. Step 05 will produce a "BLAST
   skipped, here is how to install" HTML and the pipeline continues. To
   install: `bash scripts/setup_inphared_db.sh` on the login node (one-shot).

### Re-running

| You want to... | Command |
|----------------|---------|
| ...re-run only step 3 for one sample | `bash run.sh --steps 3 --samples OM144 --resume ...` |
| ...resume after a crash | add `--resume` |
| ...start from step 4 | `--from 4` |
| ...preview without launching | `--dry-run` |

---

## Outputs

```
OUT_DIR/
|-- samples.tsv                       authoritative sample/r1/r2/phage_name list
|-- pipeline.log                      everything run.sh has printed (or slurm_logs/)
|-- flags_index.html                  one-click overview of all flag verdicts
|-- 00_index/                         bowtie2 index (built once)
|-- 07_compare/                       gdtools COMPARE (only in -multi mode)
|   |-- compare.html
|   |-- intersect.gd
|   |-- unique/<sample>.gd
|   `-- compare_summary.tsv
|
`-- <sample>/                         per-sample tree
    |-- 01_demix/                     phage_R[12].fastq.gz, fastp reports
    |-- 02_assemble/                  spades/, best_contig.fasta, selection_summary.tsv
    |-- 03_flags/                     flag_metrics.json, flags_report.html, blast_top2.tsv
    |-- 04_annotate/                  dnaapler/, pharokka/<sample>.gbk
    |-- 05_blast/                     blast_full.tsv, blast_top10.tsv, blast_report.html
    `-- 06_breseq/                    breseq_output/, <sample>.gd
```

The two HTML files you'll want to open after every run are:

1. `OUT_DIR/flags_index.html`           -- which samples are clean / split / contaminated.
2. `OUT_DIR/<sample>/03_flags/flags_report.html`  -- per-sample SVG diagram of the assembly graph + BLAST of top-2 contigs (always when a DB is available; toggle via `BLAST_TOP2_IN_STEP03`).
3. `OUT_DIR/<sample>/05_blast/blast_report.html`  -- "this phage is XYZ".
4. `OUT_DIR/<sample>/06_breseq/breseq_output/output/index.html` -- if you ran breseq.
5. `OUT_DIR/07_compare/compare.html`    -- if you ran the multi-clone mode.

---

## Step 03 -- "Is this phage clean?"

Step 03 is the part you (the user) interact with manually. It computes six
signals to decide whether the SPAdes output is:

- **clean** -- a single dominant contig, nothing else above thresholds.
- **split_assembly** -- two large contigs that are clearly the same genome
  but couldn't be merged (low coverage or repeat). Rescue commands are
  printed in the HTML.
- **contamination** -- two contigs that look like different organisms (no
  shared GFA edges, very different GC, etc.).
- **mixed** -- multiple suspicious contigs mixing both signatures.
- **ambiguous** -- some signals fire, some don't; needs eyes.

Signals (see `scripts/flag_contigs.py`):

1. coverage similarity
2. GC similarity
3. shared edges in the assembly graph (`scaffolds.paths`)
4. same connected component in the GFA (`assembly_graph_with_scaffolds.gfa`)
5. read pairs with mates on different contigs (`bowtie2`)
6. terminal overlap between contig ends (`blastn`)

When a BLAST DB is available, the top-2 contigs by length are blasted
regardless of the verdict, and hits are embedded in `flags_report.html`
(single-file, no JS) alongside the verdict and signals. To skip BLAST
inside step 03 (and BLAST only at step 05), set `BLAST_TOP2_IN_STEP03="false"`
in `config.sh`.

---

## BLAST database (step 03 + step 05)

`resolve_blast_db()` accepts EITHER a fasta file (the pipeline indexes it
once) OR an already-built BLAST nucleotide DB *prefix* (a path with
`.nhr`/`.nin`/`.nsq` siblings, or `.nal` for multi-volume DBs like NCBI nt
or RefSeq nucleotide). Resolution order:

1. `--blast-db /path/to/fasta_or_prefix`         (CLI)
2. `BLAST_DB_FASTA` set in `config.sh`           (fasta to be indexed)
3. `BLAST_SYSTEM_DB_PREFIX` set in `config.sh`   (prebuilt cluster DB)
4. `${INPHARED_DEFAULT_DIR}/inphared.fa`         (user-local INPHARED install)

**On Pasteur Maestro (default)**, `BLAST_SYSTEM_DB_PREFIX` is preset to
`/local/databases/index/blast2/refseqn` -- the NCBI RefSeq nucleotide DB
that the cluster pre-installs. This is enough for known/published phages
(LF73_P4, LI10_P4, etc.) and means **step 05 works out of the box on
Maestro with zero downloads**. Override (or set to `""`) on a different
cluster.

**If none of the four resolve**, the pipeline does not crash. Step 05
produces an HTML page explaining the available options, and step 03
simply skips the BLAST and moves on.

To install INPHARED locally (for novel/divergent phages where RefSeq is
not enough), on a login node with internet:

```bash
# The default URL in the installer is pinned to a dated release. Override
# to grab a newer one (find the date on https://github.com/RyanCook94/inphared):
INPHARED_URL=https://millardlab-inphared.s3.climb.ac.uk/14Apr2025_genomes_excluding_refseq.fa.gz \
    bash scripts/setup_inphared_db.sh                 # -> ~/databases/inphared
# or pin the location:
INPHARED_URL=...  bash scripts/setup_inphared_db.sh /scratch/$USER/inphared
```

Future runs pick it up automatically. To prefer INPHARED over the system
RefSeq, either set `BLAST_SYSTEM_DB_PREFIX=""` in `config.sh` or pass
`--blast-db ~/databases/inphared/inphared.fa` explicitly.

---

## Manual breseq re-run

If you want to re-run breseq on a chosen reference (e.g. the reoriented contig
from step 04), without going through the rest of the pipeline:

```bash
bash scripts/bowtie2_breseq_wrapper.sh \
    --sample OM144 \
    --reads-r1 /path/to/results/OM144/01_demix/phage_R1.fastq.gz \
    --reads-r2 /path/to/results/OM144/01_demix/phage_R2.fastq.gz \
    --reference /path/to/results/OM144/04_annotate/dnaapler/OM144_reoriented.fasta \
    --gbk       /path/to/results/OM144/04_annotate/pharokka/OM144.gbk \
    --out-dir   /path/to/results \
    [--polymorphism]
```

It writes everything under `OUT_DIR/manual_breseq/<sample>/` (separate from
the pipeline output), including a sorted BAM ready for IGV.

---

## Configuration knobs

Everything is in `config.sh`. The most useful ones:

| Variable | What it controls |
|----------|------------------|
| `DEFAULT_THREADS`, `DEFAULT_MEMORY_GB` | per-step CPU / RAM defaults |
| `MIN_CONTIG_SIZE` | smallest contig length step 02 keeps in the candidate list |
| `FLAG_TOP_N` | how many top-by-length contigs step 03 inspects |
| `FLAG_COV_SIMILARITY`, `FLAG_GC_SIMILARITY` | thresholds to call two contigs "same population" / "same genome" |
| `BLAST_TOP2_IN_STEP03` | when `true` (default), step 03 BLASTs the top-2 contigs against the resolved DB regardless of the flag verdict, so the report always shows hits. Set to `false` to BLAST only in step 05. |
| `PHAROKKA_DB_DIR`, `PHAROKKA_GENE_PREDICTOR` | pharokka annotation settings |
| `BRESEQ_EXTRA_ARGS` | e.g. `"--polymorphism-prediction"` for evolved populations |
| `TIME_*`, `MEM_*` | walltimes and memory per SLURM step |

---

## Troubleshooting

- **"Sample OMXXX not found"** -- the read filename must match
  `OMXXX_S<digits>_L001_R[12]_001.fastq(.gz)?` exactly. The pattern is strict
  on purpose: it stops `OM144` from also matching `OM1440`.
- **dnaapler "no marker gene found"** -- step 04 falls back to the
  un-reoriented contig and continues. The pharokka GenBank still gets
  produced; only the start-position-at-terL guarantee is lost.
- **breseq complains about non-empty output dir** -- step 06 wipes
  `breseq_output/` before launching. If you've moved files in there manually,
  delete and rerun.
- **gdtools COMPARE missing for a sample** -- step 07 dies with a
  "missing per-sample .gd files for: ..." message and tells you exactly
  which step 06 invocation to run.
- **No BLAST hits at all** -- check the BLAST DB date; INPHARED is updated
  weekly, your phage may not be in older releases.
- **Module load fails** -- check `MODULES.md`; the cluster may have updated
  versions. Edit `load_modules_*` in `config.sh`.

---

## License / contact

Internal tool, Pasteur. Maintainer: Ivann Gutierrez
(`gutierrezivann.92@gmail.com`).
