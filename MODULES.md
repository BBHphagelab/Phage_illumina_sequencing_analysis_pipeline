# Cluster modules used by pipeline_phage_withAI

Confirmed available on the Institut Pasteur cluster (Maestro / similar) on
2026-04-24. If a default version changes, update `load_modules_*` in
`config.sh` -- nothing else in the pipeline depends on these names.

| Step | Module | Version pinned |
|------|--------|----------------|
| 00, 01     | `bowtie2`        | 2.5.4   |
| 06, 07     | `bowtie2`        | 2.4.5   *(breseq prerequisite -- DO NOT CHANGE)* |
| 06, 07     | `R`              | (cluster default; breseq prerequisite) |
| 00, 01, 06 | `samtools`       | 1.21    |
| 01         | `fastp`          | 1.0.1   |
| 02         | `SPAdes`         | 4.2.0   |
| 02, 03, 05 | `SeqKit`         | 2.8.2   |
| 03, 04     | `Mash`           | (cluster default) |
| all py     | `Python`         | 3.13.2  |
| 04         | `graalvm`        | ce-java11-20.0.0 |
| 04         | `infernal`       | (default) |
| 04         | `PHANOTATE`      | 1.5.0   |
| 04         | `MMseqs2`        | 13-45111 |
| 04         | `tRNAscan-SE`    | 2.0.12  |
| 04         | `minced`         | 0.4.2   |
| 04         | `aragorn`        | 1.2.41  |
| 04         | `dnaapler`       | (cluster default) |
| 04         | `pharokka`       | 1.7.5   |
| 05         | `blast` / `BLAST`| cluster default (BLAST+) |
| 06, 07     | `breseq`         | 0.39.0  |

> **Note on bowtie2 versions.** Two different bowtie2 are intentionally
> declared: steps 00/01 use the modern `2.5.4`, but breseq/0.39.0's
> modulefile *requires* `2.4.5` (and `R`) to be loaded first, otherwise
> it aborts with `error: breseq requires module(s) < bowtie2/2.4.5 R > to
> be loaded first`. The two never live in the same shell -- each step
> calls `module purge` first via `load_modules_clean()`.

The `load_modules_*` helpers in `config.sh` group these: every step calls
`module purge` first, then loads only what it needs, so stale modules from
a previous step never leak in.

## How to verify after a cluster update

```bash
module avail bowtie2     samtools  fastp     SPAdes     SeqKit
module avail Mash        Python
module avail graalvm     infernal  PHANOTATE MMseqs2    tRNAscan-SE
module avail minced      aragorn   dnaapler  pharokka
module avail blast BLAST
module avail breseq
```

Update the versions in `config.sh::load_modules_*` to match.

## External databases (NOT modules)

These are NOT modules; they are user-installed data files:

| Name | Used by | Install path | Size |
|------|---------|--------------|------|
| pharokka_db | step 04 | `${PHAROKKA_DB_DIR}` (config.sh) or `${HOME}/pharokka_db` | ~1.5 GB |
| INPHARED nucleotide multifasta + BLAST DB | steps 03, 05 | `${INPHARED_DEFAULT_DIR}` (default `${HOME}/databases/inphared`) | ~5 GB on disk after BLAST DB build |

Build them once on a login node:

```bash
# pharokka DB (one-shot, ~10 min on a fast link)
install_databases.py -o ${HOME}/pharokka_db

# INPHARED (one-shot, ~5 min on a fast link)
bash scripts/setup_inphared_db.sh
```

Both are picked up automatically by the pipeline next time you launch.
