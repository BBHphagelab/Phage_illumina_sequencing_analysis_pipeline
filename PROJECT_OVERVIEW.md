# pipeline_phage_withAI -- project overview

This document is for someone who has never touched the project and wants
to understand, in plain terms, **what it is, why it exists, and how it
works**. After reading it you should know enough to navigate the rest of
the documentation (`README.md`, `MODULES.md`, `TROUBLESHOOTING.md`) and
either run the pipeline or hand it off.

---

## 1. The biological context

We isolate **bacteriophages** (phages -- viruses that infect bacteria) from
the gut microbiota of mice colonised with the OMM12 synthetic community,
sequence them on Illumina, and need to:

1. Recover the phage genome from a messy mix of reads (host bacteria + phage
   + sequencing noise).
2. Confirm what phage it is (BLAST against a reference database).
3. Compare different isolates of the same phage to identify clone-specific
   mutations -- typically because the phage was passaged in lab and we want
   to know how it evolved.

A typical sample is named `OMxxx` (e.g. `OM144`) where the three digits are
an internal isolate ID. Each isolate corresponds to a known phage by name
(e.g. `LF73_P4`, `LI10_P4`).

Different OMxxx samples can be **the same phage** (replicates / passaged
clones) or **different phages**. The pipeline handles both cases but
treats them differently in the comparison step.

---

## 2. What the pipeline does, end to end

Input: paired-end Illumina FASTQ files (`OMxxx_S<N>_L001_R[12]_001.fastq.gz`)
plus a multifasta of the host bacteria.

Output: an annotated, BLAST-validated, optionally variant-called phage
genome, with HTML reports the user opens directly in a browser.

```
Reads
  |
  v
[00] Build bowtie2 index of the host bacteria (once for the whole run)
  |
  v
[01] Align reads to bacteria, KEEP the unmapped pairs (= phage),
     run fastp to QC + trim adapters.
  |
  v
[02] Assemble the phage reads with SPAdes. Pick the "best contig"
     (largest above the size threshold, with sane coverage).
  |
  v
[03] Decide whether the assembly is clean.
     Six independent signals look for split assemblies vs contamination
     (see PROJECT section 4 below). Self-contained HTML report per sample.
  |
  v
[04] Reorient the contig with dnaapler (so terL is at position 1) and
     annotate it with pharokka (CDSs, tRNAs, CRISPR arrays, ...).
  |
  v
[05] BLAST the annotated phage against a phage DB (INPHARED) to confirm
     identity. HTML report with the top 10 hits.
  |
  v
[06] (Optional) breseq variant calling: align the QC'd reads back to a
     CHOSEN reference phage genome and report SNPs / indels per clone.
  |
  v
[07] (Optional) gdtools INTERSECT / SUBTRACT / COMPARE across all clones
     of the same phage -- separate "parental" mutations from clone-specific.
```

Modes selectable via `--mode`:

- **`denovo`** -- steps 0..5. "Identify this phage genome."
- **`denovo-with-breseq-single`** -- + step 06. "Per-clone variant calling."
- **`denovo-with-breseq-multi`** -- + step 06 + step 07. "Compare clones."

---

## 3. The core scientific decisions baked into the pipeline

These are the choices that aren't obvious from looking at the code, but
matter scientifically. Anyone modifying the pipeline should understand them.

**3.1 Host removal before assembly, not after.**
We map to the bacterial reference *first* and assemble only the unmapped
reads. This is faster than assembling everything and discarding host contigs
post-hoc, and it avoids host-derived mis-assemblies eating into phage
contigs.

**3.2 SPAdes default, not metaSPAdes.**
Each isolate is meant to be a clonal phage population, so default SPAdes
is the right tool. metaSPAdes would over-fragment for low-complexity input.
If you suspect a heterogeneous phage population, switch in the script and
add `--isolate` for a tighter assembly graph.

**3.3 dnaapler before pharokka, not pharokka --dnaapler.**
pharokka can call dnaapler internally, but two-stage (dnaapler standalone,
then pharokka without `--dnaapler`) gives a cleaner output tree -- the
reoriented FASTA is its own artefact you can inspect.

**3.4 Six independent signals, ANDed for verdicts.**
Step 03 doesn't trust any single signal (coverage / GC / GFA / read
bridging / terminal overlap). Two large contigs at similar coverage can be
split assembly OR contamination depending on the *other* signals -- the
combination is what makes it robust. We learned this the hard way on
OM144, see `TROUBLESHOOTING.md` -> "OM144's NODE_2".

**3.5 BLAST is optional.**
Network access to download INPHARED is not always available on compute
nodes. Step 05 produces a "BLAST not run, here's how to install or do it
manually" HTML if no DB is found. The pipeline does not crash.

**3.6 Multi-clone comparison only across the SAME phage.**
gdtools INTERSECT / SUBTRACT / COMPARE only make sense when every clone is
called against the same parental genome. Step 07 explicitly refuses
mixed-reference cohorts and tells you to split the run by phage.

---

## 4. Step 03 -- the part the user interacts with

Step 03 is the gatekeeper between "the pipeline thinks it's done" and
"a human should take a look". It produces, per sample:

- A self-contained HTML report (`flags_report.html`) with:
  - the SPAdes top-N contigs as an inline SVG diagram (no Bandage needed),
  - the six signals as a colour-coded panel,
  - a verdict badge (`clean` / `split_assembly` / `contamination` /
    `mixed` / `ambiguous`),
  - if a flag is raised: BLAST results for the top-2 contigs (embedded),
  - copy-pasteable rescue commands when verdict is `split_assembly`.

- A machine-readable JSON (`flag_metrics.json`) for downstream tools or
  scripts.

- A one-line `flag_summary.tsv` aggregated across the whole run into
  `flags_index.html`.

The user (Ivann) opens `flags_index.html` first. For any sample whose
verdict isn't `clean`, they open the per-sample report, decide what
happened, and either trust the auto-picked best contig or rerun with
manual choices. The pipeline never auto-merges contigs -- that decision
stays with the human.

---

## 5. The runtime architecture

The repo has three layers of execution:

**Layer 1 -- the work** (`steps/00_*` ... `steps/07_*`).
Each step is a self-contained bash script. Per-sample steps require
`SAMPLE=OMxxx` in the environment; global steps (00, 07) don't. Every step
loads only the modules it needs, has its own logging, and is idempotent
(rerunning is safe; pre-existing outputs are skipped).

**Layer 2 -- the orchestrators**.
- `run.sh` runs every step sequentially in the current shell, looping
  over samples for the per-sample steps. Used for development and for
  small / interactive runs.
- `submit.sh` submits every step as a SLURM job (or job array, for
  per-sample steps), chained via `--dependency=afterok=<jobid>`. Used for
  production runs on the cluster.

Both orchestrators share argument parsing, write the same `samples.tsv`
into the output directory, and export the same set of environment
variables. The step scripts don't care which one launched them.

**Layer 3 -- the SLURM wrappers** (`slurm/*.slurm`).
Tiny shims: each one figures out which sample this array task is supposed
to handle (by reading `samples.tsv` at line `$SLURM_ARRAY_TASK_ID`) and
calls the corresponding step script.

**Configuration** lives in `config.sh`. Defaults for thresholds, walltimes,
memory, and module sets. CLI flags override defaults; defaults override
nothing else. All paths are absolute.

**Shared bash helpers** live in `common.sh`: logging, file checks, sample
discovery, samples.tsv I/O, BLAST DB resolution, time accounting.

**Helper scripts** live in `scripts/`:
- `select_best_contig.py` -- step 02's contig picker.
- `flag_contigs.py` -- step 03's six-signal computation.
- `render_flags_html.py` -- step 03's HTML renderer.
- `build_flags_index.py` -- aggregator into the global index.
- `setup_inphared_db.sh` -- one-shot INPHARED installer.
- `bowtie2_breseq_wrapper.sh` -- standalone manual breseq run, outside
  the regular pipeline.

---

## 6. What the user typically does day-to-day

Ivann (the maintainer / primary user) does roughly this:

1. New batch of reads arrives in a project folder on Maestro.
2. Run `submit.sh` for every cohort that shares a phage. Cohort grouping is
   determined upstream from the wet lab notebook.
3. Wait for the SLURM chain to finish (`squeue -u $USER` to monitor).
4. Open `flags_index.html`. For any non-`clean` sample, open the per-sample
   report and decide what to do. In ~80% of cases the verdict is
   `split_assembly` and the auto-picked best contig is fine.
5. Open `<sample>/05_blast/blast_report.html` to confirm phage identity.
6. If breseq was run: open `<sample>/06_breseq/breseq_output/output/index.html`.
7. If multi: open `07_compare/compare.html` for the cross-clone view.
8. Paste the relevant figures and conclusions into the lab notebook.

The whole thing should be a few clicks once the cohort is launched -- no
copy-paste through Galaxy, no manual BLAST, no re-running breseq with
different references unless step 03 raised a flag.

---

## 7. What the pipeline deliberately does NOT do

To keep scope and risk under control, several things are out of scope.
Knowing these stops people from wedging features in the wrong place:

- **No long-read or hybrid assembly.** Illumina paired-end only.
- **No phage type classification (Caudoviricetes/etc.) automatic.**
  pharokka annotates; classification is read off from BLAST + manual.
- **No automatic split-assembly merging.** Step 03 raises the flag and
  the user decides. The HTML offers rescue commands but does not run them.
- **No phage tree / taxonomy reconstruction.** Out of scope; do that in a
  separate notebook with the BLAST output as input.
- **No host range prediction.** Out of scope.
- **No automatic re-annotation after manual contig fix.** Re-run from
  step 04 with `--from 4` after fixing.

---

## 8. Where to look next

- `README.md` -- complete reference: every flag, every input, every output.
- `MODULES.md` -- cluster module versions (Maestro snapshot).
- `TROUBLESHOOTING.md` -- every problem we hit during development with the
  fix and the reasoning.
- `scripts/flag_contigs.py` -- if you want to understand or change the
  step-03 verdict logic (the most subtle part of the code).
- `submit.sh` -- if you need to understand or change the SLURM submission
  chain.

---

## 9. Maintainer

Ivann Gutierrez (`gutierrezivann.92@gmail.com`), Institut Pasteur, OMM12
phage project (Phage3C team).
