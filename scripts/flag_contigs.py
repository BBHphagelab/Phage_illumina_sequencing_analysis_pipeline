#!/usr/bin/env python3
"""
flag_contigs.py

Step 03 core logic: decide whether the SPAdes assembly for ONE sample is

    - "clean"          : one dominant contig, rest are artefacts
    - "split_assembly" : multiple large contigs that come from the SAME
                         phage genome (SPAdes could not merge them).
                         User should try reassembly with different params
                         or join contigs manually.
    - "contamination"  : multiple large contigs that come from DIFFERENT
                         molecules. User should re-check the bacterial
                         reference or the demix step.

Signals used (each weighted on/off):

    A. Coverage similarity     cov_i close to cov_best  -> same population
    B. GC%  similarity         gc_i  close to gc_best   -> same genome
    C. GFA shared edges        scaffolds share an edge  -> overlap in graph
    D. GFA connected component edges in same component  -> linked in graph
    E. Read-pair bridging      pairs span two contigs   -> physically linked
    F. Terminal overlap        ends BLAST match         -> circular / repeat

    split_assembly verdict: >=2 of {A, B, C, D, E, F} for at least one
                            non-best contig of sufficient length.

    contamination verdict:  a large non-best contig with NONE of the above
                            signals (different coverage, different GC,
                            unlinked in graph, no bridging reads).

    clean verdict:          no non-best contig >= min-length, OR all
                            non-best contigs are short/artefact-ish.

Output: writes <out-dir>/flag_metrics.json with all signals + verdict.
That JSON is consumed by render_flags_html.py to build the report.

Dependencies: only Python 3 stdlib + bowtie2/samtools on PATH (for the
read-bridging step) + blastn on PATH (for terminal overlap). If those
tools are not available, their sections are skipped and noted in the JSON.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from dataclasses import dataclass, asdict, field
from pathlib import Path

HDR_RE = re.compile(
    r"^>NODE_(?P<idx>\d+)_length_(?P<length>\d+)_cov_(?P<cov>[\d.]+)"
)


# ---------------------------------------------------------------------------
# Data classes
# ---------------------------------------------------------------------------

@dataclass
class Contig:
    idx: int
    header: str           # full header incl. leading '>'
    name: str             # "NODE_1_length_..._cov_..."  (no '>')
    length: int
    cov: float
    seq: str = ""
    gc: float = 0.0
    edges: set = field(default_factory=set)   # edge IDs from scaffolds.paths
    chosen: bool = False


@dataclass
class PairSignals:
    a: str                # "NODE_1_..."
    b: str                # "NODE_2_..."
    cov_similar: bool
    gc_similar: bool
    shared_edges: bool
    connected_component: bool
    bridge_pairs: int
    terminal_overlap_identity: float = 0.0
    terminal_overlap_length: int = 0

    @property
    def signal_count(self) -> int:
        s = 0
        if self.cov_similar:          s += 1
        if self.gc_similar:           s += 1
        if self.shared_edges:         s += 1
        if self.connected_component: s += 1
        if self.bridge_pairs:         s += 1
        if self.terminal_overlap_length:
            s += 1
        return s


# ---------------------------------------------------------------------------
# Parsers
# ---------------------------------------------------------------------------

def parse_scaffolds(path: Path) -> list[Contig]:
    """Parse scaffolds.fasta, return list of Contig (sequence included)."""
    out: list[Contig] = []
    hdr = None
    seqs: list[str] = []

    def flush():
        if hdr is None:
            return
        m = HDR_RE.match(hdr)
        if not m:
            return
        seq = "".join(seqs).upper()
        gc = 0.0
        if seq:
            gc = 100.0 * (seq.count("G") + seq.count("C")) / len(seq)
        out.append(Contig(
            idx=int(m.group("idx")),
            header=hdr,
            name=hdr[1:],
            length=int(m.group("length")),
            cov=float(m.group("cov")),
            seq=seq,
            gc=gc,
        ))

    with path.open() as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                flush()
                hdr = line
                seqs = []
            else:
                seqs.append(line)
        flush()
    return out


def parse_paths(path: Path, contigs: list[Contig]) -> None:
    """
    Parse scaffolds.paths to fill each Contig's `edges` set with the GFA
    edge IDs it uses. Format:

        NODE_1_length_..._cov_...
        edge_1+,edge_2-,edge_3+
        NODE_1_length_..._cov_..._RC
        edge_3-,edge_2+,edge_1-

    We ignore the _RC lines (reverse complement of the same path). Edges
    have +/- orientation suffixes; we strip those.
    """
    by_name = {c.name: c for c in contigs}
    if not path.is_file():
        return
    with path.open() as fh:
        name = None
        for line in fh:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith("NODE_"):
                if line.endswith("'") or line.endswith("_RC"):
                    name = None          # skip reverse complement path
                else:
                    name = line
            else:
                if name is None or name not in by_name:
                    continue
                for tok in line.split(","):
                    tok = tok.strip()
                    if not tok:
                        continue
                    # token looks like "12345+" or "12345-" -- strip last char
                    edge_id = tok[:-1] if tok[-1] in "+-" else tok
                    by_name[name].edges.add(edge_id)


def parse_gfa_links(gfa: Path) -> dict[str, set[str]]:
    """
    Parse a GFA assembly_graph_with_scaffolds.gfa and return a graph over
    segment IDs (edges in SPAdes parlance), where seg A links to seg B iff
    there is an L line connecting them (orientation-agnostic for our use).

    Returns adjacency dict {seg_id: set(neighbor_seg_ids)}.
    """
    adj: dict[str, set[str]] = defaultdict(set)
    if not gfa.is_file():
        return adj
    with gfa.open() as fh:
        for line in fh:
            if not line.startswith("L\t"):
                continue
            parts = line.rstrip().split("\t")
            # L  <from>  <from_ori>  <to>  <to_ori>  <cigar>
            if len(parts) < 5:
                continue
            a, b = parts[1], parts[3]
            adj[a].add(b)
            adj[b].add(a)
    return adj


def connected_components(adj: dict[str, set[str]]) -> dict[str, int]:
    """Classic BFS-based CC labelling. Returns {seg_id: component_id}."""
    label: dict[str, int] = {}
    cid = 0
    for start in adj:
        if start in label:
            continue
        cid += 1
        stack = [start]
        while stack:
            node = stack.pop()
            if node in label:
                continue
            label[node] = cid
            stack.extend(adj.get(node, ()))
    return label


# ---------------------------------------------------------------------------
# Read-pair bridging: align reads to top-N contigs and count cross-pairs
# ---------------------------------------------------------------------------

def write_fasta(contigs: list[Contig], out_path: Path) -> None:
    with out_path.open("w") as fh:
        for c in contigs:
            fh.write(f"{c.header}\n")
            # SPAdes scaffolds have no line wrap originally, but make 80-col
            for i in range(0, len(c.seq), 80):
                fh.write(c.seq[i:i+80] + "\n")


def bridge_matrix(
    top: list[Contig],
    r1: Path,
    r2: Path,
    workdir: Path,
    threads: int,
) -> tuple[dict, dict[str, int]]:
    """
    Align R1/R2 to a temporary index of the top-N contigs, count for each
    pair of contigs how many read pairs have R1 on one and R2 on the
    other. Returns:
        matrix  : { "NODE_i,NODE_j": count, ... }  symmetric, i != j
        self_counts: { "NODE_i": count_of_pairs_both_on_i }
    Skips gracefully if bowtie2/samtools absent; returns empty dicts.
    """
    if not (shutil.which("bowtie2") and shutil.which("samtools")):
        return {}, {}

    fasta = workdir / "top_contigs.fasta"
    write_fasta(top, fasta)
    idx = workdir / "top_contigs_idx"

    subprocess.run(
        ["bowtie2-build", "--quiet", str(fasta), str(idx)],
        check=True, cwd=workdir,
    )

    sam = workdir / "align.sam"
    bt2_log = workdir / "bowtie2_bridge.log"
    with bt2_log.open("w") as lf:
        subprocess.run(
            [
                "bowtie2", "-x", str(idx),
                "-1", str(r1), "-2", str(r2),
                "--threads", str(threads),
                "--no-unal",
                "--sensitive",
                "-S", str(sam),
            ],
            check=True, stderr=lf,
        )

    # Walk SAM, pair R1+R2 by QNAME
    # samtools view -F 256 to ignore secondaries
    result = defaultdict(int)
    self_counts: dict[str, int] = defaultdict(int)
    name_to_ref: dict[str, str] = {}

    view = subprocess.Popen(
        ["samtools", "view", "-F", "256", str(sam)],
        stdout=subprocess.PIPE, text=True,
    )
    assert view.stdout is not None
    for line in view.stdout:
        cols = line.rstrip().split("\t")
        if len(cols) < 7:
            continue
        qname, flag_s, rname = cols[0], cols[1], cols[2]
        if rname == "*":
            continue
        flag = int(flag_s)
        # Need both mates. Only record when we've seen both mates.
        other = name_to_ref.pop(qname, None)
        if other is None:
            name_to_ref[qname] = rname
            continue
        if other == rname:
            self_counts[rname] += 1
        else:
            key = ",".join(sorted([other, rname]))
            result[key] += 1
    view.wait()

    return dict(result), dict(self_counts)


# ---------------------------------------------------------------------------
# Terminal overlap BLAST
# ---------------------------------------------------------------------------

def terminal_overlap(
    a: Contig, b: Contig, window: int, workdir: Path,
) -> tuple[float, int]:
    """
    Check whether the ends of two contigs share overlap. Extracts the last
    `window` bp of A and the first `window` bp of B (and vice versa),
    BLASTs them against each other. Returns (best_pct_identity, best_length).

    Returns (0.0, 0) if blastn unavailable or no hit.
    """
    if not shutil.which("blastn"):
        return 0.0, 0

    def tail(seq: str, n: int) -> str:
        return seq[-n:] if len(seq) > n else seq

    def head(seq: str, n: int) -> str:
        return seq[:n] if len(seq) > n else seq

    queries = [
        ("A_tail", tail(a.seq, window)),
        ("A_head", head(a.seq, window)),
    ]
    refs = [
        ("B_tail", tail(b.seq, window)),
        ("B_head", head(b.seq, window)),
    ]

    qf = workdir / "qry.fa"
    rf = workdir / "ref.fa"
    with qf.open("w") as fh:
        for name, seq in queries:
            fh.write(f">{name}\n{seq}\n")
    with rf.open("w") as fh:
        for name, seq in refs:
            fh.write(f">{name}\n{seq}\n")

    # Build small blast DB, then blast
    try:
        subprocess.run(
            ["makeblastdb", "-dbtype", "nucl", "-in", str(rf), "-out",
             str(workdir / "refdb")],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )
        res = subprocess.run(
            ["blastn", "-query", str(qf), "-db", str(workdir / "refdb"),
             "-outfmt", "6 qseqid sseqid pident length evalue",
             "-word_size", "20", "-evalue", "1e-5"],
            check=True, capture_output=True, text=True,
        )
    except (subprocess.CalledProcessError, FileNotFoundError):
        return 0.0, 0

    best_ident, best_len = 0.0, 0
    for line in res.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) < 4:
            continue
        try:
            ident = float(parts[2])
            length = int(parts[3])
        except ValueError:
            continue
        # Prefer longer hits; break ties by identity
        if length > best_len or (length == best_len and ident > best_ident):
            best_ident, best_len = ident, length
    return best_ident, best_len


# ---------------------------------------------------------------------------
# Verdict
# ---------------------------------------------------------------------------

def decide_verdict(pair_sigs: list[PairSignals], top: list[Contig],
                   min_len: int) -> tuple[str, list[str]]:
    """
    Return (verdict, list_of_reasons_strings).
      clean            -> no non-best contig >= min-len, or all failed signals.
      split_assembly   -> at least one non-best contig >= min-len AND
                          >=2 signals agree.
      contamination    -> a non-best contig >= min-len has zero signals
                          (divergent coverage, divergent GC, no links).
    """
    best = top[0]
    reasons: list[str] = []

    # Non-best contigs above min_len
    long_others = [c for c in top[1:] if c.length >= min_len]
    if not long_others:
        reasons.append(f"only 1 contig >= {min_len} bp (NODE_{best.idx}); no "
                       "secondary large contig to worry about")
        return "clean", reasons

    # Re-find the signals for pairs (best, other)
    best_pairs = [p for p in pair_sigs if best.name in (p.a, p.b)]

    any_split = False
    any_conta = False

    for p in best_pairs:
        other_name = p.b if p.a == best.name else p.a
        other = next((c for c in top if c.name == other_name), None)
        if other is None or other.length < min_len:
            continue
        n_sig = p.signal_count
        tag = f"NODE_{best.idx} vs NODE_{other.idx}"
        details = []
        if p.cov_similar:          details.append("similar coverage")
        if p.gc_similar:           details.append("similar GC%")
        if p.shared_edges:         details.append("shared GFA edges")
        if p.connected_component: details.append("same GFA component")
        if p.bridge_pairs:         details.append(f"{p.bridge_pairs} bridging pairs")
        if p.terminal_overlap_length:
            details.append(
                f"terminal overlap "
                f"{p.terminal_overlap_length} bp @ "
                f"{p.terminal_overlap_identity:.1f}% id"
            )

        if n_sig >= 2:
            any_split = True
            reasons.append(f"{tag} looks like SAME genome ({n_sig} signals: "
                           + ", ".join(details) + ")")
        elif n_sig == 0:
            any_conta = True
            reasons.append(f"{tag} has NO similarity signals -> possible "
                           "contamination")
        else:
            reasons.append(f"{tag} has weak signal ({n_sig}: "
                           + ", ".join(details) + ") -- ambiguous")

    if any_split and not any_conta:
        return "split_assembly", reasons
    if any_conta and not any_split:
        return "contamination", reasons
    if any_split and any_conta:
        return "mixed", reasons
    return "ambiguous", reasons


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample",    required=True)
    ap.add_argument("--scaffolds", required=True)
    ap.add_argument("--paths",     required=True,
                    help="scaffolds.paths from SPAdes")
    ap.add_argument("--gfa",       required=True,
                    help="assembly_graph_with_scaffolds.gfa")
    ap.add_argument("--best-name", required=True,
                    help="Header of the best contig (no leading >)")
    ap.add_argument("--reads-r1",  required=True)
    ap.add_argument("--reads-r2",  required=True)
    ap.add_argument("--out-dir",   required=True)
    ap.add_argument("--top-n",     type=int, default=5)
    ap.add_argument("--min-length",type=int, default=10000)
    ap.add_argument("--cov-sim",   type=float, default=0.25)
    ap.add_argument("--gc-sim",    type=float, default=2.5)
    ap.add_argument("--min-bridge-pairs", type=int, default=20)
    ap.add_argument("--terminal-window",   type=int, default=2000)
    ap.add_argument("--terminal-identity",type=float, default=95.0)
    ap.add_argument("--terminal-length",  type=int,   default=100)
    ap.add_argument("--threads",   type=int, default=4)
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    scaffolds = parse_scaffolds(Path(args.scaffolds))
    if not scaffolds:
        print("[flag_contigs] No contigs parsed from scaffolds.fasta",
              file=sys.stderr)
        return 2

    # Top-N by length
    scaffolds.sort(key=lambda c: (-c.length, -c.cov))
    top = scaffolds[:args.top_n]

    # Mark the chosen contig (even if it's not top-1 -- defensive)
    for c in top:
        if c.name == args.best_name:
            c.chosen = True
    if not any(c.chosen for c in top):
        # best might have been below top-N -- still mark it, but warn
        for c in scaffolds:
            if c.name == args.best_name:
                c.chosen = True
                if c not in top:
                    top.append(c)
                break

    # Fill in edges from scaffolds.paths
    parse_paths(Path(args.paths), scaffolds)

    # GFA connectivity
    adj = parse_gfa_links(Path(args.gfa))
    comp = connected_components(adj)

    # Build pair-wise signals
    workdir = out_dir / "tmp"
    workdir.mkdir(parents=True, exist_ok=True)
    try:
        bridge_mat, self_cnt = bridge_matrix(
            top, Path(args.reads_r1), Path(args.reads_r2),
            workdir, args.threads,
        )
    except subprocess.CalledProcessError as e:
        print(f"[flag_contigs] read-bridging failed: {e}", file=sys.stderr)
        bridge_mat, self_cnt = {}, {}

    best = next(c for c in top if c.chosen)
    pair_sigs: list[PairSignals] = []

    for other in top:
        if other.name == best.name:
            continue
        cov_ratio = (abs(other.cov - best.cov) / best.cov) if best.cov else 1.0
        gc_diff   = abs(other.gc - best.gc)
        shared    = bool(best.edges & other.edges)
        # Same GFA connected component ?
        same_cc = False
        if best.edges and other.edges:
            cc_a = {comp.get(e) for e in best.edges if e in comp}
            cc_b = {comp.get(e) for e in other.edges if e in comp}
            same_cc = bool(cc_a & cc_b)

        bridge_key = ",".join(sorted([best.name, other.name]))
        bridges = bridge_mat.get(bridge_key, 0)

        t_id, t_len = terminal_overlap(best, other, args.terminal_window,
                                        workdir)

        pair_sigs.append(PairSignals(
            a=best.name, b=other.name,
            cov_similar=(cov_ratio < args.cov_sim),
            gc_similar=(gc_diff < args.gc_sim),
            shared_edges=shared,
            connected_component=same_cc,
            bridge_pairs=bridges if bridges >= args.min_bridge_pairs else 0,
            terminal_overlap_identity=t_id,
            terminal_overlap_length=(
                t_len if (t_len >= args.terminal_length
                          and t_id >= args.terminal_identity) else 0
            ),
        ))

    verdict, reasons = decide_verdict(pair_sigs, top, args.min_length)

    # ---- JSON output -------------------------------------------------------
    def contig_dict(c: Contig) -> dict:
        return dict(
            idx=c.idx, name=c.name, length=c.length, cov=round(c.cov, 2),
            gc=round(c.gc, 2), chosen=c.chosen,
            n_edges=len(c.edges),
        )

    payload = {
        "sample": args.sample,
        "verdict": verdict,
        "reasons": reasons,
        "thresholds": {
            "min_length":         args.min_length,
            "cov_similarity":     args.cov_sim,
            "gc_similarity":      args.gc_sim,
            "min_bridge_pairs":   args.min_bridge_pairs,
            "terminal_window":    args.terminal_window,
            "terminal_identity":  args.terminal_identity,
            "terminal_length":    args.terminal_length,
        },
        "top_contigs": [contig_dict(c) for c in top],
        "pair_signals": [asdict(p) for p in pair_sigs],
        "bridge_matrix": bridge_mat,
        "self_pair_counts": self_cnt,
        "tools_available": {
            "bowtie2":   bool(shutil.which("bowtie2")),
            "samtools":  bool(shutil.which("samtools")),
            "blastn":    bool(shutil.which("blastn")),
        },
    }

    json_path = out_dir / "flag_metrics.json"
    with json_path.open("w") as fh:
        json.dump(payload, fh, indent=2)

    # ---- Summary TSV -------------------------------------------------------
    tsv_path = out_dir / "flag_summary.tsv"
    with tsv_path.open("w") as fh:
        fh.write("sample\tverdict\tbest_len\tbest_cov\tn_other_large\treasons\n")
        n_long = sum(1 for c in top[1:] if c.length >= args.min_length)
        fh.write(f"{args.sample}\t{verdict}\t{best.length}\t{best.cov:.2f}\t"
                 f"{n_long}\t{' | '.join(reasons)}\n")

    # ---- Cleanup workdir ---------------------------------------------------
    # keep it, useful for debugging; a separate script can remove later.

    print(f"[flag_contigs] verdict={verdict}  json={json_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
