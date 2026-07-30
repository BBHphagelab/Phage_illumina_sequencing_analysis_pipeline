#!/usr/bin/env python3
"""
select_best_contig.py

Given a SPAdes scaffolds.fasta (headers like NODE_1_length_12345_cov_42.3),
select the contig according to the rule validated by the user:

    "The LARGEST contig whose coverage is at least <min-cov>x."

Rationale:
    - In ~95% of cases the longest contig is the target phage.
    - Tiny k-mer artefact contigs (<1 kb) can have very high coverage; the
      min-length filter ignores them.
    - A coverage floor (default 20x) removes fragments that SPAdes kept but
      that are too poorly supported to be a real chromosome.

Outputs:
    - Writes the selected contig to --out (one-record FASTA).
    - Prints a short summary line to stdout ("sample\tlength\tcov\theader").
    - Writes <out>.selection.tsv listing ALL candidates considered, flagged
      chosen=yes/no, useful for debugging / audit trail.

Exit codes:
    0   success, best_contig.fasta written
    2   no contig passes the length + coverage filter (caller should error)
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

# SPAdes header format: >NODE_<idx>_length_<len>_cov_<cov>
_HDR_RE = re.compile(
    r"^>NODE_(?P<idx>\d+)_length_(?P<length>\d+)_cov_(?P<cov>[\d.]+)"
)


def parse_fasta(path: Path):
    """Yield (header_full, length, cov, idx, sequence_lines)."""
    hdr = None
    seq_lines: list[str] = []
    with path.open() as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if hdr is not None:
                    yield hdr, seq_lines
                hdr = line
                seq_lines = []
            else:
                seq_lines.append(line)
        if hdr is not None:
            yield hdr, seq_lines


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--in", dest="fasta", required=True,
                    help="SPAdes scaffolds.fasta")
    ap.add_argument("--out", required=True,
                    help="Where to write the selected contig (FASTA)")
    ap.add_argument("--min-length", type=int, default=10000,
                    help="Minimum contig length in bp (default: 10000)")
    ap.add_argument("--min-cov", type=float, default=20.0,
                    help="Minimum SPAdes coverage (default: 20)")
    ap.add_argument("--sample", default="sample",
                    help="Sample name, used in log output")
    args = ap.parse_args()

    fasta = Path(args.fasta)
    if not fasta.is_file():
        print(f"[select_best_contig] Input not found: {fasta}",
              file=sys.stderr)
        return 2

    candidates: list[tuple[str, list[str], int, float]] = []
    for hdr, seq in parse_fasta(fasta):
        m = _HDR_RE.match(hdr)
        if not m:
            # Unexpected header format: skip quietly, don't crash.
            continue
        length = int(m.group("length"))
        cov = float(m.group("cov"))
        candidates.append((hdr, seq, length, cov))

    if not candidates:
        print("[select_best_contig] No SPAdes-style contigs found in input.",
              file=sys.stderr)
        return 2

    # Sort all contigs by (length desc, cov desc) for a stable audit.
    candidates.sort(key=lambda x: (-x[2], -x[3]))

    # Apply filters and pick the LARGEST passing contig
    passing = [c for c in candidates if c[2] >= args.min_length
                                    and c[3] >= args.min_cov]

    # Write the audit TSV (all candidates, chosen flag)
    tsv_path = Path(f"{args.out}.selection.tsv")
    chosen_header = passing[0][0] if passing else None
    with tsv_path.open("w") as fh:
        fh.write("rank\theader\tlength\tcov\tpasses_filter\tchosen\n")
        for rank, (hdr, _seq, length, cov) in enumerate(candidates, 1):
            passes = length >= args.min_length and cov >= args.min_cov
            chosen = hdr == chosen_header
            fh.write(f"{rank}\t{hdr}\t{length}\t{cov}\t"
                     f"{'yes' if passes else 'no'}\t"
                     f"{'yes' if chosen else 'no'}\n")

    if not passing:
        # Surface the top-3 candidates so the user can see WHY nothing passed.
        msg = [
            f"[select_best_contig] No contig passes length>={args.min_length} "
            f"AND coverage>={args.min_cov} for sample '{args.sample}'.",
            "Top 3 candidates (by length desc):",
        ]
        for rank, (hdr, _seq, length, cov) in enumerate(candidates[:3], 1):
            msg.append(f"  {rank}. len={length}  cov={cov}  {hdr}")
        print("\n".join(msg), file=sys.stderr)
        return 2

    best_header, best_seq, best_len, best_cov = passing[0]
    with Path(args.out).open("w") as fh:
        fh.write(f"{best_header}\n")
        fh.write("\n".join(best_seq) + "\n")

    # Machine-parseable summary to stdout (caller shell can capture it)
    print(f"{args.sample}\t{best_len}\t{best_cov}\t{best_header[1:]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
