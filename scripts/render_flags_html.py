#!/usr/bin/env python3
"""
render_flags_html.py

Read a flag_metrics.json (produced by flag_contigs.py) and optionally a
BLAST result file, and write a single self-contained HTML report.

No external assets (no <img src="...">, no <script src="...">). Everything
-- the SVG graph sketch and the CSS -- is inlined so you can e-mail,
archive, or browse the file with no network dependency.

Usage:
    python3 render_flags_html.py \
        --json flags/flag_metrics.json \
        --out  flags/flags_report.html \
        [--blast-top2 flags/blast_top2.tsv] \
        [--sample OM144] \
        [--phage-name LF73_P4]
"""
from __future__ import annotations

import argparse
import json
import html as html_lib
import math
from pathlib import Path


VERDICT_STYLES = {
    "clean":         ("#2ca02c", "CLEAN",           "One dominant contig, no secondary large contig to worry about."),
    "split_assembly":("#e6a817", "SPLIT_ASSEMBLY",  "Multiple large contigs likely come from the SAME phage genome. SPAdes failed to merge them. Consider reassembly with tweaked parameters or manual joining."),
    "contamination": ("#d62728", "CONTAMINATION",   "A large non-best contig shows divergent coverage/GC and no graph links. Likely a different organism or molecule than the target phage."),
    "mixed":         ("#9467bd", "MIXED",           "Both split-assembly and contamination signals present. Needs manual inspection."),
    "ambiguous":     ("#7f7f7f", "AMBIGUOUS",       "Weak signals; nothing definitive. Review the details below."),
}


CSS = """
:root {
  --fg: #222;
  --muted: #666;
  --bg: #fafafa;
  --accent: #006666;
  --border: #ddd;
}
body {
  font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Arial, sans-serif;
  margin: 0; padding: 0;
  color: var(--fg); background: var(--bg);
  line-height: 1.45;
}
main { max-width: 1100px; margin: 0 auto; padding: 1.5em 2em 3em; }
h1 { margin: 0 0 0.2em; font-size: 1.5em; }
h2 { margin-top: 2em; font-size: 1.15em; color: var(--accent);
     border-bottom: 1px solid var(--border); padding-bottom: 0.2em; }
h3 { margin-top: 1.4em; font-size: 1em; }
table { border-collapse: collapse; width: 100%; margin: 0.6em 0 1em;
        font-size: 0.9em; }
th, td { padding: 0.35em 0.55em; text-align: left;
         border-bottom: 1px solid var(--border); }
th { background: #f0f0f0; }
td.num { text-align: right; font-variant-numeric: tabular-nums; }
.chosen { background: #eef7ee; font-weight: 600; }
.badge { display: inline-block; padding: 0.25em 0.8em; border-radius: 3px;
         color: #fff; font-weight: 700; letter-spacing: 0.03em;
         font-size: 0.95em; }
.sub { color: var(--muted); font-size: 0.9em; }
code { background: #eee; padding: 0.05em 0.3em; border-radius: 2px;
       font-family: "Menlo", "Monaco", "Courier New", monospace; }
pre  { background: #f4f4f4; padding: 0.8em 1em; overflow-x: auto;
       font-size: 0.85em; border-left: 3px solid var(--accent); }
ul { padding-left: 1.4em; }
.header-box { background: #fff; border: 1px solid var(--border);
              padding: 1em 1.2em; border-radius: 4px; margin-bottom: 1em; }
.reasons { margin: 0.3em 0 0 0; }
.signal-yes { color: #2ca02c; font-weight: 600; }
.signal-no  { color: #999; }
.rescue { background: #fffbe6; border: 1px solid #f0cc66; padding: 1em 1.2em;
          border-radius: 4px; margin-top: 1em; }
.legend { display: flex; gap: 1em; font-size: 0.85em; color: var(--muted);
          margin: 0.3em 0 0.5em; flex-wrap: wrap; }
.legend span { display: inline-flex; align-items: center; gap: 0.3em; }
.box { width: 12px; height: 12px; border-radius: 2px;
       border: 1px solid #999; display: inline-block; }
footer { margin-top: 3em; color: var(--muted); font-size: 0.8em;
         border-top: 1px solid var(--border); padding-top: 1em; }
"""


def fmt_bool(v: bool) -> str:
    if v:
        return '<span class="signal-yes">&#10003; yes</span>'
    return '<span class="signal-no">&#8212;</span>'


def cov_color(cov: float, cov_max: float) -> str:
    """
    Map coverage to a color on a 3-stop scale:
      low (gray) -> mid (teal) -> high (dark red).
    """
    if cov_max <= 0:
        return "#999"
    t = min(1.0, math.log10(max(1.0, cov)) / math.log10(max(2.0, cov_max)))
    # interpolate between three anchors
    stops = [(0.0, (200, 200, 200)),
             (0.5, (0,  120, 120)),
             (1.0, (160,  40,  40))]
    # find surrounding stops
    for i in range(len(stops) - 1):
        t0, c0 = stops[i]
        t1, c1 = stops[i+1]
        if t0 <= t <= t1:
            f = (t - t0) / (t1 - t0) if t1 > t0 else 0.0
            rgb = tuple(int(c0[k] + f*(c1[k]-c0[k])) for k in range(3))
            return f"rgb({rgb[0]},{rgb[1]},{rgb[2]})"
    return "#888"


# ---------------------------------------------------------------------------
# SVG sketch of the top-N contigs + links
# ---------------------------------------------------------------------------

def build_svg(top: list[dict], pair_signals: list[dict],
              bridge_matrix: dict[str, int]) -> str:
    """
    Horizontal layout, one rectangle per top contig. Width ~ log(length),
    fill color ~ log(coverage). Connecting arcs drawn between contigs that
    share GFA edges, same CC, or have bridging reads.

    Returns an SVG string, including the outer <svg> tag.
    """
    if not top:
        return "<svg></svg>"

    pad_x = 40
    pad_y = 40
    gap_x = 30
    h = 80
    min_w, max_w = 80, 240
    lengths = [c["length"] for c in top]
    max_len = max(lengths)
    cov_max = max(c["cov"] for c in top)
    # Widths proportional to log(length)
    widths = []
    for c in top:
        ratio = math.log(max(1, c["length"])) / math.log(max(2, max_len))
        w = int(min_w + ratio * (max_w - min_w))
        widths.append(w)

    total_w = sum(widths) + gap_x * (len(top) - 1) + pad_x * 2
    total_h = pad_y * 2 + h + 90   # extra space for labels + links/legend

    # Positions of each contig's center-top
    xs = []
    cur = pad_x
    for w in widths:
        xs.append(cur)   # left edge
        cur += w + gap_x

    # Build arcs for pair signals (when any "link" signal is present)
    # Map name -> (left_x, width)
    idx_by_name = {c["name"]: i for i, c in enumerate(top)}

    arcs_html = []
    for p in pair_signals:
        if p["a"] not in idx_by_name or p["b"] not in idx_by_name:
            continue
        ia, ib = idx_by_name[p["a"]], idx_by_name[p["b"]]
        if ia == ib:
            continue
        # sort so we draw from left to right
        if ia > ib:
            ia, ib = ib, ia
        # Arc center-top points
        xa = xs[ia] + widths[ia] / 2
        xb = xs[ib] + widths[ib] / 2
        y0 = pad_y + 5            # above rectangles
        ctrl_y = max(6, pad_y - 25)

        # classify which kind of link
        link_kinds = []
        if p.get("shared_edges"):        link_kinds.append(("shared edges",       "#006666", 3, ""))
        if p.get("connected_component"):link_kinds.append(("same GFA component","#3385cc", 2, "4,3"))
        if p.get("bridge_pairs"):        link_kinds.append((f"{p['bridge_pairs']} bridging pairs",
                                                             "#e6a817", 2, "1,3"))
        if p.get("terminal_overlap_length"):
            link_kinds.append((f"terminal overlap "
                               f"{p['terminal_overlap_length']} bp @ "
                               f"{p['terminal_overlap_identity']:.0f}%",
                               "#9467bd", 2, "6,2"))

        # Stack multiple arcs slightly offset
        for j, (label, color, width, dash) in enumerate(link_kinds):
            off = j * 8
            path = (f"M {xa:.1f} {y0} "
                    f"C {xa:.1f} {ctrl_y - off}, "
                    f"{xb:.1f} {ctrl_y - off}, "
                    f"{xb:.1f} {y0}")
            dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
            arcs_html.append(
                f'<path d="{path}" fill="none" stroke="{color}" '
                f'stroke-width="{width}"{dash_attr}>'
                f'<title>{label}: {p["a"]} &lt;&gt; {p["b"]}</title>'
                f'</path>'
            )

    # Boxes
    box_y = pad_y + 40
    rects_html = []
    label_html = []
    for i, c in enumerate(top):
        x = xs[i]
        color = cov_color(c["cov"], cov_max)
        chosen_ring = ' stroke="#2ca02c" stroke-width="3"' if c.get("chosen") else ' stroke="#555"'
        rects_html.append(
            f'<rect x="{x}" y="{box_y}" width="{widths[i]}" height="{h}" '
            f'fill="{color}" rx="4"{chosen_ring}>'
            f'<title>NODE_{c["idx"]} | length={c["length"]} bp | '
            f'cov={c["cov"]} | GC={c["gc"]}% {"| CHOSEN" if c.get("chosen") else ""}'
            f'</title></rect>'
        )
        # Labels
        label_html.append(
            f'<text x="{x + widths[i]/2:.1f}" y="{box_y + h/2 - 2:.1f}" '
            f'text-anchor="middle" fill="#fff" font-weight="700" '
            f'font-family="Menlo,monospace" font-size="13">'
            f'NODE_{c["idx"]}</text>'
        )
        label_html.append(
            f'<text x="{x + widths[i]/2:.1f}" y="{box_y + h/2 + 14:.1f}" '
            f'text-anchor="middle" fill="#fff" font-size="11" '
            f'font-family="Menlo,monospace">'
            f'{_human_bp(c["length"])} | {c["cov"]:.0f}x | '
            f'GC {c["gc"]:.1f}%</text>'
        )

    # Legend (bottom)
    ly = box_y + h + 25
    legend = (
        f'<g font-family="sans-serif" font-size="11" fill="#444">'
        f'<line x1="{pad_x}" y1="{ly}" x2="{pad_x+30}" y2="{ly}" '
        f'stroke="#006666" stroke-width="3" />'
        f'<text x="{pad_x+38}" y="{ly+4}">shared GFA edge</text>'
        f'<line x1="{pad_x+170}" y1="{ly}" x2="{pad_x+200}" y2="{ly}" '
        f'stroke="#3385cc" stroke-width="2" stroke-dasharray="4,3" />'
        f'<text x="{pad_x+208}" y="{ly+4}">same GFA component</text>'
        f'<line x1="{pad_x+370}" y1="{ly}" x2="{pad_x+400}" y2="{ly}" '
        f'stroke="#e6a817" stroke-width="2" stroke-dasharray="1,3" />'
        f'<text x="{pad_x+408}" y="{ly+4}">read-pair bridging</text>'
        f'<line x1="{pad_x+540}" y1="{ly}" x2="{pad_x+570}" y2="{ly}" '
        f'stroke="#9467bd" stroke-width="2" stroke-dasharray="6,2" />'
        f'<text x="{pad_x+578}" y="{ly+4}">terminal overlap</text>'
        f'</g>'
    )

    svg = (
        f'<svg viewBox="0 0 {max(total_w, 780)} {total_h}" '
        f'xmlns="http://www.w3.org/2000/svg" '
        f'role="img" aria-label="Assembly connectivity sketch" '
        f'style="max-width:100%; height:auto; background:#fff; '
        f'border:1px solid #ddd; border-radius:4px;">'
        + "".join(arcs_html)
        + "".join(rects_html)
        + "".join(label_html)
        + legend
        + '</svg>'
    )
    return svg


def _human_bp(n: int) -> str:
    if n >= 1_000_000:
        return f"{n/1e6:.2f} Mb"
    if n >= 1_000:
        return f"{n/1e3:.1f} kb"
    return f"{n} bp"


# ---------------------------------------------------------------------------
# BLAST parsing (optional)
# ---------------------------------------------------------------------------

def parse_blast(path: Path) -> list[dict]:
    """
    Parse a tab-delimited BLAST output (outfmt 6, qseqid sseqid pident
    length mismatch gapopen qstart qend sstart send evalue bitscore
    stitle). Returns a list of dict rows. stitle column is optional; if
    absent we derive one from sseqid.
    """
    rows = []
    if not path.is_file():
        return rows
    with path.open() as fh:
        for line in fh:
            line = line.rstrip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 12:
                continue
            d = {
                "qseqid":   parts[0],
                "sseqid":   parts[1],
                "pident":   float(parts[2]),
                "length":   int(parts[3]),
                "mismatch": int(parts[4]) if parts[4].isdigit() else 0,
                "evalue":   parts[10],
                "bitscore": parts[11],
                "stitle":   parts[12] if len(parts) >= 13 else parts[1],
            }
            rows.append(d)
    return rows


def blast_section(rows: list[dict]) -> str:
    if not rows:
        return ("<p class=\"sub\">BLAST was not run for this sample "
                "(no flag triggered, or BLAST DB not configured).</p>")
    # Show top 10 unique subject per query, sorted by bitscore
    # First group by query
    out = ['<table><thead><tr>'
           '<th>Query</th><th>Subject title</th>'
           '<th class="num">% identity</th><th class="num">Length</th>'
           '<th class="num">E-value</th><th class="num">Bitscore</th>'
           '</tr></thead><tbody>']
    for r in rows:
        out.append(
            '<tr>'
            f'<td><code>{html_lib.escape(r["qseqid"])}</code></td>'
            f'<td>{html_lib.escape(r["stitle"])[:110]}</td>'
            f'<td class="num">{r["pident"]:.2f}</td>'
            f'<td class="num">{r["length"]}</td>'
            f'<td class="num">{r["evalue"]}</td>'
            f'<td class="num">{r["bitscore"]}</td>'
            '</tr>'
        )
    out.append('</tbody></table>')
    return "".join(out)


# ---------------------------------------------------------------------------
# Rescue commands (only for split_assembly / mixed)
# ---------------------------------------------------------------------------

def rescue_commands(sample: str, out_dir_hint: str,
                    cov_best: float) -> str:
    """
    Suggest 2-3 concrete commands the user can copy-paste to attempt
    re-assembly. out_dir_hint is the pipeline's OUT_DIR path (used for
    placeholders).
    """
    ood = out_dir_hint
    # Subsampling: aim for 100x. Ratio = 100/cov_best (approx).
    if cov_best > 150:
        ratio = max(0.1, min(0.9, 100.0 / cov_best))
    else:
        ratio = 0.5
    cmds = f"""# 1) Subsample reads to ~100x with seqtk (current cov = {cov_best:.0f}x, aim 100x)
#    SPAdes accuracy often drops above ~150x due to random errors piling up.
module load seqtk/1.4 SPAdes/4.2.0
R1={ood}/{sample}/01_demix/phage_R1.fastq.gz
R2={ood}/{sample}/01_demix/phage_R2.fastq.gz
SUB={ood}/{sample}/02b_rescue_subsample
mkdir -p $SUB
seqtk sample -s 42 $R1 {ratio:.2f} | gzip > $SUB/R1.fq.gz
seqtk sample -s 42 $R2 {ratio:.2f} | gzip > $SUB/R2.fq.gz
spades.py --isolate -1 $SUB/R1.fq.gz -2 $SUB/R2.fq.gz \\
          -o $SUB/spades --threads 12 --memory 60

# 2) Re-run SPAdes in --isolate mode (better for very high coverage)
#    Keeping original reads this time.
spades.py --isolate -1 $R1 -2 $R2 \\
          -o {ood}/{sample}/02c_rescue_isolate/spades \\
          --threads 12 --memory 60

# 3) Manual: open the assembly graph in Bandage (if installed locally)
#    and look at whether NODE_1 and NODE_2 connect.
#    assembly_graph_with_scaffolds.gfa at:
#    {ood}/{sample}/02_assemble/spades/assembly_graph_with_scaffolds.gfa
"""
    return cmds


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json",      required=True)
    ap.add_argument("--out",       required=True)
    ap.add_argument("--blast-top2", default=None,
                    help="Optional BLAST outfmt-6 result for top-2 contigs")
    ap.add_argument("--sample",     default=None)
    ap.add_argument("--phage-name", default="")
    ap.add_argument("--out-dir-hint", default="results_test",
                    help="Used for code snippets in the rescue section")
    args = ap.parse_args()

    with Path(args.json).open() as fh:
        data = json.load(fh)

    sample = args.sample or data.get("sample", "unknown")
    verdict = data.get("verdict", "ambiguous")
    color, label, description = VERDICT_STYLES.get(
        verdict, VERDICT_STYLES["ambiguous"])

    top = data.get("top_contigs", [])
    pair_sigs = data.get("pair_signals", [])
    bridges = data.get("bridge_matrix", {})
    self_cnt = data.get("self_pair_counts", {})
    thresh = data.get("thresholds", {})
    tools  = data.get("tools_available", {})
    reasons = data.get("reasons", [])

    # --- Contigs table --------------------------------------------------------
    rows_html = []
    for c in top:
        cls = "chosen" if c.get("chosen") else ""
        self_p = self_cnt.get(c["name"], 0)
        rows_html.append(
            f'<tr class="{cls}">'
            f'<td>NODE_{c["idx"]}</td>'
            f'<td class="num">{c["length"]:,}</td>'
            f'<td class="num">{c["cov"]:.2f}</td>'
            f'<td class="num">{c["gc"]:.2f}</td>'
            f'<td class="num">{c.get("n_edges",0)}</td>'
            f'<td class="num">{self_p:,}</td>'
            f'<td>{"&#10003;" if c.get("chosen") else ""}</td>'
            '</tr>'
        )
    contig_table = (
        '<table><thead><tr>'
        '<th>Contig</th><th class="num">Length (bp)</th>'
        '<th class="num">Cov</th><th class="num">GC%</th>'
        '<th class="num"># GFA edges</th>'
        '<th class="num">Self-pairs (bothR on same contig)</th>'
        '<th>Chosen</th>'
        '</tr></thead><tbody>'
        + "".join(rows_html) + '</tbody></table>'
    )

    # --- Signal matrix table --------------------------------------------------
    sig_rows = []
    for p in pair_sigs:
        sig_rows.append(
            '<tr>'
            f'<td><code>NODE:{p["a"].split("_")[1]}</code></td>'
            f'<td><code>NODE:{p["b"].split("_")[1]}</code></td>'
            f'<td>{fmt_bool(p["cov_similar"])}</td>'
            f'<td>{fmt_bool(p["gc_similar"])}</td>'
            f'<td>{fmt_bool(p["shared_edges"])}</td>'
            f'<td>{fmt_bool(p["connected_component"])}</td>'
            f'<td class="num">{p["bridge_pairs"] if p["bridge_pairs"] else "&#8212;"}</td>'
            f'<td>{("%d bp @ %.1f%%" % (p["terminal_overlap_length"], p["terminal_overlap_identity"])) if p["terminal_overlap_length"] else "&#8212;"}</td>'
            '</tr>'
        )
    sig_table = (
        '<table><thead><tr>'
        '<th>A</th><th>B</th>'
        '<th>Cov similar?</th><th>GC similar?</th>'
        '<th>Shared GFA edges?</th><th>Same GFA component?</th>'
        '<th class="num">Bridging pairs</th>'
        '<th>Terminal overlap</th>'
        '</tr></thead><tbody>'
        + "".join(sig_rows) + '</tbody></table>'
        if sig_rows else '<p class="sub">No secondary contig with signals.</p>'
    )

    # --- SVG ------------------------------------------------------------------
    svg = build_svg(top, pair_sigs, bridges)

    # --- BLAST ----------------------------------------------------------------
    if args.blast_top2:
        blast_rows = parse_blast(Path(args.blast_top2))
    else:
        blast_rows = []
    blast_html = blast_section(blast_rows)

    # --- Rescue ---------------------------------------------------------------
    best_cov = top[0]["cov"] if top else 0.0
    rescue_html = ""
    if verdict in ("split_assembly", "mixed"):
        rescue_html = (
            '<div class="rescue">'
            '<h3>Suggested rescue commands</h3>'
            '<p class="sub">Copy-paste as-is; they assume the same cluster '
            'module set as the main pipeline.</p>'
            '<pre>' + html_lib.escape(
                rescue_commands(sample, args.out_dir_hint, best_cov)
            ) + '</pre></div>'
        )
    elif verdict == "contamination":
        rescue_html = (
            '<div class="rescue">'
            '<h3>Suggested manual check</h3>'
            '<p>Contamination-like contig detected. Typical causes:</p>'
            '<ul>'
            '<li>Missing species in the bacterial multifasta (bowtie2 could '
            'not remove those reads, so they went into SPAdes).</li>'
            '<li>A plasmid or other replicon co-purified with the phage.</li>'
            '<li>A cross-sample barcode leak from the Illumina run.</li>'
            '</ul>'
            '<p>Next step: BLAST the non-best contig against NCBI nt to '
            'identify its origin, then either add its source to the '
            'bacterial reference or re-check the wet-lab prep.</p>'
            '</div>'
        )

    # --- Threshold info -------------------------------------------------------
    thr_rows = (
        f'<li>min_length = {thresh.get("min_length", "?")} bp</li>'
        f'<li>cov_similarity cutoff = |&Delta;|/cov &lt; {thresh.get("cov_similarity", "?")}</li>'
        f'<li>gc_similarity cutoff = &Delta; &lt; {thresh.get("gc_similarity", "?")} points</li>'
        f'<li>min_bridge_pairs = {thresh.get("min_bridge_pairs", "?")}</li>'
        f'<li>terminal overlap window = {thresh.get("terminal_window", "?")} bp, '
        f'identity &ge; {thresh.get("terminal_identity", "?")}%, '
        f'length &ge; {thresh.get("terminal_length", "?")} bp</li>'
    )
    tool_rows = (
        f'<li>bowtie2 available: {"yes" if tools.get("bowtie2") else "NO (read-bridging skipped)"}</li>'
        f'<li>samtools available: {"yes" if tools.get("samtools") else "NO"}</li>'
        f'<li>blastn available: {"yes" if tools.get("blastn") else "NO (terminal overlap skipped)"}</li>'
    )

    # --- Final HTML -----------------------------------------------------------
    phage_info = (f'<span class="sub"> &bull; phage: '
                  f'<code>{html_lib.escape(args.phage_name)}</code></span>'
                  if args.phage_name else "")

    reasons_html = (
        '<ul class="reasons">' +
        "".join(f'<li>{html_lib.escape(r)}</li>' for r in reasons) +
        '</ul>'
    ) if reasons else '<p class="sub">No specific reasons recorded.</p>'

    doc = f"""<!DOCTYPE html>
<html lang="en"><head>
<meta charset="utf-8">
<title>Flags report &ndash; {html_lib.escape(sample)}</title>
<style>{CSS}</style>
</head><body><main>

<h1>Contamination / split-assembly flags
    <span class="sub">&ndash; sample <code>{html_lib.escape(sample)}</code>{phage_info}</span>
</h1>

<div class="header-box">
  <span class="badge" style="background:{color}">{label}</span>
  &nbsp; <span class="sub">{html_lib.escape(description)}</span>
  <h3 style="margin-top:1em">Reasons</h3>
  {reasons_html}
</div>

<h2>Top contigs</h2>
{contig_table}

<h2>Assembly connectivity sketch</h2>
<p class="sub">Each box is a top contig (green outline = chosen best_contig). Arcs show graph/read links between contigs:</p>
{svg}

<h2>Pairwise signals (best_contig vs. others)</h2>
{sig_table}

<h2>BLAST (top-2 contigs)</h2>
{blast_html}

{rescue_html}

<h2>Parameters and environment</h2>
<ul>{thr_rows}</ul>
<p class="sub">External tools used by this report:</p>
<ul>{tool_rows}</ul>

<footer>
Generated by <code>pipeline_phage_withAI</code> step 03 &ndash;
<code>flag_contigs.py</code> + <code>render_flags_html.py</code>.
Self-contained file: no external resources.
</footer>

</main></body></html>
"""
    Path(args.out).write_text(doc)
    print(f"[render_flags_html] wrote {args.out}")
    return 0


if __name__ == "__main__":
    import sys
    sys.exit(main())
