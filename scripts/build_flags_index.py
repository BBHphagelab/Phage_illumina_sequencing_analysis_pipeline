#!/usr/bin/env python3
"""
build_flags_index.py

Scan OUT_DIR for every OMXXX/03_flags/flag_summary.tsv + flags_report.html,
and build a single OUT_DIR/flags_index.html that lists all samples with
their verdict badge and a link to the per-sample report.

Useful when running 30+ samples: you see at a glance which ones need
manual inspection.

Usage:
    python3 build_flags_index.py --out-dir /path/to/results/ \
                                 --index  /path/to/results/flags_index.html
"""
from __future__ import annotations

import argparse
import html as html_lib
import json
import re
from pathlib import Path


VERDICT_COLOR = {
    "clean":          "#2ca02c",
    "split_assembly": "#e6a817",
    "contamination":  "#d62728",
    "mixed":          "#9467bd",
    "ambiguous":      "#7f7f7f",
}

OMXXX_RE = re.compile(r"^OM[0-9]{3}$")


CSS = """
body { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Arial,
       sans-serif; margin: 2em 3em; color: #222; }
h1 { font-size: 1.4em; }
table { border-collapse: collapse; width: 100%; margin-top: 1em;
        font-size: 0.95em; }
th, td { padding: 0.4em 0.7em; border-bottom: 1px solid #ddd;
         text-align: left; }
th { background: #eee; }
td.num { text-align: right; font-variant-numeric: tabular-nums; }
.badge { display: inline-block; padding: 0.15em 0.7em; border-radius: 3px;
         color: #fff; font-weight: 700; font-size: 0.85em; }
a { color: #006666; }
.legend span { display: inline-block; padding: 0.1em 0.5em;
               border-radius: 3px; color: #fff; margin-right: 0.5em;
               font-size: 0.8em; }
footer { margin-top: 3em; color: #777; font-size: 0.8em; }
"""


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True,
                    help="Pipeline OUT_DIR (root of results)")
    ap.add_argument("--index",   required=True,
                    help="Path to write the index HTML")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    rows = []
    for entry in sorted(out_dir.iterdir()):
        if not entry.is_dir() or not OMXXX_RE.match(entry.name):
            continue
        json_path = entry / "03_flags" / "flag_metrics.json"
        html_path = entry / "03_flags" / "flags_report.html"
        if not json_path.is_file():
            continue
        try:
            with json_path.open() as fh:
                data = json.load(fh)
        except Exception:
            continue
        top = data.get("top_contigs", [])
        best = next((c for c in top if c.get("chosen")), top[0] if top else {})
        rel_html = html_path.relative_to(out_dir).as_posix() \
            if html_path.is_file() else ""
        rows.append({
            "sample":  entry.name,
            "verdict": data.get("verdict", "ambiguous"),
            "best_len":  best.get("length", 0),
            "best_cov":  best.get("cov", 0.0),
            "n_top":     len(top),
            "n_reasons": len(data.get("reasons", [])),
            "report":    rel_html,
        })

    if not rows:
        msg = ("<p>No per-sample flag reports found under "
               f"<code>{html_lib.escape(str(out_dir))}</code>.</p>")
        body_rows = msg
    else:
        trs = []
        for r in rows:
            color = VERDICT_COLOR.get(r["verdict"], "#888")
            link = (f'<a href="{html_lib.escape(r["report"])}">open</a>'
                    if r["report"] else "&mdash;")
            trs.append(
                '<tr>'
                f'<td><code>{html_lib.escape(r["sample"])}</code></td>'
                f'<td><span class="badge" style="background:{color}">'
                f'{html_lib.escape(r["verdict"])}</span></td>'
                f'<td class="num">{r["best_len"]:,}</td>'
                f'<td class="num">{r["best_cov"]:.1f}</td>'
                f'<td class="num">{r["n_top"]}</td>'
                f'<td class="num">{r["n_reasons"]}</td>'
                f'<td>{link}</td>'
                '</tr>'
            )
        body_rows = (
            '<table><thead><tr>'
            '<th>Sample</th><th>Verdict</th>'
            '<th class="num">Best length</th>'
            '<th class="num">Best cov</th>'
            '<th class="num"># top contigs</th>'
            '<th class="num"># reasons</th>'
            '<th>Report</th>'
            '</tr></thead><tbody>' + "".join(trs) + '</tbody></table>'
        )

    legend = (
        '<p class="legend" style="margin-top:1em">Legend: '
        + " ".join(
            f'<span style="background:{c}">{v}</span>'
            for v, c in VERDICT_COLOR.items()
        ) + '</p>'
    )

    doc = f"""<!DOCTYPE html>
<html lang="en"><head>
<meta charset="utf-8"><title>Flags index</title>
<style>{CSS}</style>
</head><body>
<h1>pipeline_phage_withAI &mdash; flags overview</h1>
<p>Root: <code>{html_lib.escape(str(out_dir))}</code></p>
{legend}
{body_rows}
<footer>Click "open" to see the detailed per-sample report.</footer>
</body></html>
"""
    Path(args.index).write_text(doc)
    print(f"[build_flags_index] wrote {args.index} ({len(rows)} samples)")
    return 0


if __name__ == "__main__":
    import sys
    sys.exit(main())
