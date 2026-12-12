"""Índice del libro de casos: una página autocontenida con el relato, el dibujo de la
familia, lo esperado, lo obtenido y el enlace al informe de cada caso."""
from __future__ import annotations

import html
import re
from datetime import datetime, timezone
from pathlib import Path


def md_to_html(md: str) -> str:
    """Markdown mínimo de los relatos: ## títulos, párrafos, *cursiva*, **negrita**."""
    def inline(t: str) -> str:
        t = html.escape(t)
        t = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", t)
        return re.sub(r"\*(.+?)\*", r"<em>\1</em>", t)
    out = []
    for block in re.split(r"\n\s*\n", md.strip()):
        b = block.strip()
        if b.startswith("## "):
            out.append(f"<h4>{inline(b[3:])}</h4>")
        else:
            out.append(f"<p>{inline(' '.join(b.splitlines()))}</p>")
    return "\n".join(out)


CSS = """
:root{--ink:#1b2430;--muted:#5b6675;--line:#dde2e8;--bg:#ffffff;--soft:#f5f7fa;--ok:#1a7f45;--bad:#b42318;--accent:#2f5d8a}
@media (prefers-color-scheme: dark){:root:not([data-theme="light"]){--ink:#e6e9ee;--muted:#a3adba;--line:#2e3644;--bg:#141920;--soft:#1c232d;--ok:#4cc38a;--bad:#f97066;--accent:#8ab4e0}}
:root[data-theme="dark"]{--ink:#e6e9ee;--muted:#a3adba;--line:#2e3644;--bg:#141920;--soft:#1c232d;--ok:#4cc38a;--bad:#f97066;--accent:#8ab4e0}
*{box-sizing:border-box} body{margin:0;background:var(--bg);color:var(--ink);font:16px/1.6 Georgia,'Iowan Old Style',serif}
main{max-width:920px;margin:0 auto;padding:40px 16px 80px}
h1,h2,h3,h4,th,.meta,.tag,table{font-family:system-ui,-apple-system,'Segoe UI',sans-serif}
h1{font-size:30px;margin:0 0 6px} .sub{color:var(--muted);margin:0 0 28px}
h2{font-size:22px;margin:0 0 4px} h4{font-size:13px;letter-spacing:.06em;text-transform:uppercase;color:var(--accent);margin:22px 0 4px}
.case{border-top:1px solid var(--line);padding:34px 0 10px}
.meta{color:var(--muted);font-size:13px;margin-bottom:10px}
.tag{display:inline-block;font-size:12px;font-weight:600;padding:2px 9px;border-radius:999px;margin-left:8px;vertical-align:middle}
.pass{background:color-mix(in srgb,var(--ok) 15%,transparent);color:var(--ok)}
.fail{background:color-mix(in srgb,var(--bad) 15%,transparent);color:var(--bad)}
table{width:100%;border-collapse:collapse;font-size:14px;margin:8px 0 14px}
th,td{text-align:left;padding:7px 8px;border-bottom:1px solid var(--line);vertical-align:top}
th{font-size:12px;color:var(--muted);font-weight:600}
td.ok{color:var(--ok);font-weight:600} td.bad{color:var(--bad);font-weight:600}
.drawing{background:#fff;border:1px solid var(--line);border-radius:8px;padding:8px;margin:12px 0;overflow-x:auto}
.drawing svg{max-width:100%;height:auto} a{color:var(--accent)}
.summary td:first-child{white-space:nowrap}
.note{font-size:13px;color:var(--muted)}
"""


def render_index(cards: list[dict], out: Path, stories: dict[str, str], drawings: dict[str, str],
                 reports: dict[str, str]) -> Path:
    n_pass = sum(c["passed"] for c in cards)
    rows = "".join(
        f"<tr><td><a href='#{html.escape(c['case'])}'>{html.escape(c['case'])}</a></td>"
        f"<td>{html.escape(c['title'])}</td><td>{html.escape(c['tests'])}</td>"
        f"<td class='{'ok' if c['passed'] else 'bad'}'>{'as expected' if c['passed'] else 'not as expected'}</td></tr>"
        for c in cards)
    parts = []
    for c in cards:
        checks = "".join(
            f"<tr><td>{html.escape(str(r['check']))}</td><td>{html.escape(str(r['expected']))}</td>"
            f"<td>{html.escape(str(r['observed']))}</td>"
            f"<td class='{'ok' if r['ok'] else ('note' if r['ok'] is None else 'bad')}'>"
            f"{'✓' if r['ok'] else ('–' if r['ok'] is None else '✗')}</td></tr>" for r in c["checks"])
        rep = reports.get(c["case"])
        parts.append(f"""
<section class="case" id="{html.escape(c['case'])}">
<h2>{html.escape(c['title'])}<span class="tag {'pass' if c['passed'] else 'fail'}">{'as expected' if c['passed'] else 'not as expected'}</span></h2>
<div class="meta">{html.escape(c['case'])} · gene {html.escape(c['gene'])} · {html.escape(c['inheritance'])} · tests: {html.escape(c['tests'])}</div>
{md_to_html(stories.get(c['case'], ''))}
<h4>The family</h4>
<div class="drawing">{drawings.get(c['case']) or '<p class="note">Drawing not available (R environment pga-r not installed).</p>'}</div>
<h4>What PGA did</h4>
<table><thead><tr><th>Check</th><th>Expected</th><th>Observed</th><th></th></tr></thead><tbody>{checks}</tbody></table>
<p class="note">{c['n_sites']} real gnomAD SNVs simulated in the window; {c['n_panel_sites']} common sites used to verify the family.
{f"<a href='{html.escape(rep)}'>Full PGA report</a>" if rep else "No report (the analysis produced no session)."}</p>
</section>""")
    doc = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>PGA Casebook</title>
<style>{CSS}</style></head><body><main>
<h1>PublicGenomicAgent casebook</h1>
<p class="sub">{len(cards)} synthetic cases with a known answer · {n_pass} behaved as expected ·
generated {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}. Families, histories and reads are simulated;
the reference sequence and population allele frequencies are real (GRCh38, gnomAD v4).</p>
<table class="summary"><thead><tr><th>Case</th><th>Story</th><th>What it tests</th><th>Result</th></tr></thead>
<tbody>{rows}</tbody></table>
{''.join(parts)}
</main></body></html>"""
    out = Path(out)
    out.write_text(doc, encoding="utf-8")
    return out
