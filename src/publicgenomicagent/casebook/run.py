"""Ejecuta un caso construido, genera su informe y lo puntúa frente a la verdad conocida."""
from __future__ import annotations

import json
import os
from pathlib import Path

from typer.testing import CliRunner


def run_case(built: dict, phenotype: bool = True) -> dict:
    from ..cli.main import app
    spec, work = built["spec"], built["work"]
    args = ["run-family", "--family", str(built["table"]), "--reference", str(built["ref"]),
            "--region", spec["region"], "--label", spec["gene"], "--case-id", spec["id"],
            "--max-af", str(spec.get("max_af", 0.01)), "--relatedness-sites", str(built["sites"])]
    if phenotype and spec.get("hpo"):
        args += ["--hpo", ",".join(spec["hpo"])]
    cwd = os.getcwd()
    os.chdir(work)
    try:
        r = CliRunner().invoke(app, args, env={"COLUMNS": "200"})
        log = r.output
        if r.exception and not isinstance(r.exception, SystemExit):
            import traceback
            log += "\n" + "".join(traceback.format_exception(r.exception))
        (work / "run.log").write_text(log)
        session = work / "results" / f"{spec['id']}.session.json"
        report = work / "report.html"
        if session.exists():
            CliRunner().invoke(app, ["report", str(session), "--out", str(report), "--redact-paths"])
    finally:
        os.chdir(cwd)
    err = None
    if r.exception and not isinstance(r.exception, SystemExit):
        err = f"{type(r.exception).__name__}: {str(r.exception)[:300]}"
    return {"exit_code": r.exit_code, "error": err, "session": session if session.exists() else None,
            "report": report if report.exists() else None}


def _mendelian_report(st: dict) -> dict:
    mf = next((c for c in st.get("tool_calls", []) if c["tool_name"] == "mendelian_filter" and c.get("ok")), None)
    p = (mf or {}).get("output", {}).get("report_json")
    return json.loads(Path(p).read_text()) if p and Path(p).exists() else {}


def score(spec: dict, truth: dict, ran: dict) -> dict:
    """Comprueba cada expectativa del caso. Devuelve filas expectativa / observado / ok."""
    exp = spec.get("expect", {})
    st = json.loads(Path(ran["session"]).read_text()) if ran.get("session") else {}
    calls = st.get("tool_calls", [])
    tools = [c["tool_name"] for c in calls]
    rel = next((c for c in calls if c["tool_name"] == "verify_relatedness"), None)
    rel_status = (rel or {}).get("output", {}).get("status") if rel and rel.get("ok") else (
        "failed" if rel else "not run")
    stopped = "mendelian_filter" not in tools
    rep = _mendelian_report(st)
    cands = rep.get("auto_rec_hom_candidates") or []
    pairs = rep.get("comp_het_pairs") or []
    causal = truth.get("causal")
    key = f"{causal['chrom']} {causal['pos']} {causal['ref']} {causal['alt']}" if causal else None
    found = bool(key and any(c["variant"] == key for c in cands))
    ranking = (st.get("outputs") or {}).get("prioritize_variants", {}).get("ranking", [])
    rank = next((r["rank"] for r in ranking if causal and int(r["pos"]) == causal["pos"]
                 and r["alt"] == causal["alt"]), None)
    conc = None
    pr = (st.get("outputs") or {}).get("phenotype_ranking") or {}
    if pr.get("ranking_tsv") and pr.get("data_dir"):
        try:
            from ..knowledge.disease_genes import concordance, load_disease_genes, read_lirical_tsv
            c = concordance([{"gene": spec["gene"], "model": "", "variant": ""}],
                            read_lirical_tsv(Path(pr["ranking_tsv"])), load_disease_genes(Path(pr["data_dir"])))
            b = c["candidates"][0]["best_disease"]
            conc = {"omim": b["disease_curie"], "name": b["disease_name"], "rank": b["rank"],
                    "tied_with": b["tied_with"], "of": c["n_ranked_diseases"]} if b else None
        except Exception:  # noqa: BLE001
            conc = None
    n_cands = len(cands) + len(pairs)
    rows = []

    def row(what, expected, observed, ok):
        rows.append({"check": what, "expected": expected, "observed": observed, "ok": bool(ok)})

    if "verification" in exp:
        row("Family verification", exp["verification"], rel_status,
            rel_status == exp["verification"] or (exp["verification"] == "passed" and rel_status == "warning"))
    if "stopped" in exp:
        row("Analysis stopped before variant interpretation", "yes" if exp["stopped"] else "no",
            "yes" if stopped else "no", stopped == exp["stopped"])
    if exp.get("causal_found"):
        row("Causal variant among segregating candidates", key, "found" if found else "not found", found)
    if "causal_rank_max" in exp:
        row("Rank of the causal variant", f"≤ {exp['causal_rank_max']}", rank or "—",
            rank is not None and rank <= exp["causal_rank_max"])
    if "max_candidates" in exp and not stopped:
        row("Segregating candidates reported", f"≤ {exp['max_candidates']}", n_cands,
            n_cands <= exp["max_candidates"])
    if exp.get("concordance_omim"):
        if "phenotype_ranking" not in tools:
            rows.append({"check": "Best disease of the gene by phenotype", "expected": exp["concordance_omim"],
                         "observed": "not run (phenotype ranking disabled or LIRICAL missing)", "ok": None})
        else:
            obs = (f"{conc['name']} ({conc['omim']}), rank {conc['rank']} of {conc['of']}"
                   + (f", tied with {conc['tied_with']}" if conc["tied_with"] else "")) if conc else "not available"
            row("Best disease of the gene by phenotype", exp["concordance_omim"], obs,
                bool(conc and conc["omim"] == exp["concordance_omim"]))
    if ran.get("error"):
        row("PGA ran to completion", "yes", ran["error"], False)
    judged = [r for r in rows if r["ok"] is not None]
    passed = bool(judged) and all(r["ok"] for r in judged)
    card = {"case": spec["id"], "title": spec["title"], "gene": spec["gene"],
            "inheritance": spec["inheritance"], "scenario": spec["scenario"], "tests": spec.get("tests", ""),
            "passed": passed, "checks": rows, "exit_code": ran.get("exit_code"),
            "verification": rel_status, "stopped": stopped, "candidates": n_cands, "causal": causal,
            "causal_rank": rank, "concordance": conc,
            "n_sites": truth.get("n_sites"), "n_panel_sites": truth.get("n_panel_sites")}
    return card
