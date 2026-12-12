"""Libro de casos sin red: cada caso se comporta como dice su verdad conocida."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest
from typer.testing import CliRunner

from publicgenomicagent.env.micromamba import bin_path

sys.path.insert(0, str(Path(__file__).parents[1] / "fixtures"))
pytest.importorskip("pysam")
pytestmark = pytest.mark.integration
ROOT = Path(__file__).parents[2]


def test_casebook_offline_all_cases_as_expected(tmp_path, monkeypatch):
    if not bin_path("pga-hts", "bcftools").exists():
        pytest.skip("pga-hts no disponible")
    import publicgenomicagent.knowledge.gnomad as gn
    from make_casebook_offline import make
    from publicgenomicagent.cli.main import app
    monkeypatch.setattr(gn, "AF_CACHE", tmp_path / "gnomad_cache")
    off = make(tmp_path / "off")
    r = CliRunner().invoke(app, ["casebook", "run", "--cases-dir", str(ROOT / "casebook" / "cases"),
                                 "--workdir", str(tmp_path / "w"), "--offline-data", str(off),
                                 "--no-phenotype"], env={"COLUMNS": "200"})
    assert r.exit_code == 0, r.output
    cards = {p.parent.name: json.loads(p.read_text()) for p in (tmp_path / "w").glob("*/scorecard.json")}
    assert set(cards) == {"01-nphp1-nephronophthisis", "02-kcnq1-jervell-lange-nielsen",
                          "08-casq2-false-paternity", "09-ldlrap1-middle-eastern-common",
                          "10-slc26a4-phenotype-mismatch", "11-lmna-negative-control"}
    assert all(c["passed"] for c in cards.values()), {k: c["checks"] for k, c in cards.items()}
    assert cards["01-nphp1-nephronophthisis"]["causal_rank"] == 1
    assert cards["08-casq2-false-paternity"]["stopped"] is True
    assert cards["11-lmna-negative-control"]["candidates"] == 0
    idx = (tmp_path / "w" / "casebook.html").read_text()
    assert cards["09-ldlrap1-middle-eastern-common"]["candidates"] == 1      # el señuelo fuera
    assert "6 behaved as expected" in idx and "What it tests" in idx and "Presentation" not in idx.split("<main>")[0]
