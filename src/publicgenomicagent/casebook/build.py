"""Construye los datos de un caso del libro de casos.

Cada caso (casebook/cases/NN-nombre/) tiene `case.yaml`, `family.tsv` (la tabla
clínica, que también guía la simulación) y `story.md`. Este módulo genera, en
un directorio de trabajo:

- la referencia GRCh38 real de la ventana (resto en N, coordenadas reales);
- los SNV reales de gnomAD v4 en la ventana, con REF comprobado;
- los haplotipos de la familia por *gene dropping* sobre el pedigrí de la tabla,
  con recombinación, y la variante causal sembrada en un antepasado y
  condicionada a segregar como en la tabla (escenarios recesivos);
- un BAM por individuo secuenciado, el panel de sitios para la verificación
  familiar, la tabla con rutas absolutas ya revisada y aprobada, y truth.json.

Escenarios: recessive_hom (variante homocigota en afectados), negative (sin
variante causal), false_paternity (como recessive_hom, pero el BAM de `swap`
procede de un hombre no emparentado).
"""
from __future__ import annotations

import importlib.util
import json
import random
import re
import shutil
from pathlib import Path

import yaml

from ..tools import family_table as ftm
from ..tools.family_table import FamilyTable, load_family_table

ROOT = Path(__file__).resolve().parents[3]
_E2 = ROOT / "scripts" / "make_e2_case.py"
PANEL_MIN_AF = 0.05            # sitios para la verificación familiar
GRCH38_LEN = {"chr1": 248_956_422, "chr2": 242_193_529, "chr7": 159_345_973,
              "chr11": 135_086_622, "chr22": 50_818_468}
MIN_PANEL_SITES = 250


def _e2():
    spec = importlib.util.spec_from_file_location("make_e2_case", _E2)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def parse_region(r: str) -> tuple[str, int, int]:
    m = re.fullmatch(r"(chr[\w]+):(\d+)-(\d+)", r.replace(",", "").strip())
    if not m:
        raise ValueError(f"región no válida: {r}")
    return m.group(1), int(m.group(2)), int(m.group(3))


def load_case(case_dir: Path) -> dict:
    case_dir = Path(case_dir)
    spec = yaml.safe_load((case_dir / "case.yaml").read_text())
    spec["dir"] = case_dir
    spec.setdefault("expect", {})
    return spec


def _af(fr: dict) -> float:
    return max(fr.get("af") or 0, fr.get("af_mid") or 0)


def _gene_drop(ft: FamilyTable, n_sites: int, founder_hap, rng: random.Random, recomb: float):
    parents = {i.sample: (i.father, i.mother) for i in ft.individuals}
    haps: dict[str, list[list[int]]] = {}

    def gamete(par):
        h, out = rng.randrange(2), []
        for k in range(n_sites):
            if k and rng.random() < recomb:
                h = 1 - h
            out.append(par[h][k])
        return out

    def get(s):
        if s not in haps:
            f, m = parents[s]
            haps[s] = [founder_hap(s, 0), founder_hap(s, 1)] if f is None else [gamete(get(f)), gamete(get(m))]
        return haps[s]

    for s in parents:
        get(s)
    return haps


def simulate_family(ft: FamilyTable, sites, seed_idx: int | None, rng: random.Random,
                    recomb: float = 0.02, max_tries: int = 20000, decoy_idx: int | None = None):
    """Haplotipos por individuo. Con variante causal, se condiciona a la segregación recesiva:
    afectados homocigotos, sanos no homocigotos."""
    founders = [i.sample for i in ft.individuals if not i.father and not i.mother]
    shared = [f for f in founders if f.startswith("FOUNDER")] or founders
    by = {i.sample: i for i in ft.individuals}
    for _ in range(max_tries):
        carrier = rng.choice(shared) if seed_idx is not None else None
        carrier_hap = rng.randrange(2)
        bg = {f: [[int(rng.random() < _af(fr)) for *_, fr in sites] for _ in range(2)] for f in founders}
        if seed_idx is not None:
            for f in founders:
                for h in range(2):
                    bg[f][h][seed_idx] = int(f == carrier and h == carrier_hap)
        haps = _gene_drop(ft, len(sites), lambda s, h: list(bg[s][h]), rng, recomb)
        if seed_idx is None:
            return haps
        gt = {s: haps[s][0][seed_idx] + haps[s][1][seed_idx] for s in haps}
        ok = all(gt[s] == 2 for s, i in by.items() if i.phenotype_known and i.affected) and \
            all(gt[s] < 2 for s, i in by.items() if i.phenotype_known and not i.affected)
        if ok:
            if decoy_idx is not None:                 # el señuelo segrega exactamente igual
                for s in haps:
                    for h in range(2):
                        haps[s][h][decoy_idx] = haps[s][h][seed_idx]
            return haps
    raise RuntimeError("no se logró una transmisión que segregue como en la tabla")


def write_bams(work: Path, chrom: str, length: int, seq: str, start: int, sites, haps,
               samples: list[str], depth: int, rng: random.Random) -> dict[str, Path]:
    """Lecturas de 100 pb alrededor de cada sitio; cada lectura sale de un haplotipo y lleva
    sus alelos en todos los sitios que cubre."""
    import bisect
    import pysam
    positions = [p for p, *_ in sites]
    out = {}
    for s in samples:
        hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": chrom, "LN": length}],
               "RG": [{"ID": "rg", "SM": s}]}
        reads, n = [], 0
        for p, *_ in sites:
            for _ in range(depth):
                rs = min(max(start, p - rng.randint(0, 99)), start + len(seq) - 100)
                r = list(seq[rs - start: rs - start + 100])
                h = haps[s][rng.randrange(2)]
                lo, hi = bisect.bisect_left(positions, rs), bisect.bisect_right(positions, rs + 99)
                for j in range(lo, hi):
                    if h[j]:
                        r[positions[j] - rs] = sites[j][2]
                a = pysam.AlignedSegment()
                a.query_name = f"{s}_{n}"; n += 1
                a.query_sequence = "".join(r)
                a.flag = 0; a.reference_id = 0; a.reference_start = rs - 1
                a.mapping_quality = 60; a.cigar = [(0, 100)]
                a.query_qualities = pysam.qualitystring_to_array("I" * 100)
                a.set_tag("RG", "rg")
                reads.append(a)
        reads.sort(key=lambda x: x.reference_start)
        path = work / "bams" / f"{s}.bam"
        path.parent.mkdir(parents=True, exist_ok=True)
        with pysam.AlignmentFile(str(path), "wb", header=hdr) as o:
            for a in reads:
                o.write(a)
        pysam.index(str(path))
        out[s] = path
    return out


def build_case(case_dir: Path, workdir: Path, seq_fasta: Path | None = None,
               gnomad_json: Path | None = None, depth: int = 30, min_site_af: float = 0.005,
               log=print) -> dict:
    spec = load_case(case_dir)
    e2 = _e2()
    work = Path(workdir).expanduser().resolve()
    work.mkdir(parents=True, exist_ok=True)
    rng = random.Random(spec.get("seed", 7))
    chrom, ws, we = parse_region(spec["window"])
    _, rs, re_ = parse_region(spec["region"])
    length = GRCH38_LEN.get(chrom) or e2.GRCH38_LEN.get(chrom)
    if length is None:
        raise ValueError(f"longitud GRCh38 de {chrom} no registrada")

    log(f"[{spec['id']}] secuencia GRCh38 {chrom}:{ws}-{we}")
    from ..knowledge import gnomad as gn
    from ..knowledge.reference import fetch_sequence
    seq = e2.read_slice(seq_fasta or fetch_sequence(chrom, ws, we))
    if len(seq) != we - ws + 1:
        raise ValueError(f"secuencia de {len(seq)} pb para una ventana de {we - ws + 1}")
    ref = e2.build_reference(work, chrom, ws, seq, length)

    log(f"[{spec['id']}] gnomAD v4 y comprobación de REF")
    if gnomad_json:
        variants = json.loads(Path(gnomad_json).read_text())
        gn.AF_CACHE.mkdir(parents=True, exist_ok=True)
        c = chrom.removeprefix("chr")
        for (lo, hi) in ((ws, we), (rs, re_)):        # mismos trozos que fetch_region_af
            for a in range(lo, hi + 1, gn.MAX_WINDOW):
                b = min(hi, a + gn.MAX_WINDOW - 1)
                (gn.AF_CACHE / f"{c}_{a}_{b}.json").write_text(json.dumps(
                    [v for v in variants if a <= int(v["pos"]) <= b]))
    else:
        variants = gn.fetch_region_af(chrom, ws, we)
    snvs, mism = e2.snvs_matching_reference(variants, seq, ws)
    if mism > max(5, 0.01 * (len(snvs) + mism)):
        raise ValueError(f"{mism} REF discordantes con gnomAD: referencia o coordenadas incorrectas")
    inner = lambda p: ws + 150 < p < we - 150  # noqa: E731
    chosen = {x[0]: x for x in snvs if _af(x[3]) >= min_site_af and inner(x[0])}
    seeded = None
    if spec["scenario"] in ("recessive_hom", "false_paternity"):
        rare = [x for x in snvs if 0 < (x[3]["af"] or 0) < 1e-4 and (x[3]["af_mid"] or 0) < 1e-3
                and rs + 150 < x[0] < re_ - 150]
        if not rare:
            raise ValueError("no hay SNV raras de gnomAD en la región de análisis para sembrar")
        seeded = rare[rng.randrange(len(rare))]
        chosen[seeded[0]] = seeded
    decoy = None
    if spec.get("decoy") == "mid_common":
        pool = [x for x in snvs if (x[3]["af"] or 0) <= 0.005 and (x[3]["af_mid"] or 0) > 0.015
                and x[3].get("an_mid") and rs + 150 < x[0] < re_ - 150 and x[0] != seeded[0]]
        if not pool:
            raise ValueError("no hay en gnomAD una SNV rara global y común en Oriente Medio "
                             "en la región de análisis (necesaria para el señuelo)")
        decoy = pool[rng.randrange(len(pool))]
        chosen[decoy[0]] = decoy
    sites = [chosen[p] for p in sorted(chosen)]
    seed_idx = sorted(chosen).index(seeded[0]) if seeded else None
    decoy_idx = sorted(chosen).index(decoy[0]) if decoy else None
    panel = [x for x in sites if _af(x[3]) >= PANEL_MIN_AF and x is not seeded and x is not decoy]
    if len(panel) < MIN_PANEL_SITES:
        log(f"[{spec['id']}] aviso: solo {len(panel)} sitios comunes para la verificación familiar")

    ft = load_family_table(Path(case_dir) / "family.tsv")
    if not ft.ok:
        raise ValueError("tabla familiar del caso con errores: " + "; ".join(ft.issues))
    samples = sorted(ft.bams)
    log(f"[{spec['id']}] familia: {len(ft.individuals)} en el pedigrí, {len(samples)} secuenciados; "
        f"{len(sites)} SNV reales" + (f"; sembrada {chrom}:{seeded[0]} {seeded[1]}>{seeded[2]}" if seeded else ""))
    haps = simulate_family(ft, sites, seed_idx, rng, decoy_idx=decoy_idx)
    swap = spec.get("swap")
    if swap:                                           # muestra de un hombre no emparentado
        haps[swap] = [[int(rng.random() < _af(fr)) for *_, fr in sites] for _ in range(2)]
        if seed_idx is not None:
            haps[swap][0][seed_idx] = haps[swap][1][seed_idx] = 0
    bams = write_bams(work, chrom, length, seq, ws, sites, haps, samples, depth, rng)

    sites_tsv = work / "relatedness_sites.tsv"
    sites_tsv.write_text("".join(f"{chrom}\t{p}\t{r}\t{a}\n" for p, r, a, _ in panel))
    table = work / "family.tsv"
    text = (Path(case_dir) / "family.tsv").read_text()
    for s in samples:
        text = re.sub(rf"(?m)^({re.escape(s)}\t[^\n]*?\t){re.escape(ft.bams[s].name)}\t",
                      rf"\g<1>{bams[s]}\t", text)
    table.write_text(text)
    shutil.copy(Path(case_dir) / "story.md", work / "story.md")
    ftm.record_review(table, drawing=False)
    ftm.approve(table, by="casebook builder (synthetic case)")
    truth = {"case": spec["id"], "scenario": spec["scenario"], "gene": spec["gene"],
             "region": spec["region"], "window": spec["window"], "n_sites": len(sites),
             "n_panel_sites": len(panel), "swap": swap,
             "causal": ({"chrom": chrom, "pos": seeded[0], "ref": seeded[1], "alt": seeded[2],
                         "gnomad_af": seeded[3]["af"], "gnomad_af_mid": seeded[3]["af_mid"],
                         "genotypes": {s: haps[s][0][seed_idx] + haps[s][1][seed_idx] for s in samples}}
                        if seeded else None),
             "decoy": ({"chrom": chrom, "pos": decoy[0], "ref": decoy[1], "alt": decoy[2],
                        "gnomad_af": decoy[3]["af"], "gnomad_af_mid": decoy[3]["af_mid"]} if decoy else None)}
    (work / "truth.json").write_text(json.dumps(truth, indent=1))
    return {"spec": spec, "work": work, "ref": ref, "table": table, "sites": sites_tsv,
            "truth": truth, "bams": bams}
