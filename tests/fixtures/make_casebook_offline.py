"""Datos sin red para el libro de casos: secuencia aleatoria y gnomAD simulado por ventana."""
import json, random, re, sys

import yaml
from pathlib import Path
cases = Path(__file__).resolve().parents[2] / "casebook" / "cases"
def make(out: Path) -> Path:
  for d in sorted(cases.iterdir()):
      spec = yaml.safe_load((d / "case.yaml").read_text())
      chrom, ws, we = re.fullmatch(r"(chr\w+):(\d+)-(\d+)", spec["window"]).groups(); ws, we = int(ws), int(we)
      _, rs, re_ = re.fullmatch(r"(chr\w+):(\d+)-(\d+)", spec["region"]).groups(); rs, re_ = int(rs), int(re_)
      rng = random.Random(1)
      seq = "".join(rng.choice("ACGT") for _ in range(we - ws + 1))
      o = out / d.name; o.mkdir(parents=True, exist_ok=True)
      (o / "seq.fa").write_text(f">{chrom}\n" + "\n".join(seq[i:i+60] for i in range(0, len(seq), 60)) + "\n")
      sw = {"A": "G", "C": "T", "G": "A", "T": "C"}; v = []
      for pos in range(ws + 200, we - 200, 151):
          ref = seq[pos - ws]; u = rng.random()
          ac = 4000 if u < 0.45 else (1 if u < 0.6 else 60)
          mid = ac // 20
          if 0.6 <= u < 0.63:                      # raro global, común en Oriente Medio (señuelo del caso 09)
              ac, mid = 40, 30
          v.append({"variant_id": f"{chrom[3:]}-{pos}-{ref}-{sw[ref]}", "pos": pos, "ref": ref, "alt": sw[ref],
                    "genome": None, "exome": {"ac": ac, "an": 20000, "populations": [{"id": "mid", "ac": mid, "an": 1000}]}})
      (o / "gnomad.json").write_text(json.dumps(v))


  return out


if __name__ == "__main__":
    make(Path(sys.argv[1]))
