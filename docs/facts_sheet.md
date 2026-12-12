# PublicGenomicAgent — verified facts

Every figure below was measured on the date given, with the command next
to it, so anyone can reproduce it. Re-run the commands on the day this
sheet is shared and update the dates and numbers.

## What it does

Local workflow for families with rare Mendelian disease, aimed at
consanguineous populations. Input: confirmed PED, one BAM per sequenced
individual (panel or exome), optional HPO terms. Order: per-sample QC
gate → family verification → joint calling → rare-variant filter →
segregation (recessive homozygous, compound heterozygous with phase) →
prioritisation → self-contained HTML report. Research use only.

## Measured results

| Claim | Value | Date | How to reproduce |
|---|---|---|---|
| Unit tests in a clean environment (as GitHub CI) | 257 passed, 5 skipped | 2026-11-10 | `pytest tests/unit -q` |
| Unit + integration tests on the author's laptop | 319 passed, 1 skipped, 1 expected failure (documented `graph_genotype` bias) | 2026-11-18 | `pytest tests -q` |
| Family verification, true trio (GIAB HG002/3/4 exomes, chr21–22) | never fails; 98.6 % passed, 1.4 % warning at 200 sites; 100 % passed at ≥ 500 | 2026-10-31 | `scripts/calibrate_relatedness_giab.py`; [`relatedness_calibration.md`](relatedness_calibration.md) |
| Family verification, false father (HG005 declared father of HG002) | never passes; 100 % failed at ≥ 150 sites | 2026-10-31 | same |
| Below ~200 informative sites | "not verifiable", never "passed" | 2026-10-31 | same |
| E2 synthetic family on real GRCh38 (CYP2D6) | 8,743 gnomAD SNVs with matching REF, 0 discordant | 2026-11-08 | `scripts/make_e2_case.py --workdir DIR` |
| E2 rare-variant filter (`--max-af 0.01`) | 28 common variants removed | 2026-11-08 | same |
| E2 result | 1 recessive candidate, the seeded one (chr22:42129004 C>A, gnomAD AF 6.9e-7), ranked 1 | 2026-11-08 | same |
| Local pangenome vs linear, divergent haplotype (~4 % / ~8 %), 10 seeds | linear called 6/10 (1/10 at MAPQ ≥ 20) / 0/10; local pangenome 10/10 / 10/10; no difference at 1–2 % | 2026-11-10 | `scripts/benchmark_local_pangenome.py --sweep`; [`benchmark_local_pangenome.md`](benchmark_local_pangenome.md) |
| Local pangenome vs linear, segmental duplication, 10 seeds | neither calls the variant reliably (≤ 1/10, never at MAPQ ≥ 20) | 2026-11-10 | same |
| LIRICAL 2.4.1, phenotype only: 3 HPO terms of nephronophthisis (HP:0000090, HP:0000083, HP:0001903) | top 10 of 8,525 diseases are renal ciliopathies; Nephronophthisis 1 (NPHP1) at rank 7, tied with the first 8 (same likelihood ratio) | 2026-11-11 | `pga tool phenotype-ranking --hpo HP:0000090,HP:0000083,HP:0001903 --out DIR` |
| E2 on NPHP1 (real GRCh38 window chr2:110,150,000–110,160,000) with HPO terms of nephronophthisis | 1 segregating candidate, the seeded one (chr2:110153591 C>T: homozygous in both affected, heterozygous in parents and unaffected sibling); next to it, LIRICAL places Nephronophthisis 1 (OMIM:256100) at rank 7 of 8,525, tied with 7 | 2026-11-17 | `scripts/make_e2_case.py --chrom chr2 --start 110150000 --end 110160000 --label NPHP1 --hpo HP:0000090,HP:0000083,HP:0001903` |
| Casebook, 6 synthetic cases on real GRCh38 windows with real gnomAD v4 SNVs, LIRICAL and HPO gene–disease links | 6/6 as expected. 01 NPHP1: seeded variant the only candidate, rank 1; Nephronophthisis 1 rank 7 of 8,525 by phenotype (tied with 7). 02 KCNQ1: causal variant rank 1 among 11 linked candidates in the autozygous block; Jervell and Lange-Nielsen syndrome 1 rank 1 of 8,525. 08 CASQ2: declared father failed verification, analysis stopped. 09 LDLRAP1: a real gnomAD SNV rare globally (AF 6.1e-4) but 2% in the Middle East, segregating like the causal one, removed by the Middle Eastern frequency; causal rank 1. 10 SLC26A4: segregating variant found, its best disease (Pendred) rank 67 by phenotype, and the top diseases point to KCNQ1/KCNE1 without candidates. 11 LMNA: 0 candidates | 2026-12-12 | `pga knowledge fetch-hpo-genes; pga casebook run --workdir DIR` |
| Report opens without network | 0 external requests, 0 JavaScript errors in Chromium with all network blocked | 2026-11-08 | `pytest tests/integration/test_report_viewer.py` |

## Network and data

- The only step that uses the network is the gnomAD frequency lookup
  (`--max-af`). It sends region coordinates, not genotypes or reads, to
  the public gnomAD API and caches the answers locally.
- A report generated with reads contains individual genomic data.
  `--no-reads` leaves them out; `--redact-paths` replaces local file
  paths with file names.
- The embedded viewer is JBrowse 2 (Apache-2.0), compiled once and stored
  in the repository with its SHA-256.

## What has not been shown

- No real patient family has been analysed.
- Disease ranking uses the phenotype only (LIRICAL's genotype-aware mode, which needs the Exomiser database, is not wired). The report shows it next to the family's segregating candidates by gene; the two are not combined into one score.
- Family verification was calibrated on chromosomes 21–22 of GRCh37
  exomes with a 1000 Genomes site panel. No false mother was tested, and
  the power against a non-parent of the same population is calculated,
  not measured. A panel with Middle Eastern frequencies has not been built.
- Tested on gene panels and single regions. Exome-wide runs with many
  regions and autozygosity mapping are not done yet.
- The local-pangenome benchmark is synthetic (reference, reads and a
  cohort VCF that contains exactly the sample's alleles). It has not been
  tested on real data or on structural variants.
- E2 is a simulated family on real reference sequence and real
  population frequencies. It shows that the steps work together; it is
  not a clinical validation.
