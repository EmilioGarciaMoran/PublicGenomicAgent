# PGA casebook

Synthetic cases with a known answer, each told as a clinical story. Every case
is a folder in `cases/` with:

- `story.md`: the clinical story (presentation, family, why it is studied,
  what PGA should do), in English;
- `family.tsv`: the family as a clinician would describe it (see
  `docs/family_table.md`); it is also what drives the simulation;
- `case.yaml`: gene, analysis region, simulated window, HPO terms, scenario
  and the expected behaviour.

```bash
pga casebook run --workdir ~/pga_casebook            # all cases
pga casebook run 08-casq2-false-paternity --workdir ~/pga_casebook
```

For each case PGA builds the data (real GRCh38 sequence of the window, real
gnomAD v4 SNVs, a family simulated by gene dropping over the pedigree of the
table, the causal variant seeded in an ancestor and conditioned to segregate),
reviews and approves the family table, runs `pga run-family --family`, writes
the report and scores it against the known answer. `casebook.html` gathers all
cases: story, family drawing, expected and observed behaviour, and a link to
each report.

Families, histories and reads are simulated; the reference sequence and the
population allele frequencies are real. Building the cases needs network
access to UCSC and gnomAD (cached locally afterwards).
