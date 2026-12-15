# Changes

## 14 December 2026, evidence table

- `inputs/region_functional_evidence.csv`, row E2 (Culi et al. 2004): `read_from` is now
  `full text`. The paper was read in full and the row needed no other change. Stages `acmg`
  and `report` were re-run; the classification and every number are unchanged.

## 14 December 2026

The classification now reads the published functional evidence on the removed module from a
table (p.Tyr306His, Allache et al. 2014, doi:10.1093/hmg/ddt558; Culi et al. 2004).

- `inputs/region_functional_evidence.csv` (new): published experiments that bear on the module,
  each with the judgement of whether it proves a critical role, the reason, and what was read.
- `lrp6vs/acmg.py`: the experimental-evidence criterion is read from that table. Every study is
  reported whatever the judgement. All six sensitivity scenarios (PVS1 moderate, one step lower,
  or strong if the module is taken as critical; PM2 supporting or moderate) are written to
  `acmg_classification.json`. Before, one scenario was computed inside the figure code and one
  was in no output.
- `lrp6vs/clinvar_region.py` (new stage `clinvar_region`): every ClinVar record in the skipped
  exon and at its splice sites, of any type. The missense table could not show the absence of
  pathogenic in-frame insertions or deletions.
- `lrp6vs/site.py`: records the exon bounds and how many of the listed loss-of-function variants
  have an allele count above zero (4 of 5).
- `lrp6vs/figures_paper.py`: Figure 5 reads its numbers and scenarios from the outputs; the
  earlier assessment it draws is an input in `config.yaml`. `--figure 5` redraws it alone.
- `lrp6vs/figure6_struct.py`: the inset text and the contacts drawn come from the packing computed
  on the crystal structure (241 contacts, 756 Å²; the old picture printed the AlphaFold values,
  226 and 736 Å²). Figure 6 was re-rendered with PyMOL 3.1.0 (open source, conda-forge) by
  `python run_all.py --stage figures --figure 6`. The lines of the legend panel are spaced a
  little wider, because the names and the text under them touched.
- `published_run/figures/Figure6_structure.*`: now the PyMOL render used in the paper. The
  saved run held the simpler backbone drawing that the code makes when PyMOL is not installed.
- `published_run/`: outputs of the stages re-run (`site`, `clinvar_region`, `acmg`, `report`,
  Figure 5). `deletion_module_packing_experimental.json`, `deletion_junction_geometry.json` and
  the full `deletion_summary.json` were missing from the saved run and are now included.
- `tests/`: 11 new tests, 58 in all.

Not re-run: the molecular dynamics stage. Its saved outputs are unchanged.

Reproduction check, same day: the code was re-run from fresh downloads for every stage except
molecular dynamics, and every saved value was reproduced exactly.
