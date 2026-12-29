# Changes

## 30 December 2026, distance between the residues that the deletion joins

- `lrp6vs/junction.py`: every chain is aligned to UniProt O75581 before residues 281 and 326 are
  read. Before, the residue numbers of the PDB file were used as they stand, which measured the
  wrong residues in 4DG6 and 5GJE (numbered from the start of the construct, 19 lower) and took
  chain B of 8CTG, which is WNT8. The result is now 8 chains in 6 entries, median 34.2 Å, range
  33.9 to 35.0 Å (before: 9 chains, median 34.1 Å, range 22.8 to 35.0 Å).
- `lrp6vs/deletion_md.py`: `supplementary_md_per_replica.csv` (new) holds the per-replica values
  rounded to two decimals, without the run time.
- `lrp6vs/acmg.py`: the 8 angstrom contact check is labelled as an additional check of this study,
  because it is not part of the ClinGen definition of a critical region. No point or class changed.
- `lrp6vs/figures_paper.py`, `lrp6vs/figure6_struct.py`: the summary text printed inside Figures 5
  and 6 is removed, and the colour key of Figure 6 no longer gives the number of contacts.
- Stages re-run: `deletion`, `mdstats`, `acmg`, `figures` (5 and 6) and `report`. A fresh download
  gave the same `deletion` outputs except the distance above and phyloP, where dbNSFP now returns
  fewer records at 7 residues outside the module; the rounded values are the same (5.56 and 5.70,
  p = 0.88) and the saved phyloP outputs are kept.
- `tests/`: 3 new tests.

## 15 December 2026, paper title

- `README.md`, `CITATION.cff`: the paper's new title, "Splice variant interpretation in LRP6-associated tooth agenesis". No code or output changed.

## 15 December 2026, wording of the evidence table

- `lrp6vs/acmg.py`: three reasons in `acmg_evidence.csv` (Supplementary Table S1) are reworded.
  PP4 now gives the ClinGen reason (Biesecker et al. 2024): PP4 depends on co-segregation and on
  the share of cases the gene explains. BS4 says that no affected relative other than the
  proband is known. The critical-region row no longer points to a file of this repository.
  "8 A" is written "8 angstroms". Stages `acmg` and `report` were re-run; no number and no
  classification changed.

## 15 December 2026, conservation and figures

- `lrp6vs/features_2d.py`, `lrp6vs/deletion.py`: phyloP is read for every residue of the
  ectodomain. dbNSFP lists every possible missense change with the phyloP score of its
  nucleotide; each nucleotide is counted once and a residue takes the mean over the nucleotides
  of its codon at which a missense change is possible. Before, a residue was scored only if a
  missense variant had been observed at it (28 of the 44 block residues and 903 of the 1,307
  comparator residues), which left out five of the six cysteines of the module. The comparison
  is now 5.561 against 5.700, p = 0.88 (before 5.603 against 5.800, p = 0.83).
- `published_run/deletion_conservation_per_residue.csv` (new): the score of every residue.
- `lrp6vs/figures_paper.py`: Figure 4 redrawn. Panel f shows the new values, and the y axis of
  panel e reads "contacted residues".
- `lrp6vs/figure6_struct.py`: panel b is titled "Wild type with EGF-like 1 hidden", because it
  shows the wild-type structure with the module not drawn. The blue part is labelled "PE2 and
  flanking residues" (326 to 630; PE2 itself is 328 to 628 in UniProt).
- Stages re-run: `deletion`, `acmg`, `figures` (4 and 6) and `report`. The classification is
  unchanged; `acmg_classification.json` differs only in the phyloP numbers of the structural
  context line.
- `tests/`: 2 new tests, 60 in all.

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
