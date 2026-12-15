# LRP6 c.845-1G>A

Code and outputs for the paper "In-frame skipping of LRP6 exon 5 removes the first EGF-like module: reclassification of a canonical splice-acceptor variant in non-syndromic tooth agenesis".

## Install

```shell
conda env create -f environment.yml
conda activate lrp6
```

or `pip install -r requirements.txt`. The molecular dynamics (MD) stage needs OpenMM, PDBFixer and MDTraj and runs best on a GPU.

## Run

```shell
python run_all.py                  # all stages
python run_all.py --skip-download  # reuse downloaded data
python run_all.py --stage acmg     # one stage
python -m pytest                   # tests against published_run/
```

Settings are in `config.yaml`.

| Stage | Output |
|---|---|
| `download` | UniProt, AlphaFold DB, PDB, ClinVar, gnomAD v4 and dbNSFP data in `data/raw/` |
| `variants`, `features` | missense variant table and per-residue features in `data/processed/` |
| `deletion` | splice consequence, removed features, binding-partner distances, region profile, MD models |
| `site` | gnomAD presence, depth and exon 5 loss-of-function variants at the variant site |
| `clinvar_region` | every ClinVar record in exon 5 and at its splice sites, of any type, with submitters and the papers they cite |
| `md`, `mdstats` | MD of propeller 1 with and without the module; shifts with exact intervals |
| `acmg` | ACMG/AMP evidence table, classification and every sensitivity scenario |
| `figures`, `report` | Figures 3 to 7 and `RUN_REPORT.md` |

## Results

The outputs used in the paper are in `published_run/`.

- Skipping exon 5 removes 132 nucleotides in frame. The predicted protein, p.(Ala282_Asp325del), lacks the complete EGF-like 1 module and its three disulfide bonds (2.73% of the protein).
- The variant is absent from gnomAD v4; mean depth at the site is 32x in exomes and genomes.
- No removed residue lies within 8 Å of any assessable binding partner. The nearest is sclerostin, at 19.1 Å.
- In 10 ns simulations, propeller 1 keeps its fold without the module (RMSD shift -0.06 Å, 96.8% CI -0.36 to +0.28).
- ClinVar (queried 14 December 2026) holds no pathogenic or likely pathogenic non-truncating variant in exon 5. Its only pathogenic record at the exon's splice sites is the single-submitter record of this variant.
- Two published experiments bear on the module and are listed in `inputs/region_functional_evidence.csv`, each with the judgement of whether it proves a critical role and the reason. Neither is judged to.
- ACMG/AMP: PVS1 at moderate strength and PM2 at supporting strength, 3 points, uncertain significance. Five of six sensitivity scenarios give the same classification (2 to 5 points); PVS1 at strong with PM2 at moderate gives 6 points, likely pathogenic.

`python run_all.py --stage figures --figure 5` redraws Figure 5 from the classification outputs alone.

Figure 6 is drawn with PyMOL when a `pymol` program is on the PATH, for example after `conda install -c conda-forge pymol-open-source`. Without it the code makes a simpler backbone drawing. The figure in the paper was made with PyMOL 3.1.0.

## Licence

MIT. To cite, see `CITATION.cff`.
