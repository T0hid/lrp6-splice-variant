# LRP6 c.845-1G>A

Code and outputs for the paper "An LRP6 splice-acceptor variant causes in-frame loss of the first EGF-like module in non-syndromic oligodontia".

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
| `md`, `mdstats` | MD of propeller 1 with and without the module; shifts with exact intervals |
| `acmg` | ACMG/AMP evidence table and classification |
| `figures`, `report` | Figures 3 to 7 and `RUN_REPORT.md` |

## Results

The outputs used in the paper are in `published_run/`.

- Skipping exon 5 removes 132 nucleotides in frame. The predicted protein, p.(Ala282_Asp325del), lacks the complete EGF-like 1 module and its three disulfide bonds (2.73% of the protein).
- The variant is absent from gnomAD v4; mean depth at the site is 32x in exomes and genomes.
- No removed residue lies within 8 Å of any assessable binding partner. The nearest is sclerostin, at 19.1 Å.
- In 10 ns simulations, propeller 1 keeps its fold without the module (RMSD shift -0.06 Å, 96.8% CI -0.36 to +0.28).
- ACMG/AMP: PVS1 at moderate strength and PM2 at supporting strength, 3 points, uncertain significance.

## Licence

MIT. To cite, see `CITATION.cff`.
