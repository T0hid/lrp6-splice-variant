# LRP6 c.845-1G>A: run report

Generated 2026-12-02 00:48 from this run's output files.

## 1. Molecular consequence

- Variant: NM_002336.3:c.845-1G>A
- Exon 5 skipped, 132 nt, in frame: True
- Protein: **p.(Ala282_Asp325del)**  (44 residues, 2.73% of the protein)
- Residues removed: 282 to 325
- Junction residue: Gly282 (wild-type Gly326)
- Premature stop: False; NMD predicted: False

## 2. What the deletion removes

- Domain **EGF-like 1** (UniProt 282-324): 100% removed
- Disulfide bonds lost: 3 (286-297, 293-308, 310-323)
- Cysteines removed: 6
- Unpaired cysteines left behind: none
- Sequence removed: `ATNPCGIDNGGCSHLCLMSPVKPFYQCACPTGVKLLENGKTCKD`

## 3. Binding partners

| Partner | structures | resolving the block | closest approach (A) | residues within 8 A |
|---|---|---|---|---|
| AP2 | 3 | 0 | not resolved | 0 |
| AXIN_GSK3 | 2 | 0 | not resolved | 0 |
| BINDER | 8 | 3 | 19.9 | 0 |
| CACHD1 | 1 | 0 | not resolved | 0 |
| DKK | 5 | 2 | 19.9 | 0 |
| FZD | 5 | 1 | not resolved | 0 |
| KREMEN | 1 | 0 | not resolved | 0 |
| SOST | 2 | 2 | 19.1 | 0 |
| WNT | 4 | 1 | 27.1 | 0 |

Partners that appear only in structures that do not model the block could not be assessed.

## 4. The deleted block against the rest of the ectodomain

- AlphaFold pLDDT: 90.5 (all 44 block residues) against 88.3 (1307 residues)
- Burial (1 - RSA): 0.713 against 0.767
- 49 missense variants in the block, highest gnomAD AF 7.8e-05; ClinVar {'none': 41, 'VUS': 7, 'conflicting': 1}; P/LP: 0
- phyloP: 5.603 (28 positions) against 5.8 (903 positions), p = 0.83
- LRP5 identity over the module: 65.9%
- Packing: 226 heavy-atom contacts with 22 propeller residues, 736 A2 buried (21% of the module surface)

## 5. gnomAD at the variant site

- 12-12184112-C-T present in gnomAD: False
- Depth: exomes 32.0x (97% >20x), genomes 32.1x (98% >20x)
- 11 variants within 8 bp, exome AN 1,459,690 to 1,461,022
- Exon 5 pLoF in gnomAD: 5, max AF 6.6e-06

## 6. Molecular dynamics

5 and 5 replicas of 10 ns; all measures over the 262 shared residues.

| metric | wild type | deletion | HL shift (exact CI) | MWU p | SD ratio | Brown-Forsythe p |
|---|---|---|---|---|---|---|
| rmsd_mean | 1.598 ± 0.141 | 1.565 ± 0.227 | -0.057 (-0.357 to +0.279, 96.8%) | 0.841 | 1.61 | 0.316 |
| rg_mean | 17.617 ± 0.029 | 17.602 ± 0.121 | -0.000 (-0.159 to +0.151, 96.8%) | 1.000 | 4.19 | 0.053 |
| rmsf_mean | 0.869 ± 0.073 | 0.929 ± 0.168 | +0.058 (-0.161 to +0.273, 96.8%) | 0.548 | 2.29 | 0.119 |
| contact_sasa_mean | 717.101 ± 35.723 | 1376.170 ± 13.353 | +666.172 (+612.707 to +698.859, 96.8%) | 0.008 | 0.37 | 0.132 |
| native_contacts_retained | 1.000 | 1.000 | identical in every replica; no test | | | |

The deleted model is propeller 1 alone (residues 20-281), compared with propeller 1 plus the module (20-324). It does not include the new junction to PE2. Short implicit-solvent runs from the folded structure cannot exclude slower destabilisation.

## 7. ACMG/AMP classification

- Codes: **PVS1_moderate + PM2_supporting**
- Points: 3
- **Classification: Uncertain significance**
- With PM2 at moderate: 4 points, Uncertain significance

Critical-region criteria (Abou Tayoun et al. 2018):

- pathogenic or likely pathogenic non-truncating variants in the region (ClinVar): 0 (not met)
- experimental evidence of a critical role (protein-level assays): 0 (not met)
- region contacts a binding partner within 8 A in an experimental structure: 0 (not met)

Structural context, reported but not used for the call:

- removes the whole annotated EGF-like 1 domain (UniProt 282-324)
- removes 3 disulfide bonds and 6 cysteines, leaving no unpaired cysteine
- packs against propeller 1 (736 A2 buried, 22 residues contacted)
- AlphaFold pLDDT 90.5 against 88.3 for the rest of the ectodomain
- phyloP 5.603 against 5.8 for the rest of the ectodomain (p = 0.83); LRP5 identity 65.9%

## 8. Files

- `results/figures/Figure3_molecular_consequence.*` splicing, domains, disulfides, interfaces
- `results/figures/Figure4_region_evidence.*` the block against the rest of the ectodomain
- `results/figures/Figure5_acmg.*` PVS1 decision path and evidence points
- `results/figures/Figure6_structure.*` propeller 1 with and without the module
- `results/figures/Figure7_md.*` every replica, shifts with exact intervals
- `results/acmg_evidence.csv` the evidence table, including criteria considered and not applied
- `results/variant_site_gnomad.json`, `results/deletion_*.json` every number above
