# LRP6 c.845-1G>A: run report

Generated 2026-12-29 14:28 from this run's output files.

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
- Annotated glycosylation sites inside the block: none
- N-glycosylation motifs lost at the junction: Asn281 (NAT to NGA; annotated site, UniProt evidence ECO:0000255)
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
- phyloP, mean per residue: 5.561 (44 residues) against 5.7 (1307 residues), p = 0.88. Each residue takes the mean over the nucleotides of its codon at which a missense change is possible (dbNSFP).
- LRP5 identity over the module: 65.9%
- Packing: 226 heavy-atom contacts with 22 propeller residues, 736 A2 buried (21% of the module surface)

## 5. gnomAD at the variant site

- 12-12184112-C-T present in gnomAD: False
- Depth: exomes 32.0x (97% >20x), genomes 32.1x (98% >20x)
- 11 variants within 8 bp, exome AN 1,459,690 to 1,461,022
- Exon 5 pLoF listed in gnomAD: 5, of which 4 have an allele count above zero; max AF 6.6e-06

## 5b. ClinVar in the skipped exon

- Query `12[chr] AND 12183955:12184136[chrpos38]`, run 2026-12-14: 20 records, 16 in the exon
- In the exon: 8 missense, 0 in-frame insertions or deletions; by classification {'Uncertain significance': 9, 'Benign': 2, 'Likely benign': 2, 'Likely pathogenic': 1, 'Pathogenic': 1, 'Conflicting classifications of pathogenicity': 1}
- Pathogenic or likely pathogenic and non-truncating, in the exon: **0**
- Pathogenic or likely pathogenic and truncating, in the exon: 2 (NM_002336.3(LRP6):c.875del (p.Gly292fs); NM_002336.3(LRP6):c.874_875del (p.Gly292fs))
- Other pathogenic or likely pathogenic records at the exon's canonical splice sites: 0
- The variant's own record VCV001199176: Pathogenic (criteria provided, single submitter), 1 submitter: Center of Excellence in Precision Medicine and Digital Health (CEPMDH), Faculty of Dentistry, Chulalongkorn University
- Papers cited by submitters for records in this window (PubMed IDs): 24203697, 25741868, 26387593, 28492532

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

Sensitivity scenarios:

| PVS1 | basis | PM2 | points | classification |
|---|---|---|---|---|
| moderate | as called | supporting | 3 | Uncertain significance (the call) |
| moderate | as called | moderate | 4 | Uncertain significance |
| supporting | one step lower | supporting | 2 | Uncertain significance |
| supporting | one step lower | moderate | 3 | Uncertain significance |
| strong | if the region is taken as critical | supporting | 5 | Uncertain significance |
| strong | if the region is taken as critical | moderate | 6 | Likely pathogenic |

5 of 6 scenarios give the classification of the call; points range 2 to 6.

Critical-region criteria (Abou Tayoun et al. 2018):

- pathogenic or likely pathogenic non-truncating variants in the region (ClinVar): 0 (not met)
- experimental evidence proving a critical role of the domain: 0 (not met); experiments reported 2, with an abnormal result 2
- additional check of this study, not part of the ClinGen definition: removed residues within 8 angstroms of a binding partner in an experimental structure: 0 (not met)

Published experiments bearing on the region (inputs/region_functional_evidence.csv):

- E1: p.Tyr306His (LRP6). TCF/LEF-1 (TOPFLASH) and JNK-AP1 luciferase reporter assays in transfected HEK293T cells, with a western blot for expression. Canonical WNT reporter activity lower than wild type (P < 0.05), less inhibition of JNK-AP1 signalling, protein expression comparable with wild type. Allache et al. 2014, Hum Mol Genet 23:1687-99, doi:10.1093/hmg/ddt558. Proves a critical role of the domain: no. One missense substitution of uncertain significance, tested by over-expression in a single study. It shows that a change inside the module can lower signalling. It is not a pathogenic non-truncating variant and it does not test loss of the module, so it does not prove a critical role of the domain. Read from: full text.
- E2: beta-propeller expressed without the EGF repeat that follows it (LpR2 (Drosophila LDL receptor family)). Secretion of domain constructs from Drosophila S2 cells, with and without the chaperone Boca. The propeller alone did not mature through the secretory pathway; the propeller together with its adjacent EGF repeat did, and this depended on Boca. Culi, Springer and Mann 2004, EMBO J, doi:10.1038/sj.emboj.7600132. Proves a critical role of the domain: no. Shows for a related receptor that a YWTD beta-propeller needs the EGF repeat that follows it in order to mature. It was not tested for LRP6 propeller 1, and in the variant receptor propeller 1 is followed directly by the second propeller-EGF unit, which the experiment does not address. Read from: full text.

Structural context, reported but not used for the call:

- removes the whole annotated EGF-like 1 domain (UniProt 282-324)
- removes 3 disulfide bonds and 6 cysteines, leaving no unpaired cysteine
- packs against propeller 1 (736 A2 buried, 22 residues contacted)
- AlphaFold pLDDT 90.5 against 88.3 for the rest of the ectodomain
- phyloP 5.561 against 5.7 for the rest of the ectodomain (p = 0.88); LRP5 identity 65.9%

## 8. Files

- `results/figures/Figure3_molecular_consequence.*` splicing, domains, disulfides, interfaces
- `results/figures/Figure4_region_evidence.*` the block against the rest of the ectodomain
- `results/figures/Figure5_acmg.*` PVS1 decision path and evidence points
- `results/figures/Figure6_structure.*` the module in the E1E2 crystal structure, shown and hidden
- `results/figures/Figure7_md.*` every replica, shifts with exact intervals
- `results/acmg_evidence.csv` the evidence table, including criteria considered and not applied
- `results/deletion_conservation_per_residue.csv` phyloP for every residue of the ectodomain
- `results/variant_site_gnomad.json`, `results/deletion_*.json` every number above
