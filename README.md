# ivf-lacto-strain

Curated GitHub repository for 11 analysis scripts from the manuscript *Longitudinal strain-level metagenomics reveals reciprocal Lactobacillus dynamics and outcome-associated protein variants during IVF treatment*.

This repository focuses on the portable script set prepared for public sharing. The full local project contains additional intermediate outputs, large analysis artifacts, and manuscript materials that are intentionally not included in the GitHub upload.

## Study design

- 41 women undergoing IVF/ICSI treatment
- 183 vaginal swab samples across 6 timepoints (pre-stimulation through pregnancy test)
- Shotgun metagenomic sequencing (~45M reads/sample average)
- Untargeted LC-MS metabolomics (1,622 metabolite features)
- Outcome: 22 successful pregnancies vs 19 failures

## Repository structure

```
ivf-lacto-strain/
├── scripts_for_github/
│   ├── 00_quality_control/               # 2 QC scripts
│   ├── clinical_association_analysis/    # 3 clinical association scripts
│   ├── functional_metabolome_analysis/   # 4 functional + multi-omics scripts
│   ├── microdiversity_analysis/          # 1 species selection script
│   └── T1_SNV_panel/                     # 1 SNV panel validation script
├── README.md
├── .gitignore
└── .gitattributes
```

## Included scripts

The public upload contains 11 curated scripts:

- `scripts_for_github/00_quality_control/01_00_sample_quality_control.R`
- `scripts_for_github/00_quality_control/02_generate_suppfig_S1_QC_FINAL.R`
- `scripts_for_github/clinical_association_analysis/01_01_data_preparation.R`
- `scripts_for_github/clinical_association_analysis/02_05_drug_pressure_selection_analysis.R`
- `scripts_for_github/clinical_association_analysis/03_06_drug_cumulative_effects_analysis.R`
- `scripts_for_github/functional_metabolome_analysis/01_01_functional_gene_preprocessing.R`
- `scripts_for_github/functional_metabolome_analysis/02_02_functional_differential_analysis_LMM.R`
- `scripts_for_github/functional_metabolome_analysis/03_12_metabolome_differential_analysis.R`
- `scripts_for_github/functional_metabolome_analysis/04_18_multiomics_integration.R`
- `scripts_for_github/microdiversity_analysis/01_01_select_species_from_vmgc.py`
- `scripts_for_github/T1_SNV_panel/01_snv_panel_validation.py`

## Analysis pipeline

The analysis proceeds in layers, from community-level profiling down to single-nucleotide resolution:

1. **Quality control** — Trimmomatic adapter trimming, PhiX removal, human host DNA decontamination
2. **Species profiling** — Read mapping against the Vaginal Microbiome Gene Catalog (VMGC)
3. **Diversity analysis** — Shannon/Simpson indices, Bray-Curtis PCoA, PERMANOVA, linear mixed-effects models
4. **Community State Types** — PAM clustering, Markov transition matrices, Sankey trajectory visualization
5. **Differential abundance** — MaAsLin2 with repeated-measures design
6. **Co-occurrence networks** — SparCC correlation, Dynamic Network Biomarker (DNB) analysis
7. **Functional profiling** — HUMAnN3 MetaCyc pathway quantification (379 pathways)
8. **Multi-omics integration** — Metabolomics-metagenomics mediation analysis
9. **Microdiversity** — inStrain SNV profiling, pN/pS ratios, strain replacement detection (popANI/conANI)
10. **Strain evolution** — Temporal SNV dynamics of *L. crispatus* and *L. iners*, functional protein variant analysis
11. **Structural biology** — AlphaFold3 modeling of Inerolysin S429P and L-LDH P169L mutations
12. **Predictive modeling** — Baseline Protective Strain Score from T1 SNVs (AUC 0.889–0.945)
13. **External validation** — 18-SNV multiplex PCR panel tested on independent cohort (AUC 0.784)

## Key findings

*L. crispatus* and *L. iners* show opposing evolutionary trajectories under COS drug pressure. In women who became pregnant, *L. crispatus* maintained genomic stability while *L. iners* accumulated specific functional mutations — a "mirror evolution" pattern. The Inerolysin S429P mutation, found exclusively in the success group (11 vs 0 occurrences), disrupts cholesterol-binding hydrogen bonds and likely attenuates cytolytic virulence. These protective variants are detectable at baseline (T1), before drug exposure begins, supporting a genetic determinism model where pre-existing strain composition predicts treatment outcome.

## Tools and dependencies

**Bioinformatics:**
inStrain v1.5.3, HUMAnN3, metaSPAdes, metaFlye, dRep, eggNOG-mapper, HMMER/Pfam, SparCC, MaAsLin2, AlphaFold3

**Python:**
pandas, numpy, scipy, scikit-learn, seaborn, matplotlib, rpy2, ecopy

**R:**
ggplot2, lme4, vegan, ape, pheatmap

## Data availability

Raw sequencing data have been deposited in [database and accession to be added upon publication].

## Citation

Manuscript in preparation.

## License

This project is for academic research purposes. Please contact the authors before reuse.
