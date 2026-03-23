# WES + RNA-seq Integrated Mutation Analysis for LPL/WM

A complete bioinformatics pipeline integrating Whole Exome Sequencing (WES) with pre- and post-treatment bulk RNA-seq data from lymphoplasmacytic lymphoma (LPL) / Waldenstrom macroglobulinemia (WM) patients who received a personalized DNA vaccine.

![Integrated Oncoplot](figures/WES+RNAseq_V3.png)

## Overview

This pipeline processes 8 WES samples and 18 RNA-seq samples (6 patients x 3 timepoints: pre-treatment, post-treatment, immune/normal) through somatic variant calling, gene expression quantification, variant-expression integration, functional annotation, gene fusion detection, and publication-quality visualization.

## Pipeline Architecture

```
Step 1: WES Variant Calling     BWA-MEM2 -> GATK Mutect2 -> somatic.filtered.vcf.gz
Step 2: RNA-seq Alignment       STAR 2-pass -> featureCounts -> gene_counts.txt
Step 3: WES + RNA Integration   pysam pileup -> variant_expression.tsv
Step 4: Variant Annotation      GENCODE GTF + pysam -> annotated.maf
Step 5: Visualization           matplotlib -> oncoplots, fusion diagrams
```

## Repository Structure

```
wes-rnaseq-integration/
├── pipeline/                    # Core Modal pipeline scripts
│   ├── run_wes_pipeline.py      # BWA-MEM2 + GATK Mutect2 + CNVkit
│   ├── run_cnv_report.py        # CNV analysis + BAF extraction
│   ├── run_rnaseq_pipeline.py   # STAR alignment + featureCounts + OptiType
│   ├── run_prepost_integration.py  # WES + RNA-seq integration
│   ├── run_immune_alignment.py  # Immune sample alignment + diagram generation
│   ├── run_fusion_calling.py    # Arriba gene fusion detection
│   └── setup_references.py     # Reference genome setup
│
├── analysis/                    # Downstream analysis scripts
│   ├── analyze_cohort_cnv.py    # Cohort-level CNV analysis
│   ├── compare_response_groups.py  # SD vs PD differential analysis
│   ├── generate_patient_analysis_pdf.py  # Per-patient CNV reports
│   ├── plot_exome_cnv_heatmap.py    # Genome-wide CNV heatmap
│   └── plot_exome_cnv_heatmap_v2.py # CNV heatmap split by response
│
├── visualization/               # Figure generation scripts
│   ├── run_oncoplot.py          # Variant annotation + oncoplots (Fig 12a/b)
│   ├── run_oncoplot_combined.py # Combined 3-panel oncoplot
│   ├── run_fusion_diagrams_all.py  # Fusion coverage diagrams (Fig 3b style)
│   └── run_all_patients_v5.py   # Per-patient fusion diagram sheets
│
├── figures/                     # Output figures
│   └── WES+RNAseq_V3.png       # Final integrated oncoplot
│
└── README.md
```

## Key Results

### Variant Expression Validation
| Patient | WES Variants | Pre-RNA Expressed | Post-RNA Expressed |
|---------|-------------|-------------------|-------------------|
| Patient 1 | 691 | 457 (66%) | 461 (67%) |
| Patient 2 | 124 | 48 (39%) | 49 (40%) |
| Patient 3 | 3,227 | 1,544 (48%) | 1,457 (45%) |
| Patient 4 | 650 | 296 (46%) | 300 (46%) |
| Patient 8 | 372 | 179 (48%) | 178 (48%) |
| Patient 9 | 277 | 140 (51%) | 139 (50%) |

### Gene Fusion Detection (Arriba)
- 140 total fusion events detected across 12 RNA-seq samples
- 35 high/medium confidence fusions retained
- Top biologically significant fusions (all post-treatment only):
  - **PRKCI-IGKJ4** (Patient 2): IG locus translocation with NF-kB oncogene
  - **BCL2L11-PTMA** (Patient 3): BIM disruption -> apoptosis resistance
  - **SF1-SF3B1** (Patient 3): Splicing factor fusion (SF3B1 mutated in 5-10% WM)
  - **TNRC6B-EP300** (Patient 9): EP300 tumor suppressor disruption
  - **CIITA-SNN** (Patient 2): MHC-II transactivator rearrangement

### Key Biological Insights
- MYD88 mutation confirmed in RNA for 5/6 patients (Pre and Post) — persistent driver
- MTOR nonsense mutation gained RNA expression post-treatment in Patient 4
- All top 5 gene fusions appeared post-treatment only, suggesting clonal selection

## Software Requirements

| Software | Version | Purpose |
|----------|---------|---------|
| BWA-MEM2 | 2.2.1 | WES read alignment |
| GATK | 4.5.0.0 | Variant calling (Mutect2) |
| samtools | 1.21 | BAM processing |
| bcftools | 1.21 | Germline calling, BAF |
| CNVkit | latest | Copy number calling |
| STAR | 2.7.11b | RNA-seq alignment |
| featureCounts | 2.0.6 | Gene expression |
| Arriba | 2.4.0 | Gene fusion detection |
| pysam | latest | BAM/VCF parsing |
| Python | 3.11 | All scripts |
| Modal | latest | Cloud execution |

## Execution Platform

All computationally intensive analyses were executed on **Modal** cloud computing using containerized environments. Docker images built with Debian slim (Python 3.11) with tools compiled from source.

## Reference

Yudina et al. "Clinical and analytical validation of a combined RNA and DNA exome assay across a large tumor cohort." *Communications Medicine* (2025) 5:236.

## License

MIT License
