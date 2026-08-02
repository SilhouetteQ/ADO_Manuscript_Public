# ADO Manuscript Analysis

Code used to process and analyze mouse RNA-seq data for a manuscript working on
adenosine (ADO)-specific transcriptional responses. The workflow compares ADO
stimulation with C48/80 and DNP conditions and produces differential-expression,
transcription-factor, pathway, protein-class, interaction-network, and topology
analyses.

## Repository contents

- `nextflow_for_GEO.sh` and `nextflow_ORI.sh`: RNA-seq preprocessing with
  `nf-core/rnaseq`, STAR, and RSEM.
- `1_generate_count_matrix.R`-`7_Topology.R`: main analysis workflow, ordered
  from count-matrix preparation through network topology analysis.
- `Fig_S*.R`: scripts for supplementary figures.
- `Table_S*.R`: scripts for supplementary tables.
- `gene_of_interest/`: curated gene lists used by the plotting scripts.
- `proteomics_data/`: published proteomics tables and a comparison script.
- `samplesheet*.csv`: input metadata for the two RNA-seq batches.

## Requirements

- R 4.x
- Nextflow and Singularity/Apptainer for RNA-seq preprocessing
- `nf-core/rnaseq` 3.14.0
- STAR and RSEM for reference preparation
- Mouse GENCODE GRCm39 genome and vM35 annotation files

The R scripts use packages from CRAN and Bioconductor, including `DESeq2`,
`dplyr`, `ggplot2`, `tibble`, `readr`, `biomaRt`, `org.Mm.eg.db`,
`clusterProfiler`, `ReactomePA`, `ComplexHeatmap`, `decoupleR`, `igraph`,
`graphite`, and `SEMgraph`. Additional plotting and table packages are loaded at
the top of each script.

## Citation

If you use this code, please cite the associated manuscript.

Liang Q, Tsvilovskyy V, Belkacemi A, Bukva M, Richter C, Ludwig N, Keller A, Freichel M. Adenosine-Specific Transcriptional Programs in Murine Connective Tissue-Type Mast Cells. ACS Pharmacol Transl Sci. 2026 Jan 8;9(2):430-446. doi: 10.1021/acsptsci.5c00741. PMID: 41710751; PMCID: PMC12910494.