# Essential Tremor — Integrative Genomic Analysis

This repository contains the analysis pipeline for the thesis:
**"Transcriptome-wide prioritization of risk loci in essential tremor using integrative genomic approaches"**

## Key Findings
- 5 eQTL-SMR candidate genes: LINC00323, KRTCAP3, NRBP1, IFT172, AC107871.2
- Chr2p23.3 ciliary gene cluster (PPI p=2.19e-8)
- 5,353 significant mQTL-SMR CpG probes; epigenetic hotspot at rs13009791
- TWAS: 143 genes tested, 0 Bonferroni significant

## Methods
- eQTL-SMR: BrainMeta (N=2,865) x ET GWAS (Skuladottir et al. 2024)
- mQTL-SMR: Brain-mMeta (N=1,160) x ET GWAS
- TWAS: FUSION, GTEx v8 Brain Cortex EUR (n=183)
- HPC: TRUBA (TÜBİTAK ULAKBİM)

## Structure
- scripts/ — R and SLURM analysis scripts
- results/figures/ — manuscript figures
- results/tables/ — SMR, mQTL, TWAS result tables
