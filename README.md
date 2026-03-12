# Genome Size and Nucleotide Skews as Predictors of Bacterial Growth

## Overview  
This repository provides the data and MATLAB code for the analysis in *Sahu et al.* (2025). The study tests whether genomic features – specifically **genome size**, **replichore organization**, and **nucleotide compositional skew** – predict bacterial doubling times. This repository contains all scripts and data needed to reproduce those results.

## Repository Contents  
- **Data files:**  
  - `GrowthTime.xlsx`, `RapidGrowthTime.xlsx` (Dataset I & II): Lists of bacteria with taxonomy, growth rate (doubling time), replichore lengths, base-skew measures, and predicted origin locations.  
  - `GrowthTime.nwk`: Time-scaled phylogenetic tree (Newick format) for Dataset I (from TimeTree).  
  - `ForkData.xlsx`: Compiled literature values of replication fork speeds for various bacteria.  
- **Analysis scripts:**  
  - `GeneratePlot_I.m`: Ordinary least squares (OLS) regression for **Model I & III** (doubling time vs. genome size and longest replichore).  
  - `GeneratePlot_II.m`: OLS regression for **Model IV** (including skew).  
  - `Analysis_PGLS.m`: Phylogenetic generalized least squares (PGLS) regression of skew-normalized replichore size vs. doubling time (Model IV).  
  - `EvolveR2_3.m`: Fits Model IV to reconstructed ancestral traits over time (plots R² vs. time).  
  - `ForkSpeed2.m`: OLS regression of nucleotide skew vs. replication fork speed.  
  - `OriFinder.m`: Predicts the replication origin of a genome based on cumulative base-skew.  
  - **Utilities:** `RegGLS2.m`, `SubGroupAnalysis2.m`, `TempCooksD.m`, `TestConfoundingFactors.m` (subgroup analyses, outlier diagnostics, confounder tests).  
  - `ViewSeq.m`: Plots the cumulative GC/AT skew along a genomic sequence.  
- **Figures/Media:** `TimeEvolutionModel_IV.mp4` – Animated visualization of Model IV regression fit evolving on the phylogenetic timeline.  

## Installation & Usage  
1. **Requirements:** MATLAB (2018a or later) with the *Statistics and Machine Learning Toolbox* and *Bioinformatics Toolbox*.  
2. **Setup:** Clone or download this repository. In MATLAB, add the repository folder to your path.  
3. **Run analyses:** Use the provided scripts to reproduce figures and results. For example:  
   ```matlab
   GeneratePlot_I;    % Fit and plot Models I & II (growth vs. genome traits)
   GeneratePlot_II;   % Fit and plot Models III & IV (including skew)
   Analysis_PGLS;     % Phylogenetic GLS for Model IV
   EvolveR2_3;        % Ancestral trait regression (Model IV evolution)
   ```  
4. **Additional tools:**  
   - Predict replication origin: `OriFinder`.  
   - View skew profile: `ViewSeq`.  
   - Check scripts `SubGroupAnalysis2.m`, `TempCooksD.m`, `TestConfoundingFactors.m` for group analyses and diagnostics.  

## Data Sources  
- Bacterial growth rates and genome metrics were compiled from published sources (see Sahu *et al.* 2026, Physical Biology).  
- The phylogenetic tree (`GrowthTime.nwk`) is from TimeTree, providing divergence times for the included species.  
- Replication fork speeds are gathered from experimental studies (see citations in `ForkData.xlsx`).  

## Citation  
If you use this code or data, please cite: Parthasarathi Sahu *et al.*, *Genome size and nucleotide skews as predictors of bacterial growth rate* (2026, Physical Biology). Also cite **TimeTree 5** (Kumar *et al.*, 2022, *Mol. Biol. Evol.*) for the phylogenetic data.

## License  
This repository’s code is released under the MIT License (see `LICENSE`). The associated preprint is CC BY-ND 4.0 (bioRxiv 2025).
