# AI-Augmented Virtual Screening Pipeline for SARS-CoV-2 Mpro (Nextflow)

A reproducible, multi-stage computational drug discovery pipeline built with Nextflow, combining generative molecule design, ADMET filtering, machine learning-based potency prediction, and molecular docking to screen candidate inhibitors against the SARS-CoV-2 main protease (Mpro) — the drug target of Paxlovid.

## Overview

This pipeline mirrors a real early-stage computational drug discovery funnel:

**Generate candidate molecules → filter for drug-likeness → predict potency with ML → dock against target → rank all candidates**

All five stages run as parallelized Nextflow processes triggered by a single command.

## Key Result

A known experimental Mpro inhibitor (ligand **XF1**, co-crystallized in PDB 7L11) and several AI-generated structural analogs consistently rank far above unrelated control drugs (aspirin, caffeine, ibuprofen) in docking score — a clean, consistent separation across all 16 compounds screened, validating that the pipeline's receptor prep, search space, and scoring are correctly configured.

| Rank | Compound | Docking Score (kcal/mol) | Source |
|---|---|---|---|
| 1 | gen_1 | -9.02 | AI-generated (STONED-SELFIES) |
| 2 | compound_6 (XF1) | -8.99 | Real experimental inhibitor |
| 3 | gen_8 | -8.91 | AI-generated |
| 4-11 | gen_2,3,4,5,6,7,9,10 | -6.9 to -8.2 | AI-generated |
| 12-16 | aspirin, caffeine, ibuprofen, 2 fragments | -4.9 to -5.7 | Negative controls |

## Target

- **Protein:** SARS-CoV-2 main protease (Mpro / 3CL protease)
- **PDB ID:** 7L11, solved in complex with a real designed inhibitor (ligand ID XF1)
- **Biological role:** Mpro cleaves viral polyproteins required for SARS-CoV-2 replication; inhibition blocks viral maturation

## Pipeline Stages

### 1. Generative Molecule Design
Uses the **STONED-SELFIES** algorithm (Nigam/Frey/Aspuru-Guzik, *Chem. Sci.* 2021) — a genetic algorithm operating on SELFIES string representations (which guarantee chemical validity under mutation, unlike raw SMILES). Starting from real inhibitor XF1 as a seed, the algorithm mutates and selects for structural similarity across multiple generations, producing novel candidate analogs.

*Limitation, stated honestly:* because the algorithm selects for similarity to the seed, generated candidates are close structural analogs rather than truly novel scaffolds — this is a legitimate lead-optimization technique, not de novo drug discovery.

### 2. ADMET / Drug-Likeness Filtering
RDKit-based computation of Lipinski's Rule of Five (molecular weight, LogP, H-bond donors/acceptors) to flag compounds unlikely to be orally bioavailable, mimicking a standard early-discovery triage step.

### 3. ML-Based Potency Prediction
A custom **RandomForestRegressor** trained on 462 real compounds with experimental IC50 data from the open-source COVID Moonshot dataset (Boby et al., *bioRxiv* 2023; github.com/asapdiscovery/COVID_moonshot_data_clean). Molecules are represented as 512-bit Morgan (ECFP4) fingerprints plus basic physicochemical descriptors; the model predicts pIC50 (a log-scale potency measure).

**Model performance (5-fold cross-validation): R² = 0.142 ± 0.050, MAE = 0.622 pIC50 units.**

*Honest interpretation:* this is a modest but real, statistically stable positive signal — expected for a chemically diverse, crowdsourced dataset (spanning many unrelated scaffolds) rather than a focused chemical series, where QSAR models typically perform better.

### 4. Molecular Docking
AutoDock Vina docks each candidate (original test set + generated molecules) against the Mpro active site, in parallel, with a fixed random seed (42) for reproducibility. The search box is centered on the co-crystallized ligand's position, derived directly from the PDB structure.

### 5. Ranking & Results Merging
Docking scores, ADMET verdicts, and ML predictions are merged into a single master results table, ranked by predicted binding affinity.

## Tools & Data Sources

| Tool/Data | Purpose |
|---|---|
| Nextflow | Pipeline orchestration & parallel execution |
| AutoDock Vina 1.2.3 | Molecular docking |
| Open Babel | Format conversion, 3D structure generation |
| RDKit | Molecular descriptors, fingerprints, drug-likeness rules |
| SELFIES / STONED algorithm | Generative molecule design |
| scikit-learn | ML potency prediction model |
| COVID Moonshot dataset (asapdiscovery, MIT license) | Real experimental IC50 training data |
| RCSB PDB (7L11) | Target protein structure |

## How to Run

Requirements: Nextflow, Java 17+, AutoDock Vina, Open Babel, Python 3 with rdkit, selfies, pandas, scikit-learn.

```bash
nextflow run docking.nf
```

All outputs (docked poses, logs, generated molecules, ADMET results, ML predictions, master ranking, execution reports) are written to `results/`.

## Project Structure
nf-practice/
├── data/
│   ├── protein/         # Receptor PDB/PDBQT + docking box parameters
│   ├── compounds/       # Test compound SMILES/PDBQT files
│   └── training/         # COVID Moonshot experimental dataset
├── bin/
│   ├── generate_molecules.py   # STONED-SELFIES generator
│   ├── admet_filter.py         # Lipinski drug-likeness filter
│   ├── train_rescoring_model.py # ML model training
│   ├── rescore.py               # ML potency prediction
│   └── merge_results.py         # Final results merging
├── docking.nf            # Pipeline definition
├── nextflow.config       # Parameters & resource settings
├── results/              # All pipeline outputs
└── README.md


## Limitations (stated honestly)

- Small screening set (16 compounds) — a proof of concept, not a large-scale campaign
- Generated molecules are close analogs of the seed, not independently novel scaffolds
- ML model shows modest (R² ≈ 0.14) but statistically real predictive signal; not accurate enough for standalone potency prediction
- Docking uses a single rigid receptor conformation; no protein flexibility modeled
- Vina scores are fast approximations, not substitutes for experimental binding assays
- ADMET/ML predictions were only computed for the original 5 test compounds, not yet extended to XF1 or generated candidates
- No synthesis or experimental validation — purely computational hypotheses

## Future Extensions

- Run ADMET/ML rescoring on all 16 compounds (including generated candidates)
- Constrain generative mutations more tightly to synthetically accessible substructures
- Expand training data / try graph neural network architectures for improved potency prediction
- Add molecular dynamics refinement (e.g. OpenMM) on top-ranked poses
- Containerize with Docker/Singularity for full environment portability
