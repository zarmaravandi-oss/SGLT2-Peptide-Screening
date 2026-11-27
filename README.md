# SGLT2-Peptide-Screening

Python-based computational generation and preliminary screening of candidate peptide ligands for SGLT2 research in type 2 diabetes.

## Research Article

**In Silico Screening and Structural Evaluation of Candidate SGLT2 Ligands for Type 2 Diabetes: Comparative Docking and Molecular Dynamics of Natural Metabolites and Synthetic Peptides**

This repository contains the Python script used for peptide generation and preliminary computational screening in the associated research study.

## Features

- Generation of peptide sequences (2–9 amino acids).
- Molecular weight and isoelectric point calculation.
- Instability index and aliphatic index calculation.
- GRAVY and net charge analysis.
- Simplified secondary structure assessment.
- Heuristic antigenicity scoring.
- Ranking and selection of the top five candidate peptides.

## Requirements

- Python 3
- Biopython
- Pandas
- OpenPyXL

## Installation

```bash
git clone https://github.com/zarmaravandi-oss/SGLT2-Peptide-Screening.git
cd SGLT2-Peptide-Screening
pip install -r requirements.txt
```

## Usage

```bash
python peptide_analysis.py
```

Enter the desired peptide length (2–9 amino acids).

Results are saved as an Excel file:

`peptide_analysis_[length].xlsx`

## Note

The script performs preliminary computational screening based on physicochemical properties and a custom scoring function. The results do not directly represent SGLT2 binding affinity or inhibitory activity.

## Citation

If you use this code, please cite the associated research article:

*In Silico Screening and Structural Evaluation of Candidate SGLT2 Ligands for Type 2 Diabetes: Comparative Docking and Molecular Dynamics of Natural Metabolites and Synthetic Peptides.*

**GitHub:** https://github.com/zarmaravandi-oss/SGLT2-Peptide-Screening

**Zenodo DOI:**  
[10.5281/zenodo.20496637](https://doi.org/10.5281/zenodo.20496637)
