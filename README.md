# Diagnostic Performance and ROC Curve Analysis in R 📈🧬

A professional implementation of diagnostic test evaluation, featuring Receiver Operating Characteristic (ROC) curve analysis, threshold optimization, and multi-panel visualization for clinical research.

## Project Overview
This repository focuses on the evaluation of clinical biomarkers (APRI, ALT, Platelets, Triglycerides) as predictors for liver damage and cirrhosis in a medical cohort. It demonstrates the complete workflow for determining the diagnostic accuracy of continuous variables against binary clinical outcomes.

## Key Features
- **Comprehensive ROC Analysis:** Implementation using the `pROC` and `ROCR` packages.
- **Threshold Optimization:** Automated calculation of the "Optimal Cut-off" point using the **Youden Index**.
- **Performance Metrics:** Extraction of Sensitivity, Specificity, Positive Predictive Value (PPV), and Negative Predictive Value (NPV) at optimized thresholds.
- **Confidence Intervals:** Bootstrap-based calculation and plotting of 90% and 95% Confidence Intervals for AUC and thresholds.
- **Integrated Visualization:**
    - Professional ROC plots with AUC polygons and threshold annotations.
    - Combined multi-panel figures (`ggarrange`) for comparative biomarker analysis.
    - Auxiliary boxplots to contextualize biomarker distribution across clinical groups.

## Directory Structure
- `5_Curve Roc_Ejercicio_VIH.R`: Full pipeline for multiple biomarker ROC analysis and figure generation.
- `5_Curve Roc.R`: Basic ROC curve implementation and logic.
- `0_BASE_HIV_Fake.sav`: Simulated clinical dataset for demonstration purposes.

## Requirements
- **R** (Version 4.0+)
- Key Libraries: `pROC`, `ROCR`, `tidyverse`, `ggpubr`, `finalfit`, `arsenal`.

## Usage
1. Load the dataset and define the clinical outcome (e.g., Liver Damage, Cirrhosis).
2. Execute the ROC scripts to calculate AUC and identify optimal thresholds.
3. Use the integrated plotting functions to generate publication-ready multi-panel figures.

## Author
- **Leal-Mercado L.**
- *Bioinformatics and Clinical Data Analyst*

---
*Note: This project showcases advanced biostatistical methods used to validate diagnostic tools in modern medicine.*
