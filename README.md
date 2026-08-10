# Protein–RNA Binding Site Prediction with Classical Machine Learning

Binary classification of RNA sequences as RNA-binding-protein (RBP) binding sites or non-binding sites, using one-hot sequence encoding and four classical classifiers (KNN, linear SVM, Random Forest, and a Sparse Representation Classifier). Developed as Assignment 1 for **COE 589 – Special Topics in Computer Systems and Applications**, KFUPM.

## Overview

RNA-binding proteins regulate splicing, stability, transport, and translation by binding to specific RNA sequences. This project compares four classifiers on two CLIP-seq-derived binding site datasets, **ALKBH5_Baltz2012** and **CLIPSEQ_ELAVL1**, using stratified 5-fold cross-validation and a shared one-hot encoding pipeline. Performance is reported using Accuracy, AUC, MCC, and F1-score, with mean ROC curves averaged across folds.

Across the experiments, Random Forest and the linear SVM gave the strongest and most stable results on CLIPSEQ_ELAVL1 (mean AUC ≈ 0.97), while all four models stayed closer to chance-level separation on ALKBH5_Baltz2012 (mean AUC 0.55–0.63). The full discussion, methodology, and limitations are in the [report](report/Protein_RNA_Binding_Site_Prediction_Report.pdf).

## Repository structure

```
.
├── notebooks/
│   └── rbp_binding_site_classification.ipynb   # KNN, SVM, RF, and SRC pipelines
├── data/
│   ├── README.md    # What's in this folder
│   └── *.fasta      # The 8 train/test × positive/negative FASTA files
├── results/
│   ├── figures/     # Mean ROC curves per model/dataset + F1 comparison bar chart
│   └── tables/      # Per-fold and mean metrics (CSV)
├── report/
│   └── Protein_RNA_Binding_Site_Prediction_Report.pdf   # ICASSP-format report (4 pages)
├── requirements.txt
└── LICENSE
```

## Setup

```bash
git clone <your-repo-url>
cd protein-rna-binding-site-prediction
python -m venv .venv && source .venv/bin/activate   # optional
pip install -r requirements.txt
```

The FASTA files are already in [`data/`](data) — nothing to download.

## How to run

Open `notebooks/rbp_binding_site_classification.ipynb` in Jupyter (or VS Code / JupyterLab). It has four independent sections — KNN, SVM, Random Forest, SRC — each runnable on its own.

1. **Skip the first cell.** It's a Google Colab Drive-mount left over from development; it's not needed locally and will error outside Colab.
2. **Set the paths in each section's `CONFIGURATION` block.** Each section defines `INPUT_DIR` and `OUTPUT_DIR` near the top. Point them at the local folders:
   ```python
   INPUT_DIR  = "../data"
   OUTPUT_DIR = "../results/knn"   # ../results/svm, ../results/rf, ../results/src for the others
   ```
3. **Run the section's cell(s) top to bottom.** Each section: loads and merges the FASTA files for both datasets, runs stratified 5-fold CV (with nested CV for hyperparameter search where applicable), and writes its outputs to `OUTPUT_DIR`:
   - `results_<MODEL>.csv` — per-fold and mean Accuracy/AUC/MCC/F1
   - `params_<MODEL>.txt` — selected hyperparameters per dataset
   - `Fig_ROC_<dataset>_<MODEL>.png` — mean ROC curve across folds
4. **Repeat for the other three sections.** They don't depend on each other, so you can run them in any order, or skip ones you don't need.

SRC is the slowest of the four, since it solves an OMP sparse-reconstruction problem per test sample — expect it to take noticeably longer than KNN/SVM/RF, especially on CLIPSEQ_ELAVL1.

## Method summary

- **Feature extraction:** each nucleotide one-hot encoded (A/C/G/U), sequences flattened to a 4×200 = 800-dim vector.
- **Evaluation:** stratified 5-fold CV (outer loop) for all models; KNN, SVM, and Random Forest additionally use a 3-fold inner CV (nested CV) for hyperparameter search on the training split of each outer fold, avoiding leakage into validation.
- **SRC:** features are standardized and reduced with PCA (fit on the training split only) before sparse coding via Orthogonal Matching Pursuit; class is assigned by lowest reconstruction residual.

| Model | Configuration used |
|---|---|
| KNN | K = 30, Euclidean distance, distance-weighted |
| Linear SVM | C = 0.01, sigmoid probability calibration |
| Random Forest | 200 trees, min leaf samples = 5, max depth = None |
| SRC | PCA to 50 components, sparsity K = 5, OMP solver |

## Results

Mean metrics across the 5 folds (full per-fold breakdown in [`results/tables/`](results/tables)):

| Dataset | Model | Accuracy | AUC | MCC | F1 |
|---|---|---|---|---|---|
| ALKBH5_Baltz2012 | KNN | 0.591 | 0.628 | 0.181 | 0.586 |
| ALKBH5_Baltz2012 | SVM | 0.562 | 0.569 | 0.125 | 0.563 |
| ALKBH5_Baltz2012 | RF | 0.587 | 0.611 | 0.175 | 0.580 |
| ALKBH5_Baltz2012 | SRC | 0.536 | 0.554 | 0.074 | 0.570 |
| CLIPSEQ_ELAVL1 | KNN | 0.705 | 0.917 | 0.504 | 0.769 |
| CLIPSEQ_ELAVL1 | SVM | 0.914 | 0.968 | 0.828 | 0.913 |
| CLIPSEQ_ELAVL1 | RF | **0.925** | **0.974** | **0.850** | **0.924** |
| CLIPSEQ_ELAVL1 | SRC | 0.583 | 0.637 | 0.168 | 0.518 |

<p align="center">
  <img src="results/figures/mean_f1_barplot.png" width="480" alt="Mean F1-score by model and dataset">
</p>

<p align="center">
  <img src="results/figures/roc_alkbh5_rf.png" width="360" alt="ROC curve, ALKBH5, Random Forest">
  <img src="results/figures/roc_elavl1_rf.png" width="360" alt="ROC curve, ELAVL1, Random Forest">
</p>

All eight per-model ROC curves (KNN/SVM/RF/SRC × both datasets) are in [`results/figures/`](results/figures).

These results should be read as baseline outcomes for this specific pipeline (one-hot features, these four classifiers, these hyperparameter ranges) rather than a general statement about ALKBH5 vs. ELAVL1 difficulty — see the report's discussion for caveats.

## Requirements

See [`requirements.txt`](requirements.txt) — numpy, pandas, matplotlib, scikit-learn, and jupyter.

## References

1. Zhang, S. et al. (2016). A deep learning framework for modeling structural features of RNA-binding protein targets. *Nucleic Acids Research*, 44(4), e32–e32.
2. Lebedeva, S. et al. (2011). Transcriptome-wide analysis of regulatory interactions of the RNA-binding protein HuR. *Molecular Cell*, 43(3), 340–352.
3. Baltz, A. G. et al. (2012). The mRNA-bound proteome and its global occupancy profile on protein coding transcripts. *Molecular Cell*, 46(5), 674–690.
4. Maticzka, D. et al. (2014). GraphProt: modeling binding preferences of RNA-binding proteins. *Genome Biology*, 15, R17.

## Author

Sami Ul Haq — MS student, Computer Engineering, KFUPM.

## License

Released under the [MIT License](LICENSE) — see that file for details. If your department treats graded coursework as restricted, swap this for an "all rights reserved" note instead (remove the LICENSE file and state that in this section).
