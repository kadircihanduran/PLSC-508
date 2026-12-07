# PLSC 508

Coursework for **PLSC 508** (Penn State, Fall 2026): network visualisation, statistical network models, influence and contagion in networks, a methods tutorial on graph neural networks and a replication study.

## Contents

| Part | Topic | Data | Language |
|---|---|---|---|
| [Homework 1](#homework-1) | Network visualisation and descriptive measures | Swiss climate policy network | Python |
| [Homework 2](#homework-2) | CUG, QAP, ERGM and latent space models, compared | Bonobo grooming network | R |
| [Homework 3](#homework-3) | Influence, contagion and interference: network autocorrelation models, split-halves test, randomized experiment design | International material conflict and alliances (Minhas and Hoff 2026) | R |
| [GNN Tutorial](#gnn-tutorial) | Methods tutorial: graph neural networks for prediction | U.S. House cosponsorship networks (Neal 2020) | Python (Google Colab) |
| [Final Project](#final-project) | Research proposal update and replication of Cranmer et al. (2017) | Swiss climate policy network | R, LaTeX |

## Repository layout

```
PLSC-508/
├── README.md
├── Homework 1/
│   ├── Kadir_Cihan_Duran_PLSC508_HW1.ipynb
│   └── Datasets/            nodes.csv, edges.csv
├── Homework 2/
│   ├── Kadir Cihan Duran - PLSC 508 HW2.pdf
│   ├── Kadir Cihan Duran - PLSC 508 HW2 code.R
│   └── data/                bonobo_nodes.csv, bonobo_grooming_edges.csv
├── Homework 3/
│   ├── Kadir Cihan Duran - PLSC 508 HW3.pdf
│   ├── Kadir Cihan Duran - PLSC 508 HW3.R
│   ├── data/                socRegData.rda
│   └── results/             tables (.csv) and figures (.png)
├── GNN Tutorial/
│   ├── PLSC508_GNN_tutorial_Duran.ipynb
│   └── congress_cosponsorship_H096_H105_to_H114.xlsx
└── Final Project/
    ├── replicate_Cranmer2017.R
    ├── check_lsm_transposed.R
    ├── data/  results/  compat/  report/
    └── README.txt
```

---

## Homework 1

Network visualisation and descriptive network measures for the Swiss climate policy collaboration network (Ingold 2008; 34 actors).

| File | Role |
|---|---|
| `Kadir_Cihan_Duran_PLSC508_HW1.ipynb` | Python notebook with code, figures and written interpretation. |
| `Datasets/nodes.csv` | Node list. |
| `Datasets/edges.csv` | Edge list. |

---

## Homework 2

Four methods applied to one network, and a comparison of whether they agree: conditional uniform graph (CUG) tests, QAP, ERGM and latent space models (LSM). Convergence and model fit are checked for the ERGM and the LSM.

| File | Role |
|---|---|
| `Kadir Cihan Duran - PLSC 508 HW2.pdf` | The write-up: results, interpretation and comparison across methods. |
| `Kadir Cihan Duran - PLSC 508 HW2 code.R` | The one script that produces every table and figure in the write-up. |
| `data/bonobo_nodes.csv` | Node attributes: `id`, `sex`, `age` (years), `rearing` (Parent = reared by the mother, Other = atypically reared). |
| `data/bonobo_grooming_edges.csv` | Undirected weighted edge list: `from`, `to`, `weight` (proportion of scans with grooming). |

**Data source:**
- Torfs, J. R. R., Stevens, J. M. G., Verspeek, J., Laméris, D. W., Guéry, J.-P., Eens, M., & Staes, N. (2023). Multi-group analysis of grooming network position in a highly social primate. *PLoS ONE, 18*(4), e0284361. https://doi.org/10.1371/journal.pone.0284361
- Network curated in the Animal Social Network Repository: Sah, P., Méndez, J. D., & Bansal, S. (2019). A multi-species repository of social networks. *Scientific Data, 6*, 44. File `Network_1027.graphml`, github.com/bansallab/asnr, commit 3678a65. The two CSV files are a direct conversion of that file.

---

## Homework 3

Does a country initiate more material conflict when its allies did so the month before? The homework separates influence from selection into ties, homophily and common exposure, using a panel of 100 countries over 95 months (February 2005 – December 2012):

| File or folder | Role |
|---|---|
| `Kadir Cihan Duran - PLSC 508 HW3.pdf` | The write-up: answers to each question, with results and interpretation. |
| `Kadir Cihan Duran - PLSC 508 HW3.R` | The one script that produces every table and figure in the write-up. |
| `data/socRegData.rda` | The replication data of Minhas and Hoff (2026), unchanged: monthly ICEWS material conflict counts between countries, Correlates of War alliances, minimum distance, Polity and log GDP. |
| `results/` | Tables 1–5 (`.csv`) and Figures 1–3 (`.png`). |

**Data source:**
- Minhas, S., & Hoff, P. D. (2026). Decomposing network influence: Social influence regression. *Political Analysis, 34*, 217-236. https://doi.org/10.1017/pan.2025.10013. Data: Harvard Dataverse, https://doi.org/10.7910/DVN/VTFDX6 (file `socRegData.rda`).

---

## GNN Tutorial

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/kadircihanduran/PLSC-508/blob/main/GNN%20Tutorial/PLSC508_GNN_tutorial_Duran.ipynb)

Methods tutorial for the lecture *Graph Neural Networks for Prediction* (December 1, 2026). It applies graph neural networks to the signed bill cosponsorship networks of the U.S. House from Neal (2020) and compares them with classical benchmarks:

- **Link prediction:** who collaborates with whom in the 114th House (2015-16). GCN, GraphSAGE, GAT and graph autoencoders, including one with a latent-space-model decoder, against dyadic logits and a random forest; scored by AUC, average precision and log loss.
- **Forecasting:** predicting the 114th House from earlier Houses, for returning members and for freshmen, with persistence, static models and a spatio-temporal GNN (GConvGRU from PyTorch Geometric Temporal) trained on the 105th-113th Houses.
- **Node classification:** recovering legislators' party from their ties alone.

**How to run.** Click **Open in Colab** above, then choose *Runtime → Run all*. A free CPU runtime is enough. The first cell installs PyTorch Geometric and PyTorch Geometric Temporal, and the notebook reads the data file directly from this repository, so nothing needs to be downloaded or uploaded. A full run takes roughly 30 minutes; setting `N_SPLITS = 2` in the setup cell shortens it. All random steps derive from one seed (`SEED = 19880106`).

| File | Role |
|---|---|
| `PLSC508_GNN_tutorial_Duran.ipynb` | The tutorial: code, results and explanations, with outputs from a full run. |
| `congress_cosponsorship_H096_H105_to_H114.xlsx` | Merged data: Neal's signed cosponsorship networks with Voteview DW-NOMINATE scores for the 96th House (1979-80) and the 105th-114th Houses (1997-2016). One `nodes_` and one `edges_` sheet per House; the `readme` sheet documents the merge. |

**Data sources:**
- Neal, Z. P. (2020). A sign of the times? Weak and strong polarization in the U.S. Congress, 1973-2016. *Social Networks, 60*, 103-112. https://doi.org/10.1016/j.socnet.2018.07.007. Data: https://figshare.com/articles/A_Sign_of_the_Times/8096429 (CC-BY 4.0).
- Lewis, J. B., Poole, K., Rosenthal, H., Boche, A., Rudkin, A., & Sonnet, L. *Voteview: Congressional Roll-Call Votes Database*. https://voteview.com/ (file `HSall_members.csv`).

---

## Final Project

Updated research proposal and replication of Cranmer, Leifeld, McClurg & Rolfe (2017), *American Journal of Political Science* 61(1): 237-251 (data: doi:10.7910/DVN/2XP8YF), using the Swiss climate policy network.

**How to run.** From inside `Final Project/`, run `Rscript replicate_Cranmer2017.R`. It produces Table 1 (logit, MRQAP, latent space model, ERGM) and Figures 2-5 (goodness of fit) of `report/Kadir Cihan Duran PLSC 508 Update.pdf`. Required R packages: `network`, `sna`, `ergm`, `latentnet`, `ggplot2`.

**Authors' package versions.** To install the versions used in the article (`ergm` 3.8.0, `latentnet` 2.7.1) into a separate folder, run `bash compat/install_authors_versions.sh`, then `AUTHORS_VERSIONS=1 Rscript replicate_Cranmer2017.R`.

**Result.** The logit, MRQAP and ERGM columns of the article's Table 1 reproduce (coefficients within 0.02, BIC within 1). The latent space model column reproduces only with `latentnet` 2.7.1; see `Final Project/README.txt`.

| File or folder | Role |
|---|---|
| `replicate_Cranmer2017.R` | The one script that produces every result. |
| `check_lsm_transposed.R` | Optional check of why the latent space model differs between package versions (`latentnet` 2.7.1 transposed asymmetric covariates; fixed in 2.8.0). |
| `data/` | The seven raw `climate0205-*.csv` files and the authors' `Codebook.pdf`. |
| `results/` | Every figure and table in the PDF (made with the authors' package versions), plus the fitted ERGM and LSM. |
| `results_current_versions/` | Created when the script runs with the packages installed on your computer. |
| `compat/` | Installer for the authors' package versions. |
| `report/` | LaTeX source and output PDF. |
| `README.txt` | Detailed description of each file in `Final Project/`. |
| `.gitignore` | Keeps LaTeX build files out of git; the output PDF is kept. |
