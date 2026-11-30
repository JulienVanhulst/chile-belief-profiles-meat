# Replication code: Beyond symbolic commitment?

Code accompanying the article **"Beyond symbolic commitment? Environmental belief profiles and the limits of sustainable consumption in Chile"** (Julien Vanhulst & Alejandro Marambio-Tapia), submitted to *Ecological Economics* (manuscript ECOLEC-D-26-00972).

## Description

The code estimates a latent class analysis (LCA) of environmental belief profiles and a multinomial logistic regression of a four-level meat commitment gradient on latent class. It reproduces the numerical results of Tables 2, A1-A4, B1-B3, C1, D1 and E1, and Figures 1 and 2 of the article.

## Repository contents

```
.
├── README.md              This file
├── replication_code.R     Full analysis (LCA, regressions, robustness checks, figures)
├── CITATION.cff           Citation metadata
├── LICENSE                MIT license
├── .gitignore             Prevents survey data from being committed
└── Rscripts.Rproj         R project file (sets the root folder for the here package)
```

The `datos/` folder (survey data file) is not included in the repository.

## Data availability

The data come from a survey of 2,000 adults in Gran Santiago and the Maule region (Chile), collected by telephone (CATI) in September-October 2021. The data cannot be shared publicly because of ethical restrictions on respondent confidentiality, and they are not included in this repository. The script expects the file `datos/BBDD Consolidada Maule UCM Codificada 20220307.sav`.

## Requirements

- R 4.4.3
- R packages: `tidyverse`, `haven`, `here`, `poLCA` (1.6.0.2), `nnet` (7.3-20), `broom`, `marginaleffects` (0.32.0), `scales`, and `car` (used through `car::Anova`)

Install the packages in R with:

```r
install.packages(c("tidyverse", "haven", "here", "poLCA", "nnet", "broom",
                   "marginaleffects", "scales", "car"))
```

## How to run

1. Download or clone this repository.
2. Open the R project file (`Rscripts.Rproj`) so that the repository folder is the working root.
3. Create a folder named `datos/` in the project root and place the data file there (the data are not available through this repository).
4. Open `replication_code.R` and run it from top to bottom in a fresh R session.

The random seed (123) is set before the LCA estimation. Lines with `stopifnot()` check that key results equal the values reported in the article; if one fails, the script stops with an error message.

## Outputs

- Most tables are printed in the R console (Tables 2, A1-A4, B1-B3, C1).
- Table D1 is saved as `Table_D1_descriptives.csv` and Table E1 as `Table_E1_robustness.csv`, in the working directory.
- Figures 1 and 2 are saved in the working directory as PNG, PDF and TIFF.

## License

The code is released under the MIT License (see `LICENSE`). The license applies to the code only; it does not cover the survey data or the published article.

## Citation

If you use this code, please cite this repository (see `CITATION.cff`; DOI: https://doi.org/10.5281/zenodo.24693824) and the article "Beyond symbolic commitment? Environmental belief profiles and the limits of sustainable consumption in Chile", *Ecological Economics* (under review).

## Contact

Alejandro Marambio-Tapia: alejandro.marambio@uchile.cl
