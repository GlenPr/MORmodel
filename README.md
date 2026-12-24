# MORmodel
A minimal model for the ovarian reserve (MOR)

Fits an ordinary differential equation to data of three types:
1. Dormant follicle count vs age,
2. Menopause-free survival curve vs age, and
3. AMH level vs age.

Open the vignette for details on how to fit and visualize.

You can open either in browser (.html) or using R Studio (.Rmd; recommended).

Citation:

    Pridham, G. et al. A minimal model of the ovarian reserve and the effect of interventions. arXiv [q-bio.TO] Preprint at https://doi.org/10.48550/arXiv.2612.22289 (2026).
\
Written in R version 4.6.1\
**Dependencies:**\
**Packages:**\
install.packages(c("survival","deSolve","nloptr","statmod","KernSmooth")) \
library(survival) #for survival\
library(Rtools) #required by deSolve\
library(deSolve) #for model\
library(nloptr) #needed for this example\
library(statmod) #needed for gaussian quadrature\
library(KernSmooth) #needed for derivatives (used by Predict.di)

**Software:**\
R is available to download here: https://cloud.r-project.org/
\
Rstudio (recommended) is available here: https://docs.posit.co/ide/user/download.html
\
Rtools is required: https://cran.rstudio.com/bin/windows/Rtools/
\
**Note that Rtools is required and needs to be separately downloaded and installed.**

**Testing:**\
Developed on Ubuntu, tested on Windows.
