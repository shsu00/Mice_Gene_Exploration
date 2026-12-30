# Mice Protein Expression Analysis (R)
An R data analysis project looking at nuclear protein expression in control and trisomic (`Ts65Dn`, Down syndrome model) mice during contextual learning and memantine drug treatment.

## Questions Explored
1. Which proteins change when normal (`Control`) mice go through contextual learning (`C/S` vs. `S/C`)?
2. Do trisomic (`Ts65Dn`) mice show different expression levels for those same learning proteins?
3. How does the drug **memantine change** protein expression in trisomic mice during learning?

## Dataset
* **Source:** [UCI Mice Protein Expression Dataset](https://uci.edu) ([Higuera et al., 2015](https://doi.org))
* **Data Prep:** Averaged the 15 technical replicates per mouse down to 1 value per mouse (**72 mice**, **77 proteins**) before running t-tests so replicates wouldn't inflate sample size.

## Results

### 1. Control Mice Learning Proteins (`C/S` vs. `S/C`)
Comparing `Control + Saline` mice identified **10 proteins** with the largest shifts during context-shock learning (`BRAF_N`, `CaNA_N`, `DYRK1A_N`, `GSK3B_N`, `ITSN1_N`, `pELK_N`, `pERK_N`, `pPKCAB_N`, `pPKCG_N`, and `SOD1_N`).

![Control Learning Boxplots](figures/01_control_learning_proteins.png)

### 2. Control vs. Trisomic Mice (`C/S` + `Saline`)
Welch's two-sample t-tests on those 10 proteins showed **no statistically significant differences** between `Control` ($n = 9$) and `Ts65Dn` ($n = 7$) mice during context-shock (all $p > 0.24$). This suggests trisomic learning deficits aren't caused by lower levels of these 10 proteins.

### 3. Effect of Memantine on Trisomic Mice (`Ts65Dn` + `C/S`)
Running Welch's t-tests across all 77 proteins ($n = 9$ Memantine vs. $n = 7$ Saline) showed that memantine shifts **5 different proteins** at raw $p < 0.05$ (`NUMB_N`, `S6_N`, `Tau_N`, `GluR3_N`, and `SNCA_N`) while leaving the original 10 control learning proteins unchanged.

![Memantine Top 5 Boxplots](figures/03_memantine_top5_boxplots.png)
![Memantine Volcano Plot](figures/04_memantine_volcano_plot.png)

## How to Run
1. Clone this repo and open the `.Rproj` file in RStudio.
2. Make sure `tidyverse` and `broom` are installed (`install.packages(c("tidyverse", "broom"))`).
3. Run `scripts/mice_protein_analysis.R` to generate the test tables and plots.
