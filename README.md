# Time of day may not matter for immunotherapy administration

Data and analysis code for the preprint.

**Preprint:** *(bioRxiv DOI to be added)*
**Preregistration:** https://doi.org/10.17605/OSF.IO/NHMDQ
**Contact:** Adam M Rochussen, Salk Institute for Biological Studies

---

## What is here

The paper has two figures, and each has its own self-contained folder. Each
folder holds its own data, its own script, and the results that script
produces; neither depends on the other.

| Folder | Figure | Analysis | Language |
|---|---|---|---|
| [`figure1-publication-bias/`](figure1-publication-bias/) | 1b | Small-study-effect tests and trim-and-fill adjustment of the published human meta-analysis | Python |
| [`figure2-b16-replication/`](figure2-b16-replication/) | 2f, 2g | MMRM of tumour growth and interval-censored survival analysis for the B16 replication experiment | R |

Each folder has its own README with the commands to run and the numbers to
expect.

## What is not here

Several analyses in the paper were run in **GraphPad Prism (v11.2.0)** and so
have no code in this repository:

- Figure 1c–g — replotting and comparison of digitised preclinical data
  (Welch's *t* tests, one-way ANOVA with Holm-Šídák, Dunnett's T3, cosinor
  fits and the acrophase comparison).
- Figure 1b — the funnel plots themselves. This repository produces the
  numbers and the imputed points behind them; Prism drew them.
- Figure 2b–e — spider plots, the repeated-measures two-way ANOVA, and the
  log-scale endpoint and AUC one-way ANOVAs.

Values digitised from the published figures are provided with the paper as
Supplementary Information.

## Licence

Code is released under the MIT Licence (see `LICENSE`). The data are released
under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) — please cite
the preprint if you use them.
