# BOHR

**BOHR** (beta one-zero hybrid regression) is a regression for proportions in [0, 1] that contain exact 0s and 1s. The response is modelled with a zero-and-one-inflated beta distribution, and a predictor's effect is tested separately on three components:
- **p0**: the probability of 0;
- **p1**: the probability of 1;
- **μ**: the mean of the values in between.

Its first application is alternative promoter usage, where p0 is the probability that a promoter is silent, p1 the probability that it is its gene's only active promoter, and μ its mean usage otherwise. The genomics layer maps genetic effects on these components (cis-QTL mapping).

The repository holds the R package at its root, and:
- `workflow/parity/`: scripts that compare the package with the stored results of the paper's original pipeline on the GTEx data;
- `paper/`: the analysis code of the accompanying manuscript, organised by Methods section.

Neither folder is part of the installed package.

## System requirements

- **R** 3.6.0 or later, on any operating system that runs R. BOHR is written in base R: it imports only the base packages `stats`, `utils`, `parallel` and `methods`, and has no compiled code.
- **Optional packages** (Suggests): `VariantAnnotation` (Bioconductor) to read genotypes from VCF files (`read_vcf_dosage()`); `SummarizedExperiment` (Bioconductor) to read proActiv results (`from_proactiv()`); `data.table`; `knitr` and `rmarkdown` to build the vignette; `testthat` (3.1.7 or later) and `withr` to run the tests.
- **Tested on** Ubuntu 20.04.6 LTS (x86_64) with R 4.5.3 and R 4.3.2: all package tests pass (2,565 expectations with VariantAnnotation 1.56.0 and SummarizedExperiment 1.40.0 installed; without them, the VCF and proActiv tests are skipped), and the demo below gives the same output with both versions.
- **Hardware:** no non-standard hardware is needed. The demo runs on one core in about 100 MB of memory. `bohr_cis()` can spread the variant tests over several cores (`ncores`; forked processes, so one core on Windows).

## Installation guide

```r
install.packages("remotes")
remotes::install_github("boxiangliulab/BOHR")
```

The optional Bioconductor packages are installed with `BiocManager::install(c("VariantAnnotation", "SummarizedExperiment"))`.

Typical install time: a few seconds for BOHR itself (3–7 s on a Linux server with an AMD EPYC 7313P processor), plus the download and, if it is missing, the installation of `remotes`. Every release is also archived at Zenodo (https://doi.org/10.5281/zenodo.24441789, which resolves to the latest release); a downloaded release installs with `remotes::install_local("<folder or archive>")` or `R CMD INSTALL <folder>`.

## Demo

The demo makes a synthetic data set with `simulate_bohr()` (250 individuals, two tissues, six genes with 14 tested promoters, written to a temporary folder) and maps promoter-usage QTLs in both tissues with `bohr_cis()`, which reads its inputs from those files:

```r
library(BOHR)
set.seed(2026)
d <- file.path(tempdir(), "bohr_demo")
sim <- simulate_bohr(n_individuals = 250, n_tissues = 2, n_genes = 6,
                     variant_spacing = 1e5, out_dir = d)
res <- bohr_cis(phenotype  = file.path(d, "relative_activity.tsv"),
                genotype   = file.path(d, "genotypes.tsv"),
                variants   = file.path(d, "variants.tsv"),
                promoters  = file.path(d, "tss.tsv"),
                covariates = file.path(d, "covariates"),
                tissue     = file.path(d, "samples.tsv"),
                out_dir    = file.path(d, "results"))
res
res$units[res$units$significant, c("tissue", "promoter", "component", "q", "leader")]
```

Expected output:

```
BOHR cis mapping: 2 tissues, 14 promoters on 2 chromosome(s)
 tissue samples fitted skipped variant_tests units tested significant
     T1     213     14       0           122    34     24           4
     T2     221     14       0           126    34     23           0
q values within each tissue; significant at q <= 0.05. Tested units: estimable and not mirror duplicates.
   tissue promoter component            q          leader
7      T1    P0005        mu 1.722871e-02 chr2_450000_C_T
8      T1    P0004        mu 1.525161e-02 chr2_450000_C_T
9      T1    P0003        mu 4.776083e-05 chr2_450000_C_T
17     T1    P0007        p0 3.000767e-04 chr1_650000_G_A
```

A unit is one promoter and one component in one tissue. `res$units` gives each unit's ACAT P value (`p`), q value and leading variant; `res$snp` gives every promoter–variant test. The same tables are written to the `results` folder, and `sim$truth` lists the simulated effects.

Expected run time: about 5 seconds (5.2–5.4 s on the server above with either R version, one core, about 100 MB of memory).

The vignette "Getting started with BOHR" (`vignettes/BOHR.Rmd`) goes through the same data step by step: one response with `bohr()`, cis mapping with `bohr_cis()` and independent signals with `bohr_conditional()`. It runs in about 8 seconds. To read it in R, install with `remotes::install_github("boxiangliulab/BOHR", build_vignettes = TRUE)` (needs `knitr` and `rmarkdown`) and open it with `vignette("BOHR")`.

## Instructions for use

To map promoter-usage QTLs in your own data, `bohr_cis()` takes, as R objects or tab-separated files:
- `phenotype`: relative promoter activities in [0, 1], promoters in rows and samples in columns (`NA` for a missing value). `from_proactiv()` and `relative_activity()` compute them from the output of proActiv;
- `genotype`: allele dosages (0, 1, 2), variants in rows and individuals in columns, or a VCF file (read with `read_vcf_dosage()`);
- `variants`: the chromosome and position of each variant (not needed with a VCF file);
- `promoters`: the ID, chromosome, transcription start site and gene of each promoter;
- `covariates`: one row per sample; for several tissues, a folder with one file per tissue;
- `tissue`: for several tissues, a sample table with the columns `sample`, `tissue` and `individual`.

The thresholds of `bohr_cis()` (cis window, minimum genotype counts, estimability, FDR) default to the paper's values (`?bohr_cis`). The skip rules of `bohr_control()` default to those of an earlier version of the analysis; `paper/README.md` gives the settings of the final analysis. `bohr_conditional()` finds the independent signals of the significant units, `bohr_trait()` tests associations with donor traits in each tissue, `tissue_means()` gives a representative mean of each promoter in each tissue, and `bohr()` fits a single response with a formula. Every function has a help page (`help(package = "BOHR")`), and the vignette shows each step on the demo data.

## Reproducing the paper's analyses

`paper/` holds the analysis code of the accompanying manuscript as it was run, organised by Methods section. `paper/README.md` describes the folders, the settings of the final analysis, how the package relates to these scripts, and the data they need; the `run.sh` of each folder lists its commands in the order they ran. The GTEx data are available under controlled access through dbGaP (phs000424). `workflow/parity/` compares the package with the stored results of the paper's pipeline.

## License

MIT
