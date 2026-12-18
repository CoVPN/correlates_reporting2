# Reproduce ILiAD phase 2 correlates results

**Setup**
- Use R 4.4

- Download and unzip the release
https://github.com/CoVPN/correlates_reporting2/archive/refs/tags/2.2.9.zip
- The cor_poisson module is its own renv project. Its package versions are recorded in cor_poisson/renv.lock, and the repo-level renv.lock is not used for this analysis. With the renv package installed, run the following commands to install the package dependencies:
```{bash}
cd cor_poisson
Rscript --no-init-file -e "renv::activate()"
Rscript -e "renv::restore(prompt = FALSE)"
```
  The first command creates cor_poisson/renv/activate.R, which is not part of the release. It has to be run with --no-init-file because cor_poisson/.Rprofile sources that file, and Rscript stops with an error while it is missing.
- Open config.yml in an editor, look for iliad_ib202p, and modify the line below to point to the local copy of analysis-ready data file.

**Analysis**
- This produces three pdfs: correlates_cor_poisson_iliad_ib202p_{datestring}.pdf, posthoc_analyses_{datestring}.pdf, and comparative_immunogenicity_{datestring}.pdf. It also produces manuscript_figures_iliad_ib202p_{datestring}.zip, which holds the figure files of the manuscript and its supplement under their manuscript names. The figures are used as the code writes them, with no editing afterwards.
```{bash}
export TRIAL=iliad_ib202p
cd cor_poisson
make 
```

**Mapping between manuscript TLFs and reports**

| Manuscript | Report | File in the figures zip |
|------------|--------|-------------------------|
| Table 1    | posthoc_analyses_20261217.pdf, Table 2.1 | |
| Table 2    | posthoc_analyses_20261217.pdf, Table 5.2 | |
| Table 3    | posthoc_analyses_20261217.pdf, Table 6.2 | |
| Figure 1   | comparative_immunogenicity_20261217.pdf, Figure 4.10 | Fig1.pdf |
| Figure 2   | posthoc_analyses_20261217.pdf, Figure 5.3 | Fig2.png |
| Figure 3   | correlates_cor_poisson_iliad_ib202p_20261217.pdf, Figure 1.13 | Fig3.pdf |
| Figure 4   | posthoc_analyses_20261217.pdf, Figure 6.1 | Fig4.png |
| Table S1   | posthoc_analyses_20261217.pdf, Table 5.3 | |
| Figure S1  | posthoc_analyses_20261217.pdf, Figure 5.1 | FigS1.png |
| Figure S2  | correlates_cor_poisson_iliad_ib202p_20261217.pdf: A) Figure 1.5; B) Figure 1.11 | FigS2A.pdf, FigS2B.pdf |
| Figure S3  | correlates_cor_poisson_iliad_ib202p_20261217.pdf: A) Figure 1.6; B) Figure 1.12 | FigS3A.pdf, FigS3B.pdf |
