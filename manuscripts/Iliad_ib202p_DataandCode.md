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
- This produces three pdfs: correlates_cor_poisson_iliad_ib202p_{datestring}.pdf, posthoc_analyses_{datestring}.pdf, and comparative_immunogenicity_{datestring}.pdf:
```{bash}
export TRIAL=iliad_ib202p
cd cor_poisson
make 
```

**Mapping between manuscript TLFs and reports**

| Manuscript | Report |
|------------|--------|
| Table 1    | posthoc_analyses_20261214.pdf, Table 2.1 |
| Table 2    | posthoc_analyses_20261214.pdf, Table 5.2 |
| Table 3    | posthoc_analyses_20261214.pdf, Table 6.2 |
| Figure 1   | comparative_immunogenicity_20260514.pdf, Figure 4.1-4.4 |
| Figure 2   | posthoc_analyses_20261214.pdf, Figure 5.3 |
| Figure 3   | correlates_cor_poisson_iliad_ib202p_20261214.pdf: A) Figure 1.2; B) Figure 1.8 |
| Figure 4   | posthoc_analyses_20261214.pdf, Figure 6.1 |
| Table S1   | posthoc_analyses_20261214.pdf, Table 5.3 |
| Figure S1  | posthoc_analyses_20261214.pdf, Figure 5.1 |
| Figure S2  | correlates_cor_poisson_iliad_ib202p_20261214.pdf: A) Figure 1.5; B) Figure 1.11 |
| Figure S3  | correlates_cor_poisson_iliad_ib202p_20261214.pdf: A) Figure 1.6; B) Figure 1.12 |
