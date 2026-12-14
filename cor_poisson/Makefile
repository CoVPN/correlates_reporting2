## all           : clean saved results and get results to populate report
all: clean cor_poisson report

# To run one of the Rscript lines below by hand, copy it to the shell and change $$ to $,
# e.g. output_file='../posthoc_analyses_$(date +%Y%m%d)'.
# In a Makefile $$ stands for a literal $. In the shell $$ is the process ID, so a line pasted
# unchanged writes to a file named like posthoc_analyses_560560(date +%Y%m%d) and the render fails.
report:
	bash _build_chapter.sh
ifeq ($(TRIAL),$(filter $(TRIAL), iliad_ib202p))
	Rscript -e "rmarkdown::render('code/posthoc_analyses.Rmd',           output_file='../posthoc_analyses_$$(date +%Y%m%d)')"
	Rscript -e "rmarkdown::render('code/comparative_immunogenicity.Rmd', output_file='../comparative_immunogenicity_$$(date +%Y%m%d)')"
endif
	#Rscript -e "rmarkdown::render('code/diproperm_run.Rmd',              output_file='../diproperm_run_$$(date +%Y%m%d).pdf')"
	#Rscript code/Plotting_Main_YutongJin.R


## clean         : delete saved bootstrap results
clean:
	rm -rf output/$(TRIAL)/*

## cor_poisson     : create tables and figures
cor_poisson:
ifeq ($(TRIAL),$(filter $(TRIAL), iliad_ib202p))
	Rscript code/cor_poisson_iliad_ib202p.R C0iliad_ib202p_PPAI
	Rscript code/cor_poisson_iliad_ib202p.R C0iliad_ib202p_PPAI_C14only
	#Rscript code/cor_poisson_iliad_ib202p.R C0iliad_ib202p
	#Rscript code/cor_poisson_iliad_ib202p.R C0iliad_ib202p_C14only
endif


# type 'make help' to show all make commands
help: Makefile
	@sed -n 's/^##//p' $<

# define PHONYS
.PHONY: help clean cor_poisson
