## all           : clean saved results and get results to populate report
all: clean cor_poisson report figures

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


## figures       : collect the manuscript figure files, under manuscript names, into one zip
# Run after cor_poisson and report, which write the files. Each cp fails loudly if its file is missing.
figures:
ifeq ($(TRIAL),$(filter $(TRIAL), iliad_ib202p))
	rm -rf output/$(TRIAL)/manuscript_figures && mkdir -p output/$(TRIAL)/manuscript_figures
	cp output/$(TRIAL)/C0iliad_ib202p_PPAI/ppai_pairs_assembled.pdf output/$(TRIAL)/manuscript_figures/Fig1.pdf
	cp output/$(TRIAL)/C0iliad_ib202p_PPAI/ppai_pc1_boxplots.png output/$(TRIAL)/manuscript_figures/Fig2.png
	cp output/$(TRIAL)/C0iliad_ib202p_PPAI/hr_forest_log_BPZE1_PBO.pdf output/$(TRIAL)/manuscript_figures/Fig3.pdf
	cp output/$(TRIAL)/C0iliad_ib202p_PPAI/ppai_marker_boxplots.png output/$(TRIAL)/manuscript_figures/Fig4.png
	cp output/$(TRIAL)/C0iliad_ib202p_PPAI/ppai_pc1_loadings.png output/$(TRIAL)/manuscript_figures/FigS1.png
	cp output/$(TRIAL)/C0iliad_ib202p_PPAI/hr_forest_log_BPZE12.pdf output/$(TRIAL)/manuscript_figures/FigS2A.pdf
	cp output/$(TRIAL)/C0iliad_ib202p_PPAI/hr_forest_log_PBO2.pdf output/$(TRIAL)/manuscript_figures/FigS2B.pdf
	cp output/$(TRIAL)/C0iliad_ib202p_PPAI/hr_forest_log_BPZE13.pdf output/$(TRIAL)/manuscript_figures/FigS3A.pdf
	cp output/$(TRIAL)/C0iliad_ib202p_PPAI/hr_forest_log_PBO3.pdf output/$(TRIAL)/manuscript_figures/FigS3B.pdf
	rm -f manuscript_figures_$(TRIAL)_$$(date +%Y%m%d).zip
	cd output/$(TRIAL)/manuscript_figures && (zip -q ../../../manuscript_figures_$(TRIAL)_$$(date +%Y%m%d).zip * || python3 -m zipfile -c ../../../manuscript_figures_$(TRIAL)_$$(date +%Y%m%d).zip *)
	@echo "wrote manuscript_figures_$(TRIAL)_$$(date +%Y%m%d).zip"
endif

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
.PHONY: help clean cor_poisson report figures
