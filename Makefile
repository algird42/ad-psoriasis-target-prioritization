# Reproduce the analysis end to end. Requires: conda env from environment.yml (activated), R >= 4.3 with the
# packages in R-packages.txt, config.yaml (copy config.example.yaml) pointing to a data directory with ~80 GB free.
# Heavy steps run under scripts/run_limited.sh (systemd user scope, 6 GB cap; set MEM_MAX to change).
# The cap needs systemd; elsewhere set RUN= (empty) to run without it: `make all RUN=`.
RUN ?= scripts/run_limited.sh
PY  ?= python
LBF := $(shell grep -o 'QTD[0-9]*\.lbf_variable' data/manifest.txt | sed 's/\.lbf_variable//')

.PHONY: all data genetics coloc expression mr druggability pqtl spatial score report clean-results
all: genetics coloc expression mr druggability pqtl spatial score report

data:                       ## download all public inputs (~76 GB) + FinnGen pQTL windows; extract Xenium files
	bash scripts/download/dl_list.sh data/manifest.txt
	bash scripts/download/finngen_pqtl.sh
	$(PY) scripts/download/extract_xenium.py

genetics:                   ## 01-02: FinnGen loci, CLPP screen (first pass)
	$(RUN) $(PY) scripts/01_loci.py
	$(RUN) $(PY) scripts/02_coloc_clpp.py

coloc:                      ## 03-04: coloc.bf_bf on SuSiE lbf, per eQTL dataset
	$(RUN) $(PY) scripts/03a_prep_gwas_lbf.py
	for ds in $(LBF); do $(RUN) $(PY) scripts/03b_prep_eqtl_lbf.py $$ds && $(RUN) Rscript scripts/03c_coloc_bf_bf.R $$ds || exit 1; done
	$(RUN) $(PY) scripts/04_summarize_coloc_v2.py

expression:                 ## 05: single-cell skin atlases
	$(RUN) $(PY) scripts/05_scrna_expression.py

mr:                         ## 06: cis-MR (UKB-PPP / deCODE supplementary instruments -> FinnGen)
	$(RUN) $(PY) scripts/06_cis_mr.py

druggability:               ## 07: Open Targets + gnomAD (network; responses cached in results/api_cache)
	$(RUN) $(PY) scripts/07_druggability.py

pqtl:                       ## 08: pQTL x GWAS colocalisation (FinnGen Olink / SomaScan)
	$(RUN) Rscript scripts/08_coloc_pqtl.R

spatial:                    ## 09: Visium, replication, CosMx, Xenium, merge + maps, deconvolution (NNLS, RCTD)
	$(RUN) $(PY) scripts/09_spatial_visium.py
	$(RUN) $(PY) scripts/09_spatial_visium_repl.py
	$(RUN) $(PY) scripts/09_spatial_cosmx.py
	$(RUN) $(PY) scripts/09_spatial_xenium.py
	$(RUN) $(PY) scripts/09_spatial_summary.py
	$(RUN) $(PY) scripts/09_spatial_deconv.py
	$(RUN) $(PY) scripts/09_spatial_rctd_prep.py
	$(RUN) Rscript scripts/09d_deconv_rctd.R 1
	$(RUN) $(PY) scripts/09_spatial_rctd_compare.py

score:                      ## 10: integrated priority score + sensitivity analysis
	$(RUN) $(PY) scripts/10_scoring.py

report:                     ## Excel workbook with all result tables
	$(RUN) $(PY) scripts/04_summarize_coloc_v2.py
