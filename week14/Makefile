# Project directories
SRC_DIR  := src
DATA_DIR := data
OUT_DIR  := pdf
RESULTS_DIR := results
DE_SCRIPT   := $(SRC_DIR)/run_deseq2.R
DE_FILE     := $(RESULTS_DIR)/de_results.csv
PCA_DE_PLOT := $(OUT_DIR)/pca_de.pdf
PCA_NON_DE_PLOT := $(OUT_DIR)/pca_non_de.pdf
HEATMAP_SCRIPT  := $(SRC_DIR)/plot_heatmap.R
HEATMAP_DE_PLOT := $(OUT_DIR)/heatmap_de.pdf

# Data URLs (replace with your actual URLs if downloading)
DESIGN_URL ?= https://example.com/path/to/design.csv
COUNT_URL  ?= https://example.com/path/to/gene_counts.csv

# Files
SCRIPT      := $(SRC_DIR)/plot_pca.R
DESIGN_FILE := $(DATA_DIR)/design.csv
COUNT_FILE  := $(DATA_DIR)/gene_counts.csv
PCA_PLOT    := $(OUT_DIR)/pca.pdf

# PCA parameters (override on CLI, e.g. make plot COLOR_BY=batch)
MIN_COUNT ?= 10
FDR       ?= 0.05
COLOR_BY  ?= group
NTOP      ?= 500
WIDTH     ?= 9
HEIGHT    ?= 6

#heatmap parameters
Z_LIMIT         ?= 2
TOP_N           ?= 0

.PHONY: all setup download plot de plot-de plot-non-de heatmap-de clean clean-all help

all: $(PCA_PLOT)

help:
	@echo "Targets:"
	@echo "  make all        - Download data (if missing) and generate PCA plot"
	@echo "  make setup      - Create src/, data/, and pdf/ directories"
	@echo "  make download   - Download design and count matrix files"
	@echo "  make plot       - Run $(SCRIPT) to generate $(PCA_PLOT)"
	@echo "  make clean      - Remove generated plots"
	@echo "  make clean-all  - Remove generated plots and downloaded data"

setup:
	mkdir -p $(SRC_DIR) $(DATA_DIR) $(OUT_DIR)

download: $(DESIGN_FILE) $(COUNT_FILE)

$(DESIGN_FILE):
	mkdir -p $(@D)
	curl -fSL "$(DESIGN_URL)" -o $@

$(COUNT_FILE):
	mkdir -p $(@D)
	curl -fSL "$(COUNT_URL)" -o $@

plot: $(PCA_PLOT)

$(PCA_PLOT): $(SCRIPT) $(DESIGN_FILE) $(COUNT_FILE)
	mkdir -p $(@D)
	Rscript $(SCRIPT) \
		--design_file $(DESIGN_FILE) \
		--count_file $(COUNT_FILE) \
		--output $@ \
		--mincount $(MIN_COUNT) \
		--fdr $(FDR) \
		--color_by $(COLOR_BY) \
		--ntop $(NTOP) \
		--width $(WIDTH) \
		--height $(HEIGHT)
		
de: $(DE_FILE)

$(DE_FILE): $(DE_SCRIPT) $(DESIGN_FILE) $(COUNT_FILE)
	mkdir -p $(@D)
	Rscript $(DE_SCRIPT) \
		--design_file $(DESIGN_FILE) \
		--count_file $(COUNT_FILE) \
		--output $@ \
		--mincount $(MIN_COUNT) \
		--fdr $(FDR)

plot-de: $(PCA_DE_PLOT)

$(PCA_DE_PLOT): $(SCRIPT) $(DESIGN_FILE) $(DE_FILE)
	mkdir -p $(@D)
	Rscript $(SCRIPT) \
		--design_file $(DESIGN_FILE) \
		--count_file $(DE_FILE) \
		--output $@ \
		--mincount $(MIN_COUNT) \
		--fdr $(FDR) \
		--color_by $(COLOR_BY) \
		--ntop $(NTOP) \
		--width $(WIDTH) \
		--height $(HEIGHT)

plot-non-de: $(PCA_NON_DE_PLOT)

$(PCA_NON_DE_PLOT): $(SCRIPT) $(DESIGN_FILE) $(DE_FILE)
	mkdir -p $(@D)
	Rscript $(SCRIPT) \
		--design_file $(DESIGN_FILE) \
		--count_file $(DE_FILE) \
		--output $@ \
		--mincount $(MIN_COUNT) \
		--fdr $(FDR) \
		--invert \
		--color_by $(COLOR_BY) \
		--ntop $(NTOP) \
		--width $(WIDTH) \
		--height $(HEIGHT)

heatmap-de: $(HEATMAP_DE_PLOT)

$(HEATMAP_DE_PLOT): $(HEATMAP_SCRIPT) $(DESIGN_FILE) $(DE_FILE)
	mkdir -p $(@D)
	Rscript $(HEATMAP_SCRIPT) \
		--design_file $(DESIGN_FILE) \
		--count_file $(DE_FILE) \
		--output $@ \
		--fdr $(FDR) \
		--top $(TOP_N) \
		--color_by $(COLOR_BY) \
		--zlimit $(Z_LIMIT) \
		--width $(WIDTH) \
		--height $(HEIGHT)

clean:
	rm -rf $(OUT_DIR)

clean-all: clean
	rm -rf $(DATA_DIR)
