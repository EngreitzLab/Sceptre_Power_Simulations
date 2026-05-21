# Script to create a sceptre object based off some simulated counts for downstream power simulations

### CREATE DEBUG FILES =======================================================

# Saving image for debugging
save.image("RDA_objects/create_simulated_sceptre_object.rda")
message("Saved Image")
# stop("Manually Stopped Program after Saving Image")

# Opening log file to collect all messages, warnings and errors
message("Opening log file")
log <- file(snakemake@log[[1]], open = "wt")
sink(log)
sink(log, type = "message")

### LOADING FILES ============================================================

# Install Sceptre only if it is not already available in the environment
if (!requireNamespace("sceptre", quietly = TRUE)) {
  message("Installing Sceptre")
  devtools::install_github("katsevich-lab/sceptre")
  message("Sceptre installation complete")
}

# Load in the necessary packages
message("Loading packages")
suppressPackageStartupMessages({
  library(sceptre)
  library(SingleCellExperiment)
  library(tidyverse)
  library(Matrix)
  source(file.path(snakemake@scriptdir, "R_functions/differential_expression_fun.R"))
  source(file.path(snakemake@scriptdir, "R_functions/power_simulations_fun.R"))
  source(file.path(snakemake@scriptdir, "R_functions/simulate_perturbations.R"))
})


# Load inputs
simulated_sce_disp <- readRDS(snakemake@input$simulated_sce_disp)
grna_target_data_frame <- read_tsv(snakemake@input$grna_target_data_frame)
discovery_pairs <- read_tsv(snakemake@input$discovery_pairs)
raw_count_summary <- metadata(simulated_sce_disp)[["raw_count_summary"]]
if (is.null(raw_count_summary) ||
    is.null(raw_count_summary$response_n_nonzero) ||
    is.null(raw_count_summary$response_n_umis)) {
  stop("simulated_sce_disp is missing raw_count_summary metadata. ",
       "Rerun the fit_dispersions rule before creating the sceptre object.")
}

### CREATE PLACEHOLDER COUNTS ===============================================

# The downstream power-analysis rule replaces this template response matrix
# with simulated counts for each perturbation and replicate. Keeping the
# template empty avoids a dense genes-by-cells simulation in this setup rule.
cell_ids <- colnames(simulated_sce_disp)
if (is.null(cell_ids)) {
  cell_ids <- paste0("cell", seq_len(ncol(simulated_sce_disp)))
  colnames(simulated_sce_disp) <- cell_ids
}
result_matrix <- new(
  "dgRMatrix",
  p = integer(nrow(simulated_sce_disp) + 1L),
  j = integer(0),
  x = numeric(0),
  Dim = as.integer(c(nrow(simulated_sce_disp), ncol(simulated_sce_disp))),
  Dimnames = list(rownames(simulated_sce_disp), cell_ids)
)
message("Created sparse placeholder response matrix with dimensions ",
        nrow(result_matrix), " genes x ", ncol(result_matrix), " cells.")
message("Placeholder response matrix object size: ",
        format(object.size(result_matrix), units = "auto"))


### CREATE SCEPTRE OBJECT ==================================================

# Initialize object
sceptre_object <- import_data(
  response_matrix = result_matrix,
  grna_matrix = assay(altExp(simulated_sce_disp, "grna_perts"), "perts"), 
  grna_target_data_frame = grna_target_data_frame,
  moi = "high"
)


### RESAMPLE THE COVARIATES ================================================

# Calculate the number of response and the number of umis for each cell
response_n_nonzero <- raw_count_summary$response_n_nonzero
response_n_umis <- raw_count_summary$response_n_umis

# Sample the covariates with replacement from the true covariates
# Covariate data frame
sceptre_object@covariate_data_frame$response_n_nonzero <- sample(response_n_nonzero, size = ncol(result_matrix), replace = TRUE)
sceptre_object@covariate_data_frame$response_n_umis <- sample(response_n_umis, size = ncol(result_matrix), replace = TRUE)

### CORRECT ERROR IN COVARIATES ============================================

# Because we have ~1 gRNA per column, we have to add 1 to grna_n_nonzero and grna_n_umis (because the log is taken)
sceptre_object@covariate_data_frame$grna_n_nonzero <- sceptre_object@covariate_data_frame$grna_n_nonzero + 1
sceptre_object@covariate_data_frame$grna_n_umis <- sceptre_object@covariate_data_frame$grna_n_umis + 1

# We have to set the formulat to not include grna_n_nonzero
# grna_n_nonzero and grna_n_umis are not linearly independent, so they can't both be used as covariates
formula <- formula(~ log(response_n_nonzero) + log(response_n_umis))


### OTHER SCEPTRE PARAMETERS ===============================================

# Set the analysis parameters
sceptre_object <- set_analysis_parameters(
  sceptre_object = sceptre_object,
  discovery_pairs = discovery_pairs,
  side = "left",
  grna_integration_strategy = "union",
  control_group = "complement",
  formula_object = formula,
  resampling_mechanism = "permutations", 
  multiple_testing_method = "BH",
  multiple_testing_alpha = 0.05,
  resampling_approximation = "skew_normal"
)

# Assign gRNAs
sceptre_object <- assign_grnas(
  sceptre_object = sceptre_object,
  method = "thresholding",
  threshold = 1
)


### SAVE OUTPUT =============================================================

# save simulation output
message("Saving output to file.")
saveRDS(sceptre_object, snakemake@output$simulated_sceptre_object)

# close log file connection
message("Closing log file connection")
sink()
sink(type = "message")
close(log)
