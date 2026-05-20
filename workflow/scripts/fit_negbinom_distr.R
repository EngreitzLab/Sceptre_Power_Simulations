## Fit negative binomial distributions for each gene using DESeq2

# Saving image for debugging
save.image("RDA_objects/fit_dispersions.rda")
message("Saved Image")
# stop("Manually Stopped Program after Saving Image")

# opening log file to collect all messages, warnings and errors
message("Opening log file")
log <- file(snakemake@log[[1]], open = "wt")
sink(log)
sink(log, type = "message")

# required packages and functions
suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(Matrix)
  source(file.path(snakemake@scriptdir, "R_functions/power_simulations_fun.R"))
})

# load prepared input data stored in SingleCellExperiment object
message("Loading input data.")
response_matrix <- readRDS(snakemake@input$raw_counts)
colnames(response_matrix) <- NULL
simulated_sce <- readRDS(snakemake@input$simulated_sce)

if (!inherits(response_matrix, "sparseMatrix")) {
  stop("raw_counts.rds must be a sparse Matrix object, such as dgRMatrix or dgCMatrix. ",
       "A dense 20k gene x 200k cell matrix is too large for this pipeline.")
}

message("raw_counts class: ", paste(class(response_matrix), collapse = ", "))
message("raw_counts dimensions: ", nrow(response_matrix), " genes x ", ncol(response_matrix), " cells.")
message("raw_counts object size: ", format(object.size(response_matrix), units = "auto"))
if ("x" %in% slotNames(response_matrix)) {
  message("raw_counts stored nonzero values: ", length(response_matrix@x))
}

# Calculate total_umis and detected_genes for Deseq2 object creation
coldata <- data.frame(
  total_umis = colSums(response_matrix),
  detected_genes = colSums(response_matrix != 0)
)
average_expression_all_cells <- rowMeans(response_matrix)

fit_method <- snakemake@params$dispersion_fit_method
if (is.null(fit_method)) {
  fit_method <- "moments"
}
fit_method <- match.arg(fit_method, c("moments", "deseq2"))
max_cells_for_dispersion <- snakemake@params$max_cells_for_dispersion
fit_seed <- snakemake@params$dispersion_fit_seed

if (fit_method == "deseq2") {
  if (!is.null(max_cells_for_dispersion) &&
      !is.na(max_cells_for_dispersion) &&
      max_cells_for_dispersion > 0 &&
      ncol(response_matrix) > max_cells_for_dispersion) {
    set.seed(fit_seed)
    fit_cell_idx <- sort(sample.int(ncol(response_matrix), max_cells_for_dispersion))
    message("Subsampling ", length(fit_cell_idx), " of ", ncol(response_matrix),
            " cells for DESeq2 dispersion fitting.")
    response_matrix_fit <- response_matrix[, fit_cell_idx, drop = FALSE]
    coldata_fit <- coldata[fit_cell_idx, , drop = FALSE]
  } else {
    response_matrix_fit <- response_matrix
    coldata_fit <- coldata
  }
  if (exists("fit_cell_idx")) {
    rm(response_matrix)
    gc()
  }
  dense_gib <- as.numeric(nrow(response_matrix_fit)) * as.numeric(ncol(response_matrix_fit)) * 8 / 1024^3
  message("DESeq2 will densify the fit matrix; dense matrix alone is approximately ",
          round(dense_gib, 2), " GiB before DESeq2 copies.")
  message("Estimate dispersion using DESeq2:")
  sce <- fit_negbinom_deseq2(response_matrix_fit,
                             simulated_sce,
                             coldata_fit,
                             size_factors = "poscounts",
                             fit_type = "parametric",
                             disp_type = "dispersion")
} else {
  message("Estimating dispersion with sparse method-of-moments.")
  sce <- fit_negbinom_moments(response_matrix, simulated_sce, coldata)
}

metadata(sce)[["raw_count_summary"]] <- list(
  response_n_nonzero = coldata$detected_genes,
  response_n_umis = coldata$total_umis,
  average_expression_all_cells = average_expression_all_cells
)


# save output sce to file
saveRDS(sce, file = snakemake@output$simulated_sce_disp)

# close log file connection
sink()
sink(type = "message")
close(log)


