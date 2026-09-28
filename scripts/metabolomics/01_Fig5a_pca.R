# =============================================================================
# Script:  01_Fig5a_pca.R
# Purpose: PCA by condition (Mock vs Inoculated) on the significant
#          differentially accumulated metabolite (DAM) features - one point
#          per sample, features Pareto-scaled (centered, divided by sqrt(SD)),
#          colored/shaped by condition.
#
#          Style notes kept from the original script:
#          - Colors follow the C. melo RNA-seq script's palette convention
#            (Mock/Inoculated from viridis).
#
# Input:   data/metabolomics/15_Metabolomics_Significant.xlsx (sheet "Significant")
# Output:  results/metabolomics/pca/Metabo_Significant_PCA_condition.{png,pdf,svg}
# Usage:   Rscript scripts/metabolomics/01_Fig5a_pca.R
#          (run from the project root; see data/README.md to obtain inputs)
# =============================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(ggrepel)
  library(viridis)
  library(svglite)
})

############################################################
### Helper functions
############################################################

make_dir <- function(path) {
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  path
}

############################################################
### Publication-style theme reused across metabolomics plots
############################################################

theme_metabo_publication <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      axis.title = element_text(size = 12, face = "bold", color = "black"),
      axis.text = element_text(size = 10, color = "black"),
      axis.line = element_line(linewidth = 0.5, color = "black"),
      axis.ticks = element_line(linewidth = 0.5, color = "black"),
      legend.position = "right",
      legend.title = element_text(size = 9, face = "bold"),
      legend.text = element_text(size = 8),
      legend.key.height = unit(0.35, "cm"),
      legend.key.width = unit(0.35, "cm"),
      plot.title = element_blank(),
      plot.margin = margin(5, 5, 5, 5)
    )
}

plot_pca <- function(
    pca_data,
    percent_var,
    color_mapping,
    shape_mapping,
    color_title,
    shape_title,
    filename,
    width = 12,
    height = 5,
    dpi = 300,
    additional_outputs = list()
) {
  p <- ggplot(
    pca_data,
    aes(
      x = PC1,
      y = PC2,
      color = .data[[color_mapping$column]],
      shape = .data[[shape_mapping$column]],
      label = sample
    )
  ) +
    geom_point(size = 3, alpha = 0.9) +
    geom_text_repel(
      size = 3,
      max.overlaps = 20,
      box.padding = 0.3,
      point.padding = 0.2,
      segment.color = "grey70",
      segment.size = 0.3,
      show.legend = FALSE
    ) +
    scale_color_manual(name = color_title, values = color_mapping$values) +
    scale_shape_manual(name = shape_title, values = shape_mapping$values) +
    scale_x_continuous(expand = expansion(mult = 0.02)) +
    scale_y_continuous(expand = expansion(mult = 0.02)) +
    labs(
      x = paste0("PC1 (", percent_var[1], "%)"),
      y = paste0("PC2 (", percent_var[2], "%)")
    ) +
    theme_metabo_publication()

  ggsave(
    filename = filename,
    plot = p,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    limitsize = FALSE
  )

  if (length(additional_outputs) > 0) {
    for (output in additional_outputs) {
      ggsave(
        filename = output$filename,
        plot = p,
        width = if (!is.null(output$width)) output$width else width,
        height = if (!is.null(output$height)) output$height else height,
        units = if (!is.null(output$units)) output$units else "in",
        dpi = if (!is.null(output$dpi)) output$dpi else dpi,
        limitsize = FALSE
      )
    }
  }
}

############################################################
### Data reading: significant DAM features (samples x features)
############################################################

read_significant_features <- function(input_file, time_levels) {
  if (!file.exists(input_file)) {
    stop("Input file not found: ", input_file)
  }

  df <- readxl::read_excel(input_file, sheet = "Significant")

  sample_header_clean <- sub("/.*$", "", names(df))
  sample_col_idx <- which(str_detect(sample_header_clean, "^[0-9]+h_[MI]_R[123]$"))

  if (length(sample_col_idx) == 0) {
    stop("No sample columns were detected in: ", input_file)
  }

  sample_names <- sample_header_clean[sample_col_idx]

  feature_matrix <- as.data.frame(lapply(df[, sample_col_idx], as.numeric), check.names = FALSE)
  rownames(feature_matrix) <- make.unique(as.character(df$ID))

  sample_feature_matrix <- t(as.matrix(feature_matrix))
  rownames(sample_feature_matrix) <- sample_names

  sampleinfo_metabo <- data.frame(sample = sample_names, stringsAsFactors = FALSE) %>%
    tidyr::separate(sample, into = c("time_point", "condition", "replicate"), sep = "_", remove = FALSE)

  if (anyNA(sampleinfo_metabo$time_point) || anyNA(sampleinfo_metabo$condition) || anyNA(sampleinfo_metabo$replicate)) {
    stop("Sample names must follow the pattern <time>h_<condition>_<replicate> in: ", input_file)
  }

  sampleinfo_metabo$time_point <- factor(sampleinfo_metabo$time_point, levels = time_levels)
  sampleinfo_metabo$condition <- factor(sampleinfo_metabo$condition, levels = c("M", "I"))
  sampleinfo_metabo$replicate <- factor(sampleinfo_metabo$replicate, levels = c("R1", "R2", "R3"))
  sampleinfo_metabo$condition_long <- factor(
    sampleinfo_metabo$condition,
    levels = c("M", "I"),
    labels = c("Mock", "Inoculated")
  )

  if (any(is.na(sampleinfo_metabo$time_point)) || any(is.na(sampleinfo_metabo$condition_long))) {
    stop("Unexpected time points or conditions found in: ", input_file)
  }

  rownames(sampleinfo_metabo) <- sampleinfo_metabo$sample
  sampleinfo_metabo <- sampleinfo_metabo[rownames(sample_feature_matrix), , drop = FALSE]

  list(
    input_file = input_file,
    sample_feature_matrix = sample_feature_matrix,
    sampleinfo_metabo = sampleinfo_metabo,
    feature_count = ncol(sample_feature_matrix),
    sample_count = nrow(sample_feature_matrix)
  )
}

############################################################
### Pareto scaling (per feature: center, then divide by sqrt(SD))
############################################################

pareto_scale_features <- function(sample_feature_matrix) {
  feature_means <- colMeans(sample_feature_matrix, na.rm = TRUE)
  feature_sds <- apply(sample_feature_matrix, 2, sd, na.rm = TRUE)
  matrix_centered <- sweep(sample_feature_matrix, 2, feature_means, "-")
  sweep(matrix_centered, 2, sqrt(feature_sds), "/")
}

############################################################
### PCA by condition
############################################################

analyze_pca_by_condition <- function(dataset, results_dir, condition_colors) {
  message(
    "Processing PCA (by condition) | samples: ", dataset$sample_count,
    " | features: ", dataset$feature_count,
    " | source: ", dataset$input_file
  )

  processed_matrix <- pareto_scale_features(dataset$sample_feature_matrix)

  pca_res <- prcomp(processed_matrix, center = FALSE, scale. = FALSE)
  pca_data <- as.data.frame(pca_res$x[, 1:2, drop = FALSE])
  pca_data$PC2 <- -pca_data$PC2 # PCA sign is arbitrary; flipped to match the reference figure orientation
  pca_data$sample <- rownames(pca_data)
  pca_data <- left_join(pca_data, dataset$sampleinfo_metabo, by = "sample")

  percent_var <- round(100 * (pca_res$sdev^2 / sum(pca_res$sdev^2))[1:2])

  plot_pca(
    pca_data = pca_data,
    percent_var = percent_var,
    color_mapping = list(column = "condition_long", values = condition_colors),
    shape_mapping = list(column = "condition_long", values = c(Mock = 17, Inoculated = 16)),
    color_title = "Condition",
    shape_title = "Condition",
    filename = file.path(results_dir, "Metabo_Significant_PCA_condition.png"),
    width = 12,
    height = 5,
    additional_outputs = list(
      list(
        filename = file.path(results_dir, "Metabo_Significant_PCA_condition.pdf"),
        width = 12,
        height = 5
      ),
      list(
        filename = file.path(results_dir, "Metabo_Significant_PCA_condition.svg"),
        width = 12,
        height = 5
      )
    )
  )

  message(
    "Finished | samples: ", dataset$sample_count,
    " | features: ", dataset$feature_count,
    " | PC1: ", percent_var[1], "% | PC2: ", percent_var[2], "%"
  )

  invisible(pca_data)
}

############################################################
### Run workflow
############################################################

run_metabo_workflow <- function(project_dir) {
  project_dir <- normalizePath(project_dir, winslash = "/", mustWork = TRUE)

  data_dir <- file.path(project_dir, "data", "metabolomics")
  results_dir <- make_dir(file.path(project_dir, "results", "metabolomics", "pca"))

  time_levels <- c("12h", "24h", "36h", "48h", "60h", "72h", "84h", "96h", "108h", "120h", "132h", "144h")

  cmelo_green <- viridis::viridis(10, option = "D")[8]
  cmelo_inoculated <- viridis::viridis(10, option = "D")[4]

  condition_colors <- c(
    Mock = cmelo_green,
    Inoculated = cmelo_inoculated
  )

  input_file <- file.path(data_dir, "15_Metabolomics_Significant.xlsx")
  dataset <- read_significant_features(input_file, time_levels)

  analyze_pca_by_condition(
    dataset = dataset,
    results_dir = results_dir,
    condition_colors = condition_colors
  )

  invisible(NULL)
}

############################################################
### Script entry point
### Assumes the working directory is the project root (see Usage in the
### header above), consistent with the other scripts in this repository.
############################################################

if (sys.nframe() == 0) {
  run_metabo_workflow(project_dir = ".")
}
