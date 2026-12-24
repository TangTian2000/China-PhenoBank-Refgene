

library(ggplot2)

pca_func <- function(exprMat, metaMat,
                     center = FALSE,
                     title_text = NULL,
                     show_legend = "right") {
  metaMat <- as.data.frame(metaMat)
  if (!all(c("id", "sample", "lib") %in% colnames(metaMat))) {
    stop("Metadata must contain the columns id, sample and lib.")
  }

  metaMat$id <- as.character(metaMat$id)
  if (anyNA(metaMat$id) || anyDuplicated(metaMat$id)) {
    stop("Metadata IDs must be unique and non-missing.")
  }
  if (is.null(colnames(exprMat))) {
    stop("Expression matrix columns must be named with sample IDs.")
  }

  idx <- match(colnames(exprMat), metaMat$id)
  if (anyNA(idx)) {
    stop(
      "Expression sample IDs missing from the metadata: ",
      paste(colnames(exprMat)[is.na(idx)], collapse = ", ")
    )
  }
  metaMat <- metaMat[idx, , drop = FALSE]

  if (!all(vapply(as.data.frame(exprMat), is.numeric, logical(1)))) {
    stop("All expression columns must be numeric.")
  }
  exprMat <- as.matrix(exprMat)
  if (ncol(exprMat) < 3) {
    stop("At least three samples are required for the PC1 versus PC2 plot.")
  }

  sample_colors <- c(
    "D5" = "#4ac4d6",
    "D6" = "#7dc9a7",
    "F7" = "#EAC56B",
    "M8" = "#f36947"
  )
  sample_group <- as.character(metaMat$sample)
  lib_group <- as.character(metaMat$lib)

  if (anyNA(sample_group) || any(!sample_group %in% names(sample_colors))) {
    stop("Each sample must be labelled D5, D6, F7 or M8.")
  }
  if (anyNA(lib_group) || any(lib_group == "")) {
    stop("Batch labels (lib) must be non-missing and non-empty.")
  }

  lib_levels <- sort(unique(lib_group))
  shape_pool <- c(
    16, 17, 15, 18,
    0, 1, 2, 5, 6, 7, 8,
    3, 4, 9, 10, 11, 12, 13, 14,
    19, 20, 21, 22, 23, 24, 25,
    utf8ToInt(paste0(c(LETTERS, letters, 0:9), collapse = ""))
  )
  if (length(lib_levels) > length(shape_pool)) {
    stop("The plotting symbols support up to 88 distinct batches.")
  }
  lib_shapes <- setNames(shape_pool[seq_along(lib_levels)], lib_levels)

  keep_finite <- rowSums(!is.finite(exprMat)) == 0
  exprMat <- exprMat[keep_finite, , drop = FALSE]
  gene_var <- apply(exprMat, 1, var)
  exprMat <- exprMat[gene_var > 0, , drop = FALSE]

  if (nrow(exprMat) < 2) {
    stop("Fewer than two genes remain after filtering.")
  }
  message(
    "PCA input: ", nrow(exprMat), " genes, ", ncol(exprMat), " samples, ",
    length(lib_levels), " batches."
  )

  pca_result <- prcomp(
    t(exprMat),
    center = center,
    scale. = FALSE
  )
  pcs <- data.frame(
    id = metaMat$id,
    PC1 = pca_result$x[, 1],
    PC2 = pca_result$x[, 2],
    Sample = factor(sample_group, levels = c("D5", "D6", "F7", "M8")),
    Lib = factor(lib_group, levels = lib_levels)
  )

  var_prop <- pca_result$sdev^2 / sum(pca_result$sdev^2)
  pc1_pct <- 100 * var_prop[1]
  pc2_pct <- 100 * var_prop[2]

  weighted_pcs <- sweep(
    as.matrix(pcs[, c("PC1", "PC2")]),
    2, sqrt(var_prop[1:2]), "*"
  )
  d2 <- as.matrix(dist(weighted_pcs))^2
  same_group <- outer(
    as.character(pcs$Sample),
    as.character(pcs$Sample),
    "=="
  )

  upper <- upper.tri(d2)
  between_pairs <- upper & !same_group
  within_pairs <- upper & same_group
  if (!any(between_pairs) || !any(within_pairs)) {
    stop("SNR requires at least two materials and a within-material replicate pair.")
  }
  signal <- mean(d2[between_pairs])
  noise <- mean(d2[within_pairs])
  if (noise <= 0) {
    stop("Within-material variation is zero. A finite SNR cannot be calculated.")
  }
  snr_db <- 10 * log10(signal / noise)

  ggplot(pcs, aes(x = PC1, y = PC2, colour = Sample, shape = Lib)) +
    geom_point(size = 3.5, stroke = 1, alpha = 0.95) +
    scale_colour_manual(values = sample_colors) +
    scale_shape_manual(values = lib_shapes) +
    labs(
      title = title_text,
      subtitle = sprintf(
        "SNR = %.1f (%s)",
        snr_db,
        format(nrow(exprMat), big.mark = ",", scientific = FALSE, trim = TRUE)
      ),
      x = sprintf("PC1 (%.0f%%)", pc1_pct),
      y = sprintf("PC2 (%.0f%%)", pc2_pct),
      colour = "Reference Material",
      shape = "Batch"
    ) +
    theme_classic(base_size = 14) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 13),
      axis.title = element_text(colour = "black"),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      legend.title = element_text(face = "bold"),
      legend.position = show_legend,
      legend.box = "vertical",
      legend.box.just = "left",
      legend.key.height = grid::unit(0.55, "cm"),
      aspect.ratio = 1
    ) +
    guides(
      colour = guide_legend(
        order = 1,
        ncol = 2,
        override.aes = list(shape = 16, size = 4, alpha = 1)
      ),
      shape = guide_legend(
        order = 2,
        ncol = ceiling(length(lib_levels) / 10),
        override.aes = list(colour = "black", size = 3.5, alpha = 1)
      )
    )
}

args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (length(args) > 2) {
  stop("Usage: Rscript Fig2_e.R [input_dir] [output_dir]")
}
input_dir <- if (length(args) >= 1) args[1] else "data"

expr_path <- file.path(input_dir, "Quartet_Phase1_log2FPKM.rds")
meta_path <- file.path(input_dir, "Quartet_Phase1_meta_log2FPKM.rds")
for (path in c(expr_path, meta_path)) {
  if (!file.exists(path)) {
    stop("Missing input file: ", path, ". See README.md for input requirements.")
  }
}

p <- pca_func(
  exprMat = readRDS(expr_path),
  metaMat = readRDS(meta_path),
  center = TRUE,
  show_legend = "right"
)

if (interactive()) print(p)

if (length(args) == 2L) {
  dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
  for (ext in c("png", "pdf")) {
    ggsave(file.path(args[2], paste0("Figure2e.", ext)), plot = p,
           width = 8, height = 6, dpi = 300, bg = "white",
           device = if (ext == "pdf") grDevices::cairo_pdf else ragg::agg_png)
  }
}
