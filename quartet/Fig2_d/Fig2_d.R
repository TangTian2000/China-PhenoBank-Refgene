library(ggplot2)

args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (length(args) > 2) {
  stop("Usage: Rscript Fig2_d.R [input_dir] [output_dir]")
}
input_dir <- if (length(args) >= 1) args[1] else "data"
input_file <- file.path(input_dir, "Quartet_pcs_29w_HXDL_11Batch_47sample.csv")

if (!file.exists(input_file)) {
  stop("Missing input file: ", input_file, ". See data/README.md.")
}

dat <- read.delim(
  input_file,
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!all(c("0", "1", "Sample_id") %in% names(dat))) {
  stop("Expected a tab-delimited file with columns 0, 1 and Sample_id.")
}

dat$PC1 <- as.numeric(dat[["0"]])
dat$PC2 <- as.numeric(dat[["1"]])

dat$Batch <- sub(
  "^HXDL_W_(P[0-9]+)_.*$",
  "\\1",
  dat$Sample_id
)

dat$Sample <- sub(
  "^HXDL_W_P[0-9]+_([^_]+)_.*$",
  "\\1",
  dat$Sample_id
)

dat$Sample <- factor(
  dat$Sample,
  levels = c("D5", "D6", "F7", "M8")
)

dat$Batch <- factor(
  dat$Batch,
  levels = sort(unique(dat$Batch))
)

sample_colors <- c(
  "D5" = "#4ac4d6",
  "D6" = "#7dc9a7",
  "F7" = "#EAC56B",
  "M8" = "#f36947"
)

batch_shapes <- setNames(
  c(16, 17, 15, 18, 0, 1, 2, 5, 6, 7, 8),
  levels(dat$Batch)
)

snr_value <- 26.5
pc1_pct <- 14.47
pc2_pct <- 13.08

p <- ggplot(
  dat,
  aes(
    x = PC1,
    y = PC2,
    colour = Sample,
    shape = Batch
  )
) +
  geom_point(size = 3.5, stroke = 1, alpha = 0.95) +
  scale_colour_manual(values = sample_colors) +
  scale_shape_manual(values = batch_shapes) +
  labs(
    title = sprintf("SNR = %.1f", snr_value),
    x = sprintf("PC1 (%.0f%%)", pc1_pct),
    y = sprintf("PC2 (%.0f%%)", pc2_pct),
    colour = "Reference Material",
    shape = "Batch"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "plain"),
    axis.title = element_text(colour = "black"),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 11),
    legend.position = "right",
    legend.key.height = grid::unit(0.55, "cm"),
    aspect.ratio = 1
  ) +
  guides(
    colour = guide_legend(
      order = 1,
      override.aes = list(shape = 16, size = 4, alpha = 1)
    ),
    shape = guide_legend(
      order = 2,
      ncol = 2,
      override.aes = list(
        colour = "black",
        size = 3.5,
        alpha = 1
      )
    )
  )

if (interactive()) print(p)

if (length(args) == 2L) {
  dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
  if (Sys.getenv("CPB_EXAMPLE") == "1") p <- p + labs(title = "Synthetic coordinates", x = "PC1", y = "PC2")
  for (ext in c("png", "pdf")) {
    ggsave(file.path(args[2], paste0("Figure2d.", ext)), plot = p,
           width = 8, height = 6, dpi = 300, bg = "white",
           device = if (ext == "pdf") grDevices::cairo_pdf else ragg::agg_png)
  }
}
