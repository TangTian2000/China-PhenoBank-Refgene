TARGET_YIELD_GB <- NA_real_
TARGET_DEPTH <- NA_real_
PNG_DPI <- 300
FONT_FAMILY <- "sans"
LINE_ALPHA <- 0.10
COL <- c(yield = "#6C9BB1", R1 = "#287F8E", R2 = "#C48B41",
         gc = "#658B73", mapped = "#287F8E", paired = "#C48B41",
         duplication = "#648A76", depth = "#9994B8")
stroke_layer <- function(fun, ..., stroke_width = 0.3) {
  args <- list(...)
  args[[if (utils::packageVersion("ggplot2") >= "3.4.0") "linewidth" else "size"]] <- stroke_width
  do.call(fun, args)
}
line_layer <- function(..., width = 0.3) stroke_layer(ggplot2::geom_line, ..., stroke_width = width)
hline_layer <- function(..., width = 0.4) stroke_layer(ggplot2::geom_hline, ..., stroke_width = width)
vline_layer <- function(..., width = 0.4) stroke_layer(ggplot2::geom_vline, ..., stroke_width = width)
quality_ids <- function(x) {
  if (!nrow(x)) return(character())
  both <- names(Filter(function(z) all(c("R1", "R2") %in% z), split(x$read_end, x$volunteerID)))
  key <- paste(x$volunteerID, x$read_end, x$Base, sep = "|")
  conflict <- unique(x$volunteerID[duplicated(key) | duplicated(key, fromLast = TRUE)])
  setdiff(both, conflict)
}
gc_ids <- function(x) {
  if (!nrow(x)) return(character())
  key <- paste(x$volunteerID, x$GC, sep = "|")
  conflict <- unique(x$volunteerID[duplicated(key) | duplicated(key, fromLast = TRUE)])
  sums <- tapply(x$percent, x$volunteerID, sum)
  setdiff(names(sums)[is.finite(sums) & abs(sums - 100) < 0.5], conflict)
}

stopifnot(N > 0, !anyNA(ids), !anyDuplicated(ids), setequal(ids,quality_ids(quality)),
          setequal(ids,gc_ids(gc)),all(quality$read_end %in% c("R1","R2")),
          all(is.finite(quality$mean_phred)), all(is.finite(quality$position)),
          all(gc$percent >= 0 & gc$percent <= 100),all(gc$GC >= 0 & gc$GC <= 100))
for (k in c("yield_Gb","chrA_COVERAGE","PERCENT_DUPLICATION","PCT_MAPPED","PCT_PROPERLY_PAIRED")) {
  v <- metrics[[k]]
  stopifnot(length(v)==N,all(is.finite(v)),all(v>=0))
  if (startsWith(k,"P")) stopifnot(all(v<=100)) else stopifnot(all(v>0))
}
message("WGS QC samples = ",N)

theme_qc <- theme_classic(base_size = 11, base_family = FONT_FAMILY) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 9, colour = "#555555"),
        axis.title = element_text(size = 11), axis.text = element_text(colour = "#333333"),
        panel.grid.major.y = stroke_layer(element_line, colour = "#ECECEC", stroke_width = 0.25),
        strip.background = element_blank(), strip.text = element_text(face = "bold"),
        legend.position = "none", plot.margin = margin(9, 12, 9, 9))
n_subtitle <- paste0("n = ", format(N, big.mark = ","), " samples")
bins_for <- function(x) {
  if (length(unique(x)) < 2L) return(1L)
  max(5L, min(35L, grDevices::nclass.FD(x)))
}
hist_plot <- function(x, title, xlabel, colour, target = NA_real_) {
  med <- stats::median(x)
  p <- ggplot(data.frame(value = x), aes(x = value)) +
    stroke_layer(geom_histogram, bins = bins_for(x), fill = colour, colour = "white", stroke_width = 0.25) +
    vline_layer(xintercept = med, linetype = "dashed", colour = "#333333", width = 0.45) +
    labs(title = title, subtitle = paste0(n_subtitle, "; median = ", formatC(med, digits = 2, format = "f")),
         x = xlabel, y = "Number of samples") + theme_qc +
    scale_y_continuous(expand = expansion(mult = c(0, 0.09)))
  if (is.finite(target) && target > 0) p <- p +
    vline_layer(xintercept = target, colour = "#A94C45", linetype = "dotdash", width = 0.5) +
    labs(caption = paste0("Project target: ", target, "; ", sum(x >= target), "/", N, " samples meet target"))
  p
}
pA <- hist_plot(metrics$yield_Gb, "A  Sequencing yield", "Sequencing yield (Gb)", COL[["yield"]], TARGET_YIELD_GB)

qmed <- stats::aggregate(mean_phred ~ read_end + position, quality, stats::median)
pB <- ggplot(quality, aes(x = position, y = mean_phred, group = volunteerID, colour = read_end)) +
  hline_layer(yintercept = 30, colour = "#666666", linetype = "dashed", width = 0.4) +
  line_layer(alpha = LINE_ALPHA, width = 0.2) +
  line_layer(data = qmed, mapping = aes(group = read_end), width = 0.9) +
  facet_wrap(~read_end, nrow = 1) + scale_colour_manual(values = COL[c("R1", "R2")]) +
  coord_cartesian(ylim = c(min(20, min(quality$mean_phred) - 1), max(41, max(quality$mean_phred) + 1))) +
  labs(title = "B  Per-base sequence quality", subtitle = paste0(n_subtitle, "; bold: median; dashed: Phred 30"),
       x = "Position in read (bp)", y = "Mean Phred score") + theme_qc

gmed <- stats::aggregate(percent ~ GC, gc, stats::median)
pC <- ggplot(gc, aes(x = GC, y = percent, group = volunteerID)) +
  line_layer(colour = COL[["gc"]], alpha = LINE_ALPHA, width = 0.24) +
  line_layer(data = gmed, mapping = aes(group = 1), colour = "#244F3B", width = 0.9) +
  labs(title = "C  Per-sequence GC distribution", subtitle = paste0(n_subtitle, "; R1 + R2 pooled; bold: median"),
       x = "GC content per read (%)", y = "Reads per GC bin (%)") +
  scale_x_continuous(breaks = seq(0, 100, 20), limits = c(0, 100)) + theme_qc

mapping <- rbind(data.frame(volunteerID = ids, metric = "Mapped", value = metrics$PCT_MAPPED),
                 data.frame(volunteerID = ids, metric = "Properly paired", value = metrics$PCT_PROPERLY_PAIRED))
mapping$metric <- factor(mapping$metric, levels = c("Mapped", "Properly paired"))
pD <- ggplot(mapping, aes(x = metric, y = value, colour = metric)) +
  geom_point(position = position_jitter(width = 0.15, height = 0, seed = 20261106), alpha = 0.20, size = 0.8) +
  stroke_layer(geom_boxplot, width = 0.22, outlier.shape = NA, fill = "white", alpha = 0.75,
               stroke_width = 0.45) +
  scale_colour_manual(values = c("Mapped" = COL[["mapped"]], "Properly paired" = COL[["paired"]])) +
  labs(title = "D  Mapping and proper pairing", subtitle = paste0(n_subtitle, "; one dot per sample in each group"),
       x = NULL, y = "Reads (%)") + theme_qc

dup <- metrics[order(metrics$PERCENT_DUPLICATION, metrics$volunteerID), c("volunteerID", "PERCENT_DUPLICATION")]
dup$rank <- seq_len(N)
dup_med <- stats::median(dup$PERCENT_DUPLICATION)
pE <- ggplot(dup, aes(x = rank, y = PERCENT_DUPLICATION)) +
  hline_layer(yintercept = dup_med, linetype = "dashed", colour = "#555555", width = 0.4) +
  geom_point(colour = COL[["duplication"]], size = 0.9, alpha = 0.65) +
  labs(title = "b  Alignment duplication rate", subtitle = paste0(n_subtitle, "; median = ", formatC(dup_med, digits = 2, format = "f"), "%"),
       x = "Samples ranked by duplication rate", y = "Duplication (%)") + theme_qc

pF <- hist_plot(metrics$chrA_COVERAGE, "a  Mean autosomal depth", "Mean autosomal depth (x)", COL[["depth"]], TARGET_DEPTH)
