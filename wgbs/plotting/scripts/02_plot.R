#!/usr/bin/env Rscript
# Manuscript WGBS overview, revision 9, A4 landscape.
suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
  library(gtable)
  library(jsonlite)
})

args <- commandArgs(TRUE)
if (length(args) != 2) stop("Usage: Rscript 02_plot.R PREPARED OUTPUT")
tables <- readRDS(file.path(args[1], "plot_data.rds"))
stopifnot(identical(names(tables), c("A","B","C","D","E","F","Fpie","G","H","Hsets","I")))
invisible(list2env(tables, envir = environment()))
outdir <- args[2]
orientation <- "landscape"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
if (!capabilities("cairo")) stop("Cairo PDF support is required")
for (family in c("Arial", "Arial MT Black")) {
  if (!grepl("arial", systemfonts::match_fonts(family)$path[1], ignore.case = TRUE))
    stop("Missing font: ", family, ". See README for fontconfig setup.")
}
dir.create(file.path(outdir, "panels"), showWarnings = FALSE)
dir.create(file.path(outdir, "source_data"), showWarnings = FALSE)
dir.create(file.path(outdir, "qa"), showWarnings = FALSE)
WIDTH_MM <- 297
HEIGHT_MM <- 210
CONTENT_WIDTH_MM <- 291
ROW_HEIGHT_MM <- c(60, 68, 64)
ROW_GAP_MM <- c(6, 6)
CONTENT_HEIGHT_MM <- sum(ROW_HEIGHT_MM) + sum(ROW_GAP_MM)
CELL_WIDTH_MM <- CONTENT_WIDTH_MM / 3
FONT <- "Arial"
FONT_BOLD <- "Arial MT Black"
TEXT_PT <- 12
INSIDE_PT <- 10
FULL_EXPORT <- Sys.getenv("WGBS_FULL_EXPORT", "0") == "1"
PT <- 72.27 / 25.4
# Exact accent colors sampled from the supplied manuscript figures.
COL <- c(blue = "#4DADC0", teal = "#52A88C", ochre = "#D4A738",
         coral = "#DF806E", mauve = "#B19EC7", gray = "#000000", ink = "#000000")
TIERS <- c("<0.02", "0.02\u2013<0.05", "0.05\u2013<0.10", "\u22650.10")
TIER_COL <- setNames(c("#A4D5DE", "#E9D184", "#D9CFEA", "#E9AAA0"), TIERS)
write_tsv <- function(x, filename) {
  write.table(x, file.path(outdir, "source_data", filename), sep = "\t",
              quote = FALSE, row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
}
nice_count <- function(x) format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE)
theme_main <- function() {
  theme_classic(base_size = TEXT_PT, base_family = FONT) +
    theme(text = element_text(colour = COL["ink"]),
          axis.text = element_text(size = TEXT_PT, colour = COL["ink"]),
          axis.title = element_text(size = TEXT_PT),
          axis.text.x = element_text(margin = margin(t = 5)),
          axis.title.x = element_text(margin = margin(t = 3)),
          axis.title.y = element_text(margin = margin(r = 3)),
          axis.line = element_line(linewidth = 0.20, colour = COL["ink"]),
          axis.ticks = element_line(linewidth = 0.20, colour = COL["ink"]),
          axis.ticks.length = unit(1.1, "mm"),
          plot.title = element_text(size = TEXT_PT, family = FONT_BOLD, face = "bold", margin = margin(b = 5), hjust = 0),
          plot.subtitle = element_text(size = TEXT_PT, colour = COL["ink"], margin = margin(b = 4)),
          plot.margin = margin(t = 4, r = 5, b = 4, l = 5),
          legend.position = "none", panel.grid = element_blank(),
          plot.background = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA))
}

# a: paired-end raw bases, without changing the original yield definition.
med_a <- median(A$yield_Gb)
p_a <- ggplot(A, aes(yield_Gb)) +
  geom_histogram(binwidth = 25, boundary = 0, fill = COL["teal"], colour = "white", linewidth = .18) +
  geom_vline(xintercept = med_a, colour = COL["ochre"], linetype = "dashed", linewidth = .23) +
  scale_x_continuous(limits = c(0, 825), breaks = c(0, 200, 400, 600, 800), expand = expansion(mult = c(0, .01))) +
  scale_y_continuous(expand = expansion(mult = c(0, .12))) +
  labs(title = "Raw sequencing yield", x = "Raw bases (Gb)", y = "Samples") + theme_main() +
  annotate("text", x = 790, y = Inf, label = sprintf("Median\n%.1f Gb", med_a),
           hjust = 1, vjust = 1.2, size = INSIDE_PT / PT, family = FONT)

# b: all paired read-end Q30 observations; deterministic jitter preserves every sample.
p_b <- ggplot(B, aes(Read, Q30_pct, fill = Read)) +
  geom_violin(width = .72, colour = NA, alpha = .45, trim = TRUE) +
  geom_point(position = position_jitter(width = .12, height = 0, seed = 20261111),
             shape = 16, size = .18, alpha = .16, colour = COL["ink"]) +
  geom_boxplot(width = .18, outlier.shape = NA, linewidth = .22, colour = COL["ink"]) +
  scale_fill_manual(values = c(R1 = unname(COL["blue"]), R2 = unname(COL["ochre"]))) +
  scale_y_continuous(limits = c(75, 100), breaks = seq(75, 100, 5), expand = expansion(mult = c(.01, .02))) +
  labs(title = "Sequencing quality", x = "Read end", y = "Bases with Q \u2265 30 (%)") + theme_main()

# c: cumulative depth coverage at all five thresholds; all source points retained.
p_c <- ggplot(C, aes(Depth_Threshold, Coverage_Pct)) +
  geom_boxplot(width = .54, outlier.shape = NA, linewidth = .22, colour = COL["ink"], fill = COL["teal"]) +
  geom_point(position = position_jitter(width = .13, height = 0, seed = 20261111),
             size = .16, alpha = .10, colour = COL["ink"]) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = expansion(mult = c(.01, .02))) +
  labs(title = "CpG depth coverage", x = "Minimum read depth", y = "Covered CpGs (%)") + theme_main()

# d: full sample-completeness range; no 90%-100% crop.
med_d <- median(D$Completeness_Pct)
p_d <- ggplot(D, aes(Completeness_Pct)) +
  geom_histogram(binwidth = 1, boundary = 0, fill = COL["teal"], colour = "white", linewidth = .18) +
  geom_vline(xintercept = med_d, linetype = "dashed", linewidth = .23, colour = COL["ochre"]) +
  scale_x_continuous(limits = c(60, 101), breaks = seq(60, 100, 10), expand = expansion(mult = c(0, .01))) +
  scale_y_continuous(expand = expansion(mult = c(0, .12))) +
  labs(title = "Post-QC completeness", x = "Observed CpGs (%)", y = "Samples") + theme_main() +
  annotate("text", x = 62, y = Inf, label = sprintf("Median %.2f%%", med_d),
           hjust = 0, vjust = 1.5, size = INSIDE_PT / PT, family = FONT)

# e: missingness across samples for the post-QC, pre-imputation CpG set.
E_labels <- E[, c("Missingness_Group", "Group", "CpG_Count", "Percentage")]
E_labels$Label_y <- E_labels$Percentage + 2
E_labels$Label <- sprintf("%.2f%%", E_labels$Percentage)
E_labels$Hjust <- .5
E_labels$Label_y[2] <- E_labels$Percentage[2] + 3.5
write_tsv(E_labels, "e_bar_labels.tsv")
p_e <- ggplot(E, aes(Group, Percentage)) +
  geom_col(fill = COL["teal"], width = .68) +
  geom_text(data = E_labels, aes(x = Group, y = Label_y, label = Label, hjust = Hjust),
              inherit.aes = FALSE, family = FONT, size = INSIDE_PT / PT, colour = COL["ink"]) +
  scale_y_continuous(limits = c(0, 50), breaks = seq(0, 50, 10), expand = expansion(mult = c(0, 0))) +
  scale_x_discrete(drop = FALSE) +
  labs(title = "Post-QC missingness", x = "Missing observations (%)", y = "CpGs (%)") + theme_main() +
  theme(axis.text.x = element_text(size = TEXT_PT, angle = 0, hjust = .5))

# f inset: narrow SD tiers use outside labels with elbow leaders.
# All percentages remain direct values from the exact site-level tier table.
pie_children <- list()
fractions <- Fpie$Proportion_Pct / 100
ends <- c(0, cumsum(fractions)) * 2 * pi
pie_start <- pi / 2 - pi * tail(fractions, 1)
PIE_DIAMETER_MM <- 34
PIE_RADIUS_MM <- PIE_DIAMETER_MM / 2
pie_vp <- viewport(x = .5, y = .525,
                    width = unit(PIE_DIAMETER_MM, "mm"), height = unit(PIE_DIAMETER_MM, "mm"))
for (j in seq_len(nrow(Fpie))) {
  ang <- seq(pie_start - ends[j], pie_start - ends[j + 1], length.out = max(12, ceiling(300 * fractions[j])))
  pie_children[[length(pie_children) + 1L]] <- polygonGrob(
    x = .5 + c(0, .5 * cos(ang), 0), y = .5 + c(0, .5 * sin(ang), 0), vp = pie_vp,
    gp = gpar(fill = TIER_COL[j], col = "white", lwd = .6))
}
pie_label_r <- c(.78, .48, .60, .82)
for (j in seq_len(nrow(Fpie))) {
  mid <- pie_start - (ends[j] + ends[j + 1]) / 2
  label <- sprintf("%.1f%%", Fpie$Proportion_Pct[j])
  if (j %in% c(1L, 4L)) {
    left <- j == 4L
    elbow_x <- {if (left) -3.5 else 9}
    end_x <- {if (left) -7.5 else 13.2}
    label_y_mm <- 20
    anchor_x <- PIE_RADIUS_MM * cos(mid) * 1.015
    anchor_y <- PIE_RADIUS_MM * sin(mid) * 1.015
    pie_children[[length(pie_children) + 1L]] <- polylineGrob(
      x = unit(.5, "npc") + unit(c(anchor_x, elbow_x, end_x), "mm"),
      y = unit(.5, "npc") + unit(c(anchor_y, label_y_mm, label_y_mm), "mm"), vp = pie_vp,
      gp = gpar(col = COL["ink"], lwd = .65, lineend = "round"))
    pie_children[[length(pie_children) + 1L]] <- textGrob(label,
      x = unit(.5, "npc") + unit(end_x + if (left) -.8 else .8, "mm"),
      y = unit(.5, "npc") + unit(label_y_mm, "mm"), vp = pie_vp,
      just = if (left) "right" else "left", gp = gpar(fontfamily = FONT, fontsize = INSIDE_PT, col = COL["ink"]))
  } else {
    pie_children[[length(pie_children) + 1L]] <- textGrob(label,
      x = .5 + .5 * pie_label_r[j] * cos(mid), y = .5 + .5 * pie_label_r[j] * sin(mid), vp = pie_vp,
      gp = gpar(fontfamily = FONT, fontsize = INSIDE_PT, col = COL["ink"]))
  }
  xx <- {if (j %% 2L == 1L) .025 else .525}
  yy <- {if (j <= 2L) .12 else .04}
  legend_y <- unit(yy, "npc")
  pie_children[[length(pie_children) + 1L]] <- rectGrob(x = xx, y = legend_y,
    width = unit(2, "mm"), height = unit(2, "mm"), just = c("left", "center"),
    gp = gpar(fill = TIER_COL[j], col = NA))
  pie_children[[length(pie_children) + 1L]] <- textGrob(TIERS[j],
    x = unit(xx, "npc") + unit(2.6, "mm"), y = legend_y, just = "left",
    gp = gpar(fontfamily = FONT, fontsize = INSIDE_PT, col = COL["ink"]))
}
pie_grob <- grobTree(children = do.call(gList, pie_children), name = "SD-tier-pie-inset")
write_tsv(data.frame(Tier = TIERS, CpG_Count = Fpie$CpG_Count,
                       Percentage = Fpie$Proportion_Pct,
                       Label = sprintf("%.1f%%", Fpie$Proportion_Pct),
                       Placement = c("Outside with elbow leader", "Inside", "Inside", "Outside with elbow leader")),
          "f_pie_labels.tsv")

p_f <- ggplot(F, aes(SD_Midpoint, Percentage)) +
  geom_col(width = .005, colour = NA, fill = COL["teal"]) +
  annotation_custom(pie_grob, xmin = .13, xmax = .72, ymin = 0, ymax = 16) +
  scale_x_continuous(limits = c(0, .72), breaks = c(0, .2, .4, .6), expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(limits = c(0, 16), breaks = c(0, 5, 10, 15), expand = expansion(mult = c(0, 0))) +
  labs(title = "Methylation variability", x = "SD of observed beta", y = "CpGs (%)") + theme_main()

# g: functional representation; original regional denominators are preserved.
p_g_base <- ggplot(G, aes(Reference_Coverage_Pct, Region)) +
  geom_col(aes(fill = I(Colour)), width = .61) +
  scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100), expand = expansion(mult = c(0, 0))) +
  labs(title = "Genomic representation", x = "Initial CpGs retained (%)", y = NULL) + theme_main() +
  theme(axis.ticks.y = element_blank())
p_g <- p_g_base +
  facet_wrap(vars(Annotation), ncol = 1, scales = "free_y", strip.position = "right",
             labeller = as_labeller(c("Gene annotation" = "Gene\nannotation",
                                      "Regulatory element" = "Regulatory\nelement",
                                      "CpG context" = "CpG\ncontext"))) +
  theme(strip.background = element_blank(),
        strip.text.y = element_text(family = FONT, size = INSIDE_PT, angle = 0, lineheight = 1, colour = COL["ink"],
                                    margin = margin(t = 0, r = 0, b = 0, l = 2)),
        panel.spacing.y = unit(1.2, "mm"))

# h: true physical circles retain the accepted schematic size relationships.
# Every count is outside the circles, connected to its exclusive region by an elbow leader.
set_n <- setNames(Hsets$CpG_Count, Hsets$Set)
centers <- data.frame(Set = c("WGBS", "450K", "EPIC v2"),
  x_mm = c(0, -.68, .68) * 8, y_mm = c(-.70, .65, .65) * 8,
  radius_mm = c(1.50, 1.25, 1.38) * 8,
  CpG_Count = unname(set_n[c("WGBS", "450K", "EPIC v2")]))
write_tsv(centers, "h_schematic_circle_geometry.tsv")
venn_regions <- c("WGBS only", "450K only", "EPIC v2 only", "WGBS & 450K only",
                 "WGBS & EPIC v2 only", "450K & EPIC v2 only", "All three")
vl <- data.frame(Region = venn_regions,
  anchor_x_mm = c(-4, -11, 12, -8, 8, 0, 0), anchor_y_mm = c(-15.5, 7, 7, -2, -2.5, 9.5, 2.5),
  elbow_x_mm = c(-4, -16.2, 16.2, -16.2, 16.2, -16.2, 16.2),
  label_x_mm = c(0, -18.5, 18.5, -18.5, 18.5, -18.5, 18.5),
  label_y_mm = c(-20.8, 12, 12, -12, -12, 0, 0),
  text_just = c("center", "right", "left", "right", "left", "right", "left"))
vl$CpG_Count <- H$CpG_Count[match(vl$Region, H$Region)]
vl$Label <- vapply(vl$CpG_Count, nice_count, character(1))
stopifnot(!anyNA(vl$CpG_Count), sum(vl$CpG_Count[c(1, 4, 5, 7)]) == Hsets$CpG_Count[Hsets$Set == "WGBS"])
# Validate that every leader points inside its intended exclusive region.
expected_membership <- rbind(c(1,0,0), c(0,1,0), c(0,0,1), c(1,1,0), c(1,0,1), c(0,1,1), c(1,1,1))
actual_membership <- sapply(seq_len(nrow(centers)), function(j)
  (vl$anchor_x_mm - centers$x_mm[j])^2 + (vl$anchor_y_mm - centers$y_mm[j])^2 < centers$radius_mm[j]^2)
stopifnot(all(actual_membership == expected_membership))
write_tsv(vl, "h_overlap_labels.tsv")
write_json(list(all_leader_targets_correct = all(actual_membership == expected_membership),
                circle_radii_mm = setNames(as.list(centers$radius_mm), centers$Set),
                circle_order = "WGBS > EPIC v2 > 450K", areas_proportional_to_counts = FALSE,
                displayed_count_total_is_not_a_sum_of_independent_samples = TRUE),
           file.path(outdir, "qa", "h_leader_geometry_audit.json"), auto_unbox = TRUE, pretty = TRUE)
venn_col <- c("450K" = unname(COL["ochre"]), "EPIC v2" = unname(COL["mauve"]), "WGBS" = unname(COL["blue"]))
h_children <- list()
for (j in seq_len(nrow(centers))) {
  h_children[[length(h_children) + 1L]] <- circleGrob(
    x = unit(.5, "npc") + unit(centers$x_mm[j], "mm"),
    y = unit(.5, "npc") + unit(centers$y_mm[j], "mm"), r = unit(centers$radius_mm[j], "mm"),
    gp = gpar(fill = adjustcolor(venn_col[centers$Set[j]], alpha.f = .22),
              col = venn_col[centers$Set[j]], lwd = .8))
}
for (j in seq_len(nrow(vl))) {
  bottom <- vl$Region[j] == "WGBS only"
  end_x <- if (bottom) 0 else vl$label_x_mm[j] + if (vl$text_just[j] == "left") -.9 else .9
  route_x <- c(vl$anchor_x_mm[j], vl$elbow_x_mm[j], end_x)
  route_y <- if (bottom) c(vl$anchor_y_mm[j], -18.1, -18.1) else c(vl$anchor_y_mm[j], vl$label_y_mm[j], vl$label_y_mm[j])
  h_children[[length(h_children) + 1L]] <- polylineGrob(
    x = unit(.5, "npc") + unit(route_x, "mm"), y = unit(.5, "npc") + unit(route_y, "mm"),
    gp = gpar(col = COL["ink"], lwd = .65, lineend = "round"))
  h_children[[length(h_children) + 1L]] <- circleGrob(
    x = unit(.5, "npc") + unit(vl$anchor_x_mm[j], "mm"),
    y = unit(.5, "npc") + unit(vl$anchor_y_mm[j], "mm"), r = unit(.35, "mm"),
    gp = gpar(fill = COL["ink"], col = NA))
  h_children[[length(h_children) + 1L]] <- textGrob(vl$Label[j],
    x = unit(.5, "npc") + unit(vl$label_x_mm[j], "mm"),
    y = unit(.5, "npc") + unit(vl$label_y_mm[j], "mm"), just = vl$text_just[j],
    gp = gpar(fontfamily = FONT, fontsize = INSIDE_PT, col = COL["ink"]))
}
set_labels <- data.frame(Set = c("450K", "EPIC v2", "WGBS"),
                         x_mm = c(-10, 8.5, 0), y_mm = c(19.3, 19.3, -12.5))
for (j in seq_len(nrow(set_labels))) {
  h_children[[length(h_children) + 1L]] <- textGrob(set_labels$Set[j],
    x = unit(.5, "npc") + unit(set_labels$x_mm[j], "mm"),
    y = unit(.5, "npc") + unit(set_labels$y_mm[j], "mm"),
    gp = gpar(fontfamily = FONT, fontsize = INSIDE_PT, col = COL["ink"]))
}
h_grob <- grobTree(children = do.call(gList, h_children), name = "coordinate-overlap-callouts")
p_h <- ggplot() + annotation_custom(h_grob, xmin = 0,
                                    xmax = 1, ymin = 0, ymax = 1) +
  scale_x_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0))) +
  labs(title = "WGBS and array overlap", x = "Schematic; areas not proportional", y = NULL) +
  coord_cartesian(clip = "off") +
  theme_main() + theme(axis.text = element_blank(), axis.text.x = element_blank(), axis.text.y = element_blank(),
                       axis.ticks = element_blank(), axis.line = element_blank(),
                       axis.title.x = element_text(size = TEXT_PT), plot.background = element_rect(fill = "white", colour = NA))

# i: per-CpG means of observed pre-imputation beta, with own-group normalisation.
group_col <- c("Shared with arrays" = unname(COL["ochre"]), "WGBS-only" = unname(COL["blue"]))
group_lty <- c("Shared with arrays" = "dashed", "WGBS-only" = "solid")
p_i <- ggplot(I, aes(Mean_Beta_Bin_Mid, Pct_of_Group, colour = Group, linetype = Group)) +
  geom_line(linewidth = .32) + scale_colour_manual(values = group_col) +
  scale_linetype_manual(values = group_lty) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, .5, 1), expand = expansion(mult = c(.01, .02))) +
  scale_y_continuous(limits = c(0, 35), breaks = c(0, 10, 20, 30), expand = expansion(mult = c(0, 0))) +
  labs(title = "Methylation profiles", x = "Mean observed beta", y = "CpGs per beta bin (%)") + theme_main()
# Direct key uses otherwise empty upper-left space; no plot-wide legend is needed.
key_i <- data.frame(Group = factor(names(group_col), levels = levels(I$Group)), y = c(33, 29.5))
key_i$Label <- as.character(key_i$Group)
p_i <- p_i +
  geom_segment(data = key_i, aes(x = .03, xend = .15, y = y, yend = y, colour = Group, linetype = Group),
               inherit.aes = FALSE, linewidth = .32) +
  geom_text(data = key_i, aes(x = .19, y = y, label = Label), inherit.aes = FALSE,
            family = FONT, size = INSIDE_PT / PT, hjust = 0, colour = COL["ink"])

# A coordinate-only zoom of the existing histogram percentages. The complete
# source table is used and clipped at beta=0.2; the inset is not renormalized.
p_i_zoom <- ggplot(I, aes(Mean_Beta_Bin_Mid, Pct_of_Group,
                          colour = Group, linetype = Group)) +
  geom_line(linewidth = .32) +
  scale_colour_manual(values = group_col) +
  scale_linetype_manual(values = group_lty) +
  scale_x_continuous(breaks = c(0, .1, .2), labels = c("0.0", "0.1", "0.2")) +
  scale_y_continuous(breaks = c(0, 2, 4)) +
  coord_cartesian(xlim = c(0, .2), ylim = c(0, 4.2), expand = FALSE) +
  labs(title = "Low-beta zoom", x = NULL, y = NULL) +
  theme_classic(base_size = INSIDE_PT, base_family = FONT) +
  theme(text = element_text(colour = COL["ink"]),
        axis.text = element_text(size = INSIDE_PT, colour = COL["ink"]),
        axis.text.x = element_text(margin = margin(t = 5)),
        axis.text.y = element_text(margin = margin(r = 3)),
        axis.line = element_line(linewidth = .20, colour = COL["ink"]),
        axis.ticks = element_line(linewidth = .20, colour = COL["ink"]),
        axis.ticks.length = unit(.6, "mm"),
        plot.title = element_text(size = INSIDE_PT, family = FONT_BOLD,
                                  face = "bold", hjust = 0, margin = margin(b = 3)),
        plot.margin = margin(t = 3, r = 10, b = 5, l = 3),
        legend.position = "none", panel.grid = element_blank(),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background = element_rect(fill = "white", colour = COL["gray"], linewidth = .20))
grDevices::cairo_pdf(file.path(outdir, "qa", "inset_measurement.pdf"),
                     width = CELL_WIDTH_MM / 25.4, height = ROW_HEIGHT_MM[3] / 25.4, family = FONT)
zoom_i_grob <- ggplotGrob(p_i_zoom)
invisible(dev.off())
zoom_i_connector <- data.frame(x = c(.2, .31, .31), y = c(4.2, 5.7, 6.5))
p_i <- p_i +
  annotate("rect", xmin = 0, xmax = .2, ymin = 0, ymax = 4.2,
           fill = NA, colour = COL["gray"], linetype = "dotted", linewidth = .23) +
  geom_path(data = zoom_i_connector, aes(x, y), inherit.aes = FALSE,
            colour = COL["gray"], linewidth = .23) +
  annotation_custom(zoom_i_grob, xmin = .09,
                    xmax = .66, ymin = 6.5, ymax = 26.5)
write_tsv(I, "i_zoom_input_unchanged.tsv")
write_json(list(beta_range = c(0, .2), percent_range = c(0, 4.2),
                original_beta_bin_width = .02, renormalized = FALSE,
                original_group_CpGs = c(`Shared with arrays` = 425998, `WGBS-only` = 15076418),
                all_input_rows_retained = nrow(I), input_same_as_main = TRUE,
                inset_envelope_in_main_coordinates = c(xmin = .09,
                                                       xmax = .66, ymin = 6.5, ymax = 26.5)),
           file.path(outdir, "qa", "i_zoom_contract.json"), auto_unbox = TRUE, pretty = TRUE)

plots <- list(a = p_a, b = p_b, c = p_c, d = p_d, e = p_e, f = p_f, g = p_g, h = p_h, i = p_i)

# Align the actual plot areas, not just the outside panel boxes. All ggplot
# gtables share the maximum decoration widths/heights; every panel has equal
# width and height in the final grid, including the schematic overlap panel.
probe <- file.path(outdir, "qa", "alignment_probe.pdf")
grDevices::cairo_pdf(probe, width = round(WIDTH_MM / 25.4 * 72) / 72, height = round(HEIGHT_MM / 25.4 * 72) / 72, family = FONT, bg = "white")
grobs <- lapply(plots, ggplotGrob)
# Small optical shifts keep long categorical labels separate at 12 pt.
# Category/bar positions, label content and the plotted values are unchanged.
shift_e_tick_labels <- function(g) {
  if (inherits(g, "text") && length(g$label) == length(levels(E$Group)) &&
      identical(as.character(g$label), levels(E$Group))) {
    g$x <- g$x + unit(c(0, 0, 0, -.65, .65, 1.1), "mm")
  }
  if (inherits(g, "gtable")) g$grobs <- lapply(g$grobs, shift_e_tick_labels)
  if (!is.null(g$children) && length(g$children)) g$children <- do.call(gList, lapply(g$children, shift_e_tick_labels))
  g
}
grobs$e <- shift_e_tick_labels(grobs$e)
# Nest the three genuine ggplot facets in the canonical G panel envelope. The
# left facet axes receive the same internal row layout, while the shared x-axis
# remains in the canonical parent. This keeps all nine outer data-area envelopes
# aligned without stretching the facet label rows or repeating x-axis labels.
facet_g <- grobs$g
facet_rows <- facet_g$layout[grepl("^panel-", facet_g$layout$name), ]
strip_rows <- facet_g$layout[grepl("^strip-r-", facet_g$layout$name), ]
top_row <- min(facet_rows$t)
bottom_row <- max(facet_rows$b)
inside_heights <- facet_g$heights[top_row:bottom_row]
inside_heights[facet_rows$t - top_row + 1L] <- unit(c(3, 1.8, 4), "null")
facet_core_widths <- unit.c(unit(1, "null"), facet_g$widths[unique(strip_rows$l)])
facet_core <- gtable(widths = facet_core_widths, heights = inside_heights, name = "g-facet-core")
facet_axes <- gtable(widths = unit(1, "null"), heights = inside_heights, name = "g-facet-yaxes")
for (k in seq_len(nrow(facet_g$layout))) {
  z <- facet_g$layout[k, ]
  if (z$t < top_row || z$b > bottom_row) next
  if (grepl("^(panel-|strip-r-)", z$name)) {
    target_col <- if (grepl("^strip-r-", z$name)) 2L else 1L
    facet_core <- gtable_add_grob(facet_core, facet_g$grobs[[k]], t = z$t - top_row + 1L,
                                  b = z$b - top_row + 1L, l = target_col, r = target_col, clip = z$clip, name = z$name)
  }
  if (grepl("^axis-l-", z$name)) {
    facet_axes <- gtable_add_grob(facet_axes, facet_g$grobs[[k]], t = z$t - top_row + 1L,
                                  b = z$b - top_row + 1L, l = 1, r = 1, clip = "off", name = z$name)
  }
}
canonical_g <- ggplotGrob(p_g_base)
canonical_g$grobs[[which(canonical_g$layout$name == "panel")]] <- facet_core
canonical_g$grobs[[which(canonical_g$layout$name == "axis-l")]] <- facet_axes
g_axis_parent <- gtable(widths = facet_core_widths, heights = unit(1, "null"), name = "g-facet-xaxis")
g_axis_parent <- gtable_add_grob(g_axis_parent,
                                 canonical_g$grobs[[which(canonical_g$layout$name == "axis-b")]],
                                 t = 1, l = 1, clip = "off", name = "g-shared-xaxis")
canonical_g$grobs[[which(canonical_g$layout$name == "axis-b")]] <- g_axis_parent
grobs$g <- canonical_g
stopifnot(length(unique(vapply(grobs, function(g) length(g$widths), integer(1)))) == 1,
          length(unique(vapply(grobs, function(g) length(g$heights), integer(1)))) == 1)
widths <- do.call(unit.pmax, lapply(grobs, function(g) g$widths))
heights <- do.call(unit.pmax, lapply(grobs, function(g) g$heights))
grobs <- lapply(grobs, function(g) {g$widths <- widths; g$heights <- heights; g})

draw_figure <- function(record_layout = FALSE) {
  grid.newpage()
  row_slots_mm <- c(ROW_HEIGHT_MM[1], ROW_GAP_MM[1], ROW_HEIGHT_MM[2], ROW_GAP_MM[2], ROW_HEIGHT_MM[3])
  pushViewport(viewport(x = .5, y = .5, width = unit(CONTENT_WIDTH_MM, "mm"), height = unit(CONTENT_HEIGHT_MM, "mm"), just = c("center", "center"),
                        layout = grid.layout(5, 3, widths = unit(rep(1, 3), "null"),
                                             heights = unit(row_slots_mm, "mm")), name = "overview-grid"))
  panel_manifest <- list()
  for (j in seq_along(grobs)) {
    row <- (j - 1L) %/% 3L + 1L
    column <- (j - 1L) %% 3L + 1L
    pushViewport(viewport(layout.pos.row = 2 * row - 1, layout.pos.col = column, name = paste0("cell-", names(grobs)[j])))
    grid.draw(grobs[[j]])
    grid.text(names(grobs)[j], x = unit(1.2, "mm"), y = unit(1, "npc") - unit(.8, "mm"),
              just = c("left", "top"), gp = gpar(fontfamily = FONT_BOLD, fontface = "bold", fontsize = TEXT_PT, col = COL["ink"]))
    if (record_layout) {
      grid.force()
      layout_row <- grobs[[j]]$layout[grobs[[j]]$layout$name == "panel", ][1, ]
      target <- sprintf("panel.%d-%d-%d-%d", layout_row$t, layout_row$l, layout_row$b, layout_row$r)
      downViewport(target, strict = FALSE)
      bl <- deviceLoc(unit(0, "npc"), unit(0, "npc"), valueOnly = TRUE)
      tr <- deviceLoc(unit(1, "npc"), unit(1, "npc"), valueOnly = TRUE)
      seekViewport(paste0("cell-", names(grobs)[j]))
      anchor <- deviceLoc(unit(1.2, "mm"), unit(1, "npc") - unit(.8, "mm"), valueOnly = TRUE)
      panel_manifest[[j]] <- list(id = names(grobs)[j], bbox_pt = c(bl$x, bl$y, tr$x, tr$y) * 72,
                                  panel_label_anchor_pt = c(anchor$x, anchor$y) * 72,
                                  grid_id = "overview", row_start = row - 1L, row_stop = row,
                                  col_start = column - 1L, col_stop = column)
    }
    seekViewport("overview-grid")
  }
  upViewport()
  if (record_layout) {
    manifest <- list(schema_version = 1, backend = "r-grid-ggplot2",
                      figure = list(width_pt = round(WIDTH_MM / 25.4 * 72), height_pt = round(HEIGHT_MM / 25.4 * 72)),
                      panels = panel_manifest,
                      row_groups = list(c("a", "b", "c"), c("d", "e", "f"), c("g", "h", "i")),
                      column_groups = list(c("a", "d", "g"), c("b", "e", "h"), c("c", "f", "i")),
                      orientation = orientation, row_gaps_mm = ROW_GAP_MM,
                      notes = "Main panel envelopes exclude nested facets and insets.",
                      exemptions = list())
    write_json(manifest, file.path(outdir, "qa", "panel_alignment_layout.json"),
               auto_unbox = TRUE, pretty = TRUE, digits = NA)
  }
}

# Save measurements for inspection alongside the final rendering.
draw_figure(record_layout = TRUE)
invisible(dev.off())

prefix <- file.path(outdir, paste0("WGBS_overview_A4_", orientation))
grDevices::cairo_pdf(paste0(prefix, ".pdf"), width = round(WIDTH_MM / 25.4 * 72) / 72, height = round(HEIGHT_MM / 25.4 * 72) / 72,
                     family = FONT, bg = "white", onefile = FALSE)
draw_figure()
invisible(dev.off())
svglite::svglite(paste0(prefix, ".svg"), width = WIDTH_MM / 25.4, height = HEIGHT_MM / 25.4,
                 bg = "white", system_fonts = list(sans = "Arial"))
draw_figure()
invisible(dev.off())
ragg::agg_png(paste0(prefix, ".png"), width = WIDTH_MM, height = HEIGHT_MM, units = "mm", res = 300,
               background = "white")
draw_figure()
invisible(dev.off())
if (FULL_EXPORT) {
  ragg::agg_tiff(paste0(prefix, ".tiff"), width = WIDTH_MM, height = HEIGHT_MM, units = "mm", res = 1000,
                  background = "white", compression = "lzw", bitsize = 8)
  draw_figure()
  invisible(dev.off())
  for (j in seq_along(plots)) {
    nm <- names(plots)[j]
    grDevices::cairo_pdf(file.path(outdir, "panels", paste0("panel_", nm, ".pdf")),
                         width = CELL_WIDTH_MM / 25.4, height = ROW_HEIGHT_MM[(j - 1L) %/% 3L + 1L] / 25.4, family = FONT, bg = "white")
    grid.newpage(); grid.draw(grobs[[j]])
    invisible(dev.off())
  }
}
writeLines(capture.output(sessionInfo()), file.path(outdir, "qa", "R_sessionInfo.txt"))
write_tsv(data.frame(panel = letters[1:9], title = vapply(plots, function(p) p$labels$title, character(1)),
                      sample_count_in_source = c(nrow(A), nrow(A), rep(nrow(D), 7)),
                      sample_count_displayed = FALSE), "panel_manifest.tsv")
writeLines(capture.output(warnings()), file.path(outdir, "qa", "render_warnings.txt"))
message("Completed WGBS overview: ", prefix)
