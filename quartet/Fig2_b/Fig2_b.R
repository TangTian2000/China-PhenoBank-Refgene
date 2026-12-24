library(ggplot2)

args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) stop("Usage: Rscript Fig2_b.R [input_dir] [output_dir]")
DATA_DIR <- if (length(args)) args[1] else "data"

BATCH_OVERRIDES <- c(
  "Quartet_M8_1_FP200002519_SP2106300603" = "1_FP200002519",
  "Quartet_M8_1_FP200002519_SP2106300643" = "1_FP200002514"
)

BATCH_ORDER <- c("1", "1_b3", "1_b4", "18", "19", "20", "21", "22",
                 "23", "24", "1_FP200002519", "1_FP200002514")
INDIVIDUALS <- c("D5", "D6", "F7", "M8")
COLORS <- c(D5 = "#4CC3D9", D6 = "#7BC8A4",
            F7 = "#FFC65D", M8 = "#F16745")

assign_batch <- function(sample_ids) {
  valid <- !is.na(sample_ids) &
           grepl("^Quartet_(D5|D6|F7|M8)_.+$", sample_ids)
  if (!all(valid)) stop("Unrecognized sample IDs: ", paste(sample_ids[!valid], collapse = ", "))
  individual <- sub("^Quartet_(D5|D6|F7|M8)_.*$", "\\1", sample_ids)
  raw_suffix <- sub("^Quartet_(D5|D6|F7|M8)_", "", sample_ids)

  core <- sub("^(1_FP[0-9]+)_SP[0-9]+$", "\\1", raw_suffix)
  core <- sub("^21_AUTO[[:alnum:]_]+$", "21", core)
  aliases <- c("1_FP20002519" = "1_FP200002519",
               "1_FP20002514" = "1_FP200002514",
               "1_FP20002516" = "1_FP200002516")
  at <- match(core, names(aliases))
  core[!is.na(at)] <- unname(aliases[at[!is.na(at)]])
  batch <- core

  special <- individual == "D6" & core == "1_FP200002516"
  batch[special] <- "1"
  rule <- ifelse(special, "D6_FP200002516_to_batch_1",
                 ifelse(core != raw_suffix, "remove_SP_or_AUTO_tag", "exact_suffix"))
  override <- match(sample_ids, names(BATCH_OVERRIDES))
  selected <- !is.na(override)
  batch[selected] <- unname(BATCH_OVERRIDES[override[selected]])
  rule[selected] <- "user_confirmed_batch_override"

  result <- data.frame(Sample_ID = sample_ids, Individual = individual,
                       Raw_suffix = raw_suffix, Batch = batch,
                       Mapping_rule = rule, stringsAsFactors = FALSE)
  if (any(!batch %in% BATCH_ORDER)) {
    print(result[!batch %in% BATCH_ORDER, , drop = FALSE])
    stop("Unrecognized batch suffix above. FP numbers must match exactly.")
  }
  result
}

if (!dir.exists(DATA_DIR)) stop("DATA_DIR does not exist: ", DATA_DIR)
files <- list.files(DATA_DIR,
  pattern = "^Quartet_(D5|D6|F7|M8)_.+\\.summary\\.csv$",
  full.names = TRUE, recursive = TRUE)
if (!length(files)) stop("No matching Quartet .summary.csv files found. See data/README.md.")
sample_map <- assign_batch(sub("\\.summary\\.csv$", "", basename(files)))
sample_map$Source <- files
unused_overrides <- setdiff(names(BATCH_OVERRIDES), sample_map$Sample_ID)
if (length(unused_overrides)) stop("Override sample IDs not found: ", paste(unused_overrides, collapse = ", "))

pair_key <- paste(sample_map$Individual, sample_map$Batch, sep = " | ")
duplicate <- duplicated(pair_key) | duplicated(pair_key, fromLast = TRUE)
if (any(duplicate)) {
  print(sample_map[duplicate, , drop = FALSE])
  stop("Multiple files map to the same individual and batch. Check the files shown above.")
}
expected <- expand.grid(Individual = INDIVIDUALS, Batch = BATCH_ORDER,
                         stringsAsFactors = FALSE)
expected <- expected[!(expected$Individual == "F7" & expected$Batch == "24"), ]
expected_key <- paste(expected$Individual, expected$Batch, sep = " | ")
missing_pairs <- setdiff(expected_key, pair_key)
extra_pairs <- setdiff(pair_key, expected_key)
if (length(missing_pairs) || length(extra_pairs)) {
  if (length(missing_pairs)) message("Missing expected pairs: ", paste(missing_pairs, collapse = ", "))
  if (length(extra_pairs)) message("Unexpected pairs: ", paste(extra_pairs, collapse = ", "))
  stop("Expected all 47 samples, with only F7 batch 24 absent. Check DATA_DIR and the mapping.")
}
message("Validated ", nrow(sample_map), " samples across 12 batches. F7 is absent from B10 (batch 24).")

read_one <- function(f) {
  sid <- sub("\\.summary\\.csv$", "", basename(f))
  i <- match(sid, sample_map$Sample_ID)
  if (is.na(i)) stop("Sample missing from the batch map: ", sid)
  x <- read.csv(
    f, check.names = FALSE, colClasses = "character",
    na.strings = c("", "NA", "NaN", "nan", ".")
  )
  required <- c("Type", "Filter", "METRIC.Precision", "METRIC.Recall")
  if (!all(required %in% names(x))) stop("Missing required columns: ", f)
  x$Type <- toupper(trimws(x$Type))
  x$Filter <- toupper(trimws(x$Filter))
  keep <- x$Type %in% c("SNP", "INDEL") & !is.na(x$Filter) & x$Filter == "ALL"
  rows <- x[keep, , drop = FALSE]
  if (nrow(rows) != 2L || !setequal(rows$Type, c("SNP", "INDEL"))) {
    stop("Expected one SNP and one INDEL row with Filter = ALL in ", f)
  }

  read_metric <- function(column) {
    value <- suppressWarnings(as.numeric(rows[[column]]))
    if (any(!is.finite(value) | value < 0 | value > 1)) {
      stop("Expected a finite fraction in [0, 1] for ", column, " in ", f)
    }
    value
  }

  data.frame(
    Sample_ID = sid,
    Batch = sample_map$Batch[i],
    Individual = sample_map$Individual[i],
    Type = rows$Type,
    Filter = "ALL",
    Precision = read_metric("METRIC.Precision"),
    Recall = read_metric("METRIC.Recall")
  )
}

pr_values_all <- do.call(rbind, lapply(files, read_one))
if (anyDuplicated(pr_values_all[c("Batch", "Individual", "Type")])) {
  stop("Duplicate batch, individual and variant type in ALL rows.")
}

sample_map$Batch_order <- match(sample_map$Batch, BATCH_ORDER)
sample_map <- sample_map[order(sample_map$Batch_order, match(sample_map$Individual, INDIVIDUALS)), ]
pairing <- reshape(sample_map[c("Batch", "Individual", "Sample_ID")],
                    idvar = "Batch", timevar = "Individual", direction = "wide")
pairing <- pairing[match(BATCH_ORDER, pairing$Batch), c("Batch", paste0("Sample_ID.", INDIVIDUALS))]
names(pairing) <- c("Batch", INDIVIDUALS)

batch_labels <- setNames(paste0("B", seq_along(BATCH_ORDER)), BATCH_ORDER)
panel_keys <- c("SNP_Precision", "INDEL_Precision", "SNP_Recall", "INDEL_Recall")
panel_labels_all <- c("SNP Precision", "INDEL Precision", "SNP Recall", "INDEL Recall")

ids <- c("Batch", "Individual", "Type")
pr_long_all <- rbind(
  data.frame(pr_values_all[ids], Metric = "Precision", Value = pr_values_all$Precision),
  data.frame(pr_values_all[ids], Metric = "Recall", Value = pr_values_all$Recall)
)
complete_grid <- expand.grid(
  Batch = BATCH_ORDER, Individual = INDIVIDUALS,
  Type = c("SNP", "INDEL"), Metric = c("Precision", "Recall"),
  stringsAsFactors = FALSE
)
plot_data_all <- merge(
  complete_grid, pr_long_all, by = c("Batch", "Individual", "Type", "Metric"),
  all.x = TRUE, sort = FALSE
)
plot_data_all$Batch <- factor(plot_data_all$Batch, levels = BATCH_ORDER)
plot_data_all$Individual <- factor(plot_data_all$Individual, levels = INDIVIDUALS)
plot_data_all$Panel <- factor(
  paste(plot_data_all$Type, plot_data_all$Metric, sep = "_"),
  levels = panel_keys, labels = panel_labels_all
)

anchors_all <- data.frame(
  Batch = factor(BATCH_ORDER[1], levels = BATCH_ORDER),
  Panel = factor(rep(panel_labels_all, each = 2), levels = panel_labels_all),
  Value = c(0.95, 1, 0.80, 1, 0.95, 1, 0.80, 1)
)
cutoffs_all <- data.frame(
  Panel = factor(panel_labels_all, levels = panel_labels_all),
  Batch = factor(tail(BATCH_ORDER, 1), levels = BATCH_ORDER),
  Cutoff = c(0.99, 0.90, 0.98, 0.90)
)
cutoffs_all$Label <- sprintf("Cutoff = %.2f", cutoffs_all$Cutoff)

p_all <- ggplot(
  plot_data_all, aes(Batch, Value, color = Individual, group = Individual, linetype = Metric)
) +
  geom_blank(data = anchors_all, aes(Batch, Value), inherit.aes = FALSE) +
  geom_hline(
    data = cutoffs_all, aes(yintercept = Cutoff), inherit.aes = FALSE,
    color = "#333333", linetype = "dotdash", linewidth = 0.65
  ) +
  geom_line(linewidth = 0.65, na.rm = TRUE) +
  geom_point(size = 1.7, na.rm = TRUE) +
  geom_label(
    data = cutoffs_all, aes(Batch, Cutoff, label = Label), inherit.aes = FALSE,
    hjust = 1, vjust = 1.25, size = 3.3, color = "#333333", fill = "white",
    linewidth = 0, label.padding = grid::unit(0.12, "lines"), show.legend = FALSE
  ) +
  facet_wrap(vars(Panel), ncol = 2, scales = "free_y", drop = FALSE) +
  scale_x_discrete(
    limits = BATCH_ORDER, labels = batch_labels, drop = FALSE, expand = expansion(add = 0.4)
  ) +
  scale_color_manual(values = COLORS, breaks = INDIVIDUALS, drop = FALSE, name = "sample") +
  scale_linetype_manual(values = c(Precision = "dashed", Recall = "solid"), guide = "none") +
  scale_y_continuous(
    breaks = scales::breaks_pretty(n = 5), labels = scales::label_number(accuracy = 0.001), expand = expansion(mult = 0)
  ) +
  labs(x = "Batch", y = "Value") +
  guides(color = guide_legend(override.aes = list(linetype = "solid", size = 2.5))) +
  theme_bw(base_size = 12, base_family = "sans") +
  theme(
    panel.border = element_rect(color = "grey20", fill = NA, linewidth = 0.8),
    panel.grid.major.x = element_line(color = "grey92", linewidth = 0.4),
    panel.grid.major.y = element_line(color = "grey88", linewidth = 0.5),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey85", color = "grey20", linewidth = 0.8),
    strip.text = element_text(face = "bold", size = 12, color = "black"),
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1, size = 10),
    axis.title = element_text(size = 13),
    legend.position = "right",
    legend.key = element_blank(),
    panel.spacing = grid::unit(0.45, "cm"),
    plot.margin = margin(10, 12, 10, 10)
  )

pr_stat_all <- pr_long_all
pr_stat_all$Value <- 100 * pr_stat_all$Value
pr_batch_all <- aggregate(Value ~ Batch + Type + Metric, pr_stat_all, mean)
pr_n_all <- aggregate(Value ~ Batch + Type + Metric, pr_stat_all, length)
names(pr_n_all)[4] <- "N_samples"
pr_batch_all <- merge(
  pr_batch_all, pr_n_all, by = c("Batch", "Type", "Metric"), sort = FALSE
)

pr_msd_all <- function(x) {
  c(N_batches = length(x), Mean = mean(x), SD = sd(x))
}
pr_summary_all <- aggregate(Value ~ Type + Metric, pr_batch_all, pr_msd_all)
pr_summary_all <- cbind(
  pr_summary_all[c("Type", "Metric")], as.data.frame(pr_summary_all$Value)
)
pr_summary_all <- pr_summary_all[
  order(
    match(pr_summary_all$Type, c("SNP", "INDEL")),
    match(pr_summary_all$Metric, c("Precision", "Recall"))
  ),
]
pr_summary_all$Filter <- "ALL"
pr_summary_all$Mean_SD <- sprintf(
  "%.2f \u00b1 %.2f%%", pr_summary_all$Mean, pr_summary_all$SD
)

get_pr_text_all <- function(type, metric) {
  pr_summary_all$Mean_SD[pr_summary_all$Type == type & pr_summary_all$Metric == metric]
}

pr_text_all <- paste0(
  "SNP precision and recall were ",
  get_pr_text_all("SNP", "Precision"),
  " and ",
  get_pr_text_all("SNP", "Recall"),
  ", respectively, while indel precision and recall were ",
  get_pr_text_all("INDEL", "Precision"),
  " and ",
  get_pr_text_all("INDEL", "Recall"),
  ", respectively (mean \u00b1 s.d. across 12 batches; ALL calls)."
)

print(pr_summary_all[c("Type", "Metric", "N_batches", "Mean_SD")], row.names = FALSE)
cat("\n", pr_text_all, "\n")
if (interactive()) print(p_all)

if (length(args) == 2L) {
  dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
  for (ext in c("png", "pdf")) {
    ggsave(file.path(args[2], paste0("Figure2b.", ext)), plot = p_all,
           width = 10, height = 6, dpi = 300, bg = "white",
           device = if (ext == "pdf") grDevices::cairo_pdf else ragg::agg_png)
  }
}
