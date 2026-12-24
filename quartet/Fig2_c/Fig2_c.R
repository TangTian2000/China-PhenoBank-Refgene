library(ggplot2)

args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) stop("Usage: Rscript Fig2_c.R [input_dir] [output_dir]")
DATA_DIR <- if (length(args)) args[1] else "data"
MENDEL_FILE <- file.path(DATA_DIR, "mendelian", "mendelian_counts.txt")
TWINS_FILE <- file.path(DATA_DIR, "twins_concordance_variants.txt")
for (path in c(MENDEL_FILE, TWINS_FILE)) {
  if (!file.exists(path)) stop("Missing input file: ", path, ". See data/README.md.")
}

MENDEL_SCOPE <- "all"
TWINS_METRIC <- "jaccard"
F7_REPLACEMENT <- "Quartet_F7_1"

MENDEL_Y <- if (MENDEL_SCOPE == "all") {
  c(lower = 0.98, upper = 1.00, step = 0.005)
} else {
  c(lower = 0.94, upper = 1.00, step = 0.02)
}
TWINS_Y <- if (TWINS_METRIC == "common") {
  c(lower = 0.99, upper = 1.00, step = 0.002)
} else {
  c(lower = 0.85, upper = 1.00, step = 0.05)
}
TWINS_FILTER <- "PASS_DP20_GQ30"
BATCH_OVERRIDES <- c(
  "Quartet_M8_1_FP200002519_SP2106300603" = "1_FP200002519",
  "Quartet_M8_1_FP200002519_SP2106300643" = "1_FP200002514"
)

BATCH_ORDER <- c("1", "1_b3", "1_b4", "18", "19", "20", "21", "22",
                 "23", "24", "1_FP200002519", "1_FP200002514")
if (!MENDEL_SCOPE %in% c("all", "nonref")) stop("Invalid MENDEL_SCOPE.")
if (!TWINS_METRIC %in% c("jaccard", "union", "common")) stop("Invalid TWINS_METRIC.")
BATCH_LABELS <- setNames(paste0("B", seq_along(BATCH_ORDER)), BATCH_ORDER)

assign_batch <- function(ids) {
  if (anyNA(ids) || any(!grepl("^Quartet_(D5|D6|F7|M8)_.+$", ids))) {
    stop("Unrecognized Quartet sample names.")
  }
  individual <- sub("^Quartet_(D5|D6|F7|M8)_.*$", "\\1", ids)
  raw <- sub("^Quartet_(D5|D6|F7|M8)_", "", ids)
  core <- sub("^(1_FP[0-9]+)_SP[0-9]+$", "\\1", raw)
  core <- sub("^21_AUTO[[:alnum:]_]+$", "21", core)
  aliases <- c("1_FP20002519" = "1_FP200002519",
               "1_FP20002514" = "1_FP200002514",
               "1_FP20002516" = "1_FP200002516")
  at <- match(core, names(aliases))
  core[!is.na(at)] <- unname(aliases[at[!is.na(at)]])
  batch <- core
  batch[individual == "D6" & core == "1_FP200002516"] <- "1"
  rule <- ifelse(individual == "D6" & core == "1_FP200002516", "D6_FP200002516_to_batch_1",
                 ifelse(core != raw, "remove_SP_or_AUTO_tag", "exact_suffix"))
  override <- match(ids, names(BATCH_OVERRIDES))
  selected <- !is.na(override)
  batch[selected] <- unname(BATCH_OVERRIDES[override[selected]])
  rule[selected] <- "user_confirmed_batch_override"
  out <- data.frame(Sample_ID = ids, Individual = individual,
                     Raw_suffix = raw, Batch = batch, Mapping_rule = rule,
                     stringsAsFactors = FALSE)
  if (any(!batch %in% BATCH_ORDER)) {
    print(out[!batch %in% BATCH_ORDER, , drop = FALSE])
    stop("Unrecognized batches shown above. Check the batch identifiers.")
  }
  out
}

check_map <- function(m, dataset) {
  m <- unique(m)
  key <- paste(m$Individual, m$Batch, sep = "|")
  bad <- duplicated(key) | duplicated(key, fromLast = TRUE)
  if (any(bad)) {
    print(m[bad, , drop = FALSE])
    stop("Multiple samples per individual/batch in ", dataset)
  }
  m$Dataset <- dataset
  m
}

ratio <- function(a, b) {
  out <- rep(NA_real_, length(a))
  ok <- b > 0
  out[ok] <- a[ok] / b[ok]
  out
}

z <- trimws(readLines(MENDEL_FILE, warn = FALSE))
trio_lines <- z[grepl("^TRIO[[:space:]]", z)]
if (!length(trio_lines)) stop("No TRIO definitions in the original Mendelian file.")
parts <- strsplit(trio_lines, "[[:space:]]+")
if (any(lengths(parts) != 5L)) stop("Each TRIO line must have five fields.")
m <- as.data.frame(do.call(rbind, parts)[, 2:5, drop = FALSE], stringsAsFactors = FALSE)
names(m) <- c("original_trio_id", "child", "father", "mother")
if (any(!grepl("^[0-9]+$", m$original_trio_id))) stop("Invalid original TRIO IDs.")
m$original_trio_id <- suppressWarnings(as.integer(m$original_trio_id))
n <- nrow(m)
if (anyNA(m$original_trio_id) || anyDuplicated(m$original_trio_id) ||
    !identical(sort(m$original_trio_id), seq_len(n))) stop("TRIO IDs must cover 1..N exactly.")
m <- m[order(m$original_trio_id), , drop = FALSE]
for (key in c("ngood", "ngood_alt", "nmerr", "nmissing", "nfail")) {
  line <- z[grepl(paste0("^", key, "[[:space:]]"), z)]
  if (length(line) != 1L) stop("Missing or duplicate per-trio count row: ", key)
  v <- suppressWarnings(as.numeric(strsplit(line, "[[:space:]]+")[[1]][-1]))
  if (length(v) != n || any(!is.finite(v) | v < 0 | v != floor(v))) {
    stop("Invalid count vector or wrong TRIO/count length: ", key)
  }
  m[[key]] <- v[m$original_trio_id]
}
if (any(m$ngood_alt > m$ngood)) stop("ngood_alt cannot exceed ngood.")
mc <- assign_batch(m$child)
mf <- assign_batch(m$father)
mm <- assign_batch(m$mother)
if (any(!mc$Individual %in% c("D5", "D6")) ||
    any(mf$Individual != "F7") || any(mm$Individual != "M8")) stop("Unexpected trio roles.")
map_m <- check_map(assign_batch(unique(c(m$child, m$father, m$mother))), "Mendelian")
all_trios <- m
within_m <- mc$Batch == mf$Batch & mc$Batch == mm$Batch
m$Batch <- mc$Batch
m$Father_batch <- mf$Batch
m$Mother_batch <- mm$Batch
m$Child_individual <- mc$Individual
m <- m[within_m, , drop = FALSE]
if (!nrow(m)) stop("No within-batch trios found.")
if (any(m$Batch == "24")) stop("Trio results for batch 24 conflict with the stated missing F7/24 sample.")
if (anyDuplicated(m[c("Batch", "Child_individual")])) stop("Duplicate within-batch child trios.")
m$MC_all <- ratio(m$ngood, m$ngood + m$nmerr)
m$MC_nonref <- ratio(m$ngood_alt, m$ngood_alt + m$nmerr)
m$Value <- if (MENDEL_SCOPE == "all") m$MC_all else m$MC_nonref
m <- m[order(match(m$Batch, BATCH_ORDER), m$Child_individual), , drop = FALSE]
message("Within-batch trios retained: ", nrow(m), " / ", n)

t <- read.table(
  TWINS_FILE, header = TRUE, sep = "", quote = "", comment.char = "",
  check.names = FALSE, colClasses = "character",
  na.strings = c("", "NA", "NaN", "nan", "."), fileEncoding = "UTF-8-BOM"
)
count_cols <- c("N_D5", "N_D6", "Total_Common", "Only_D5", "Only_D6",
                "Total_Union", "GT_Match", "GT_Mismatch")
rate_cols <- c("Common_GT_Concordance", "Union_GT_Reproducibility")
required <- c("Sample_Pair", "Filter", count_cols, rate_cols)
if (!all(required %in% names(t))) {
  stop("Missing twins columns: ", paste(setdiff(required, names(t)), collapse = ", "))
}
t <- t[!is.na(t$Filter) & t$Filter == TWINS_FILTER, , drop = FALSE]
if (!nrow(t)) stop("No twins rows for filter: ", TWINS_FILTER)
pairs <- strsplit(t$Sample_Pair, "__VS__", fixed = TRUE)
if (any(lengths(pairs) != 2L)) stop("Sample_Pair must contain exactly one __VS__ separator.")
left <- vapply(pairs, function(x) x[1], character(1))
right <- vapply(pairs, function(x) x[2], character(1))
a <- assign_batch(left)
b <- assign_batch(right)
roles_ok <- (a$Individual == "D5" & b$Individual == "D6") |
            (a$Individual == "D6" & b$Individual == "D5")
if (!all(roles_ok)) stop("Expected D5/D6 twin pairs only.")
map_t <- check_map(assign_batch(unique(c(left, right))), "Twins")
t$D5_sample <- ifelse(a$Individual == "D5", left, right)
t$D6_sample <- ifelse(a$Individual == "D6", left, right)
t$Batch <- a$Batch
t <- t[a$Batch == b$Batch, , drop = FALSE]
if (!nrow(t)) stop("No within-batch twin pairs found.")
if (anyDuplicated(t$Batch)) stop("Multiple twins results per batch for the selected filter.")
for (key in c(count_cols, rate_cols)) {
  raw <- t[[key]]
  v <- suppressWarnings(as.numeric(raw))
  if (any(!is.na(raw) & is.na(v))) stop("Non-numeric twins column: ", key)
  if (key %in% count_cols) {
    if (any(!is.finite(v) | v < 0 | v != floor(v))) stop("Invalid twins count: ", key)
  } else if (any(!is.na(v) & (!is.finite(v) | v < 0 | v > 1))) stop("Invalid twins rate: ", key)
  t[[key]] <- v
}
if (any(t$GT_Match + t$GT_Mismatch != t$Total_Common) ||
    any(t$N_D5 != t$Total_Common + t$Only_D5) ||
    any(t$N_D6 != t$Total_Common + t$Only_D6) ||
    any(t$Total_Union != t$Total_Common + t$Only_D5 + t$Only_D6)) {
  stop("Twins counts do not satisfy the expected common/union/GT identities.")
}
t$Common_GT_calculated <- ratio(t$GT_Match, t$Total_Common)
t$Union_GT_calculated <- ratio(t$GT_Match, t$Total_Union)

t$Jaccard_denominator <- t$N_D5 + t$N_D6 - t$GT_Match
if (any(t$Jaccard_denominator != t$Total_Union + t$GT_Mismatch)) {
  stop("GT-aware Jaccard denominator is inconsistent with the input counts.")
}
t$Jaccard <- ratio(t$GT_Match, t$Jaccard_denominator)
for (key in rate_cols) {
  calculated <- if (key == "Common_GT_Concordance") t$Common_GT_calculated else t$Union_GT_calculated
  ok <- is.finite(t[[key]]) & is.finite(calculated)
  if (any(abs(t[[key]][ok] - calculated[ok]) > 1e-6)) stop("Stored rate disagrees with counts: ", key)
}
t$Value <- switch(TWINS_METRIC,
  jaccard = t$Jaccard,
  union = t$Union_GT_calculated,
  common = t$Common_GT_calculated)
valid <- is.finite(t$Jaccard) & is.finite(t$Union_GT_calculated) &
         is.finite(t$Common_GT_calculated)
if (any(t$Jaccard[valid] > t$Union_GT_calculated[valid] + 1e-12) ||
    any(t$Union_GT_calculated[valid] > t$Common_GT_calculated[valid] + 1e-12)) {
  stop("Expected Jaccard index <= union <= common for the same call sets.")
}
t <- t[order(match(t$Batch, BATCH_ORDER)), , drop = FALSE]
message("Within-batch twin pairs retained: ", nrow(t))

top <- merge(expand.grid(Batch = BATCH_ORDER, Series = c("D5", "D6"), stringsAsFactors = FALSE),
              data.frame(Batch = m$Batch, Series = m$Child_individual, Value = m$Value),
              by = c("Batch", "Series"), all.x = TRUE, sort = FALSE)
bottom <- data.frame(Batch = BATCH_ORDER, Series = "D5 vs D6",
                      Value = t$Value[match(BATCH_ORDER, t$Batch)])
top_label <- if (MENDEL_SCOPE == "all") "Trio Mendelian consistency (all)" else "Trio Mendelian consistency (non-reference)"
bottom_label <- switch(TWINS_METRIC,
  jaccard = "Twin reproducibility (Jaccard index)",
  union = "Twin reproducibility (union)",
  common = "Twin GT concordance (common)")
top$Metric <- top_label
bottom$Metric <- bottom_label
plot_data <- rbind(top, bottom)
plot_data$Batch <- factor(plot_data$Batch, levels = BATCH_ORDER)
plot_data$Series <- factor(plot_data$Series, levels = c("D5", "D6", "D5 vs D6"))
plot_data$Metric <- factor(plot_data$Metric, levels = c(top_label, bottom_label))
if (!any(is.finite(top$Value)) || !any(is.finite(bottom$Value))) stop("A panel has no finite values.")
if (nrow(m) != 22L || nrow(t) != 12L) {
  warning("Expected 22 within-batch trios and 12 twin pairs. Check plot_data for missing values.")
}

b10_children <- c("Quartet_D5_24", "Quartet_D6_24")
extra_mc <- all_trios[
  all_trios$child %in% b10_children &
    all_trios$mother == "Quartet_M8_24" &
    all_trios$father == F7_REPLACEMENT,
  , drop = FALSE
]
if (nrow(extra_mc) != 2L || !setequal(extra_mc$child, b10_children)) {
  stop("Expected one B10 trio for each child with Quartet_M8_24 and ", F7_REPLACEMENT, ".")
}

extra_mc <- extra_mc[match(b10_children, extra_mc$child), , drop = FALSE]
extra_mc$Series <- assign_batch(extra_mc$child)$Individual
extra_mc$Batch <- "24"
extra_mc$Batch_label <- unname(BATCH_LABELS["24"])
extra_mc$Father_batch <- unname(assign_batch(F7_REPLACEMENT)$Batch)
extra_mc$Reference_mode <- "Cross-batch F7 replacement"
extra_mc$MC_all <- ratio(extra_mc$ngood, extra_mc$ngood + extra_mc$nmerr)
extra_mc$MC_nonref <- ratio(extra_mc$ngood_alt, extra_mc$ngood_alt + extra_mc$nmerr)
extra_mc$Value <- if (MENDEL_SCOPE == "all") extra_mc$MC_all else extra_mc$MC_nonref
if (any(!is.finite(extra_mc$Value))) stop("Invalid Mendelian consistency for a B10 trio.")

plot_cross <- plot_data
target_rows <- plot_cross$Metric == top_label & plot_cross$Batch == "24"
if (sum(target_rows) != 2L || any(is.finite(plot_cross$Value[target_rows]))) {
  stop("Expected exactly two missing Mendelian values in B10.")
}
plot_cross$Value[target_rows] <- extra_mc$Value[
  match(as.character(plot_cross$Series[target_rows]), extra_mc$Series)
]
plot_cross$F7_replaced <- target_rows
stopifnot(identical(plot_cross$Value[!target_rows], plot_data$Value[!target_rows]))
message(
  "B10 uses ", F7_REPLACEMENT, " from ", unname(BATCH_LABELS[extra_mc$Father_batch[1]]),
  " for both Mendelian trios. All twin pairs remain within batch."
)

Y_AXES <- data.frame(
  Metric = c(top_label, bottom_label),
  Lower = c(MENDEL_Y["lower"], TWINS_Y["lower"]),
  Upper = c(MENDEL_Y["upper"], TWINS_Y["upper"]),
  Step = c(MENDEL_Y["step"], TWINS_Y["step"]),
  row.names = NULL
)
if (any(!is.finite(as.matrix(Y_AXES[c("Lower", "Upper", "Step")]))) ||
    any(Y_AXES$Lower < 0 | Y_AXES$Upper > 1 |
        Y_AXES$Lower >= Y_AXES$Upper | Y_AXES$Step <= 0)) {
  stop("Invalid Y axis settings.")
}

axis_anchors <- data.frame(
  Batch = factor(BATCH_ORDER[1], levels = BATCH_ORDER),
  Metric = factor(rep(c(top_label, bottom_label), each = 2),
                  levels = c(top_label, bottom_label)),
  Value = as.vector(base::t(as.matrix(Y_AXES[c("Lower", "Upper")]))))
axis_breaks <- function(limits) {
  hit <- which(abs(Y_AXES$Lower - limits[1]) < 1e-8 &
               abs(Y_AXES$Upper - limits[2]) < 1e-8)
  if (length(hit) == 1L) {
    return(seq(Y_AXES$Lower[hit], Y_AXES$Upper[hit], by = Y_AXES$Step[hit]))
  }
  scales::breaks_pretty(n = 4)(limits)
}

make_family_plot <- function(values) {
  ggplot(values, aes(x = Batch, y = Value, color = Series, group = Series)) +
    geom_blank(data = axis_anchors, aes(Batch, Value), inherit.aes = FALSE) +
    geom_line(data = values[values$Series != "D5", ],
                linewidth = 0.65, na.rm = TRUE) +
    geom_line(data = values[values$Series == "D5", ],
                linewidth = 0.85, linetype = "dashed", na.rm = TRUE) +
    geom_point(data = values[values$Series != "D5", ],
                 shape = 16, size = 1.6, na.rm = TRUE) +
    geom_point(data = values[values$Series == "D5", ],
                 shape = 1, size = 3.0, stroke = 0.8, na.rm = TRUE) +
    facet_wrap(~Metric, ncol = 1, scales = "free_y", drop = FALSE) +
    scale_x_discrete(limits = BATCH_ORDER, labels = BATCH_LABELS,
                     drop = FALSE, expand = expansion(add = 0.4)) +
    scale_color_manual(values = c(D5 = "#4CC3D9", D6 = "#7BC8A4", "D5 vs D6" = "#F16745"),
                         breaks = c("D5", "D6", "D5 vs D6"),
                         drop = FALSE, name = "sample") +
    guides(color = guide_legend(override.aes = list(
      linetype = c("dashed", "solid", "solid"),
      shape = c(1, 16, 16), size = c(3.0, 1.6, 1.6), stroke = 0.8))) +
    scale_y_continuous(breaks = axis_breaks,
      labels = scales::label_number(accuracy = 0.001),
      expand = expansion(mult = 0)) +
    labs(x = "Batch", y = "Value") +
    theme_bw(base_size = 12, base_family = "sans") +
    theme(panel.border = element_rect(color = "grey20", fill = NA, linewidth = 0.8),
      panel.grid.major.x = element_line(color = "grey92", linewidth = 0.4),
      panel.grid.major.y = element_line(color = "grey88", linewidth = 0.5),
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey85", color = "grey20", linewidth = 0.8),
      strip.text = element_text(face = "bold", size = 12),
      axis.text = element_text(color = "black"),
      axis.text.x = element_text(angle = 0, hjust = 0.5, size = 10),
      axis.title = element_text(size = 13),
      legend.position = "right", legend.key = element_blank(),
      panel.spacing = grid::unit(0.25, "cm"), plot.margin = margin(10, 12, 10, 10))
}

p <- make_family_plot(plot_data)
p_cross <- make_family_plot(plot_cross)

family_values <- plot_cross[is.finite(plot_cross$Value), , drop = FALSE]
for (key in c("Batch", "Series", "Metric")) {
  family_values[[key]] <- as.character(family_values[[key]])
}
if (anyDuplicated(family_values[c("Batch", "Series", "Metric")])) {
  stop("Duplicate batch, series and metric combination.")
}
if (!setequal(unique(family_values$Metric), c(top_label, bottom_label))) {
  stop("The plotted metrics do not match the analysis settings.")
}

is_mc_row <- family_values$Metric == top_label
family_values$Value[is_mc_row] <- 100 * family_values$Value[is_mc_row]
family_batch_stats <- aggregate(Value ~ Batch + Metric, family_values, mean)
family_summary <- aggregate(
  Value ~ Metric, family_batch_stats,
  function(x) c(N_batches = length(x), Mean = mean(x), SD = sd(x))
)
family_summary <- cbind(family_summary["Metric"], as.data.frame(family_summary$Value))
is_mc <- family_summary$Metric == top_label
display_scale <- ifelse(is_mc, 1, 100)
family_summary$Mean_SD <- sprintf(
  "%.2f \u00b1 %.2f%%",
  display_scale * family_summary$Mean,
  display_scale * family_summary$SD
)

print(family_summary[c("Metric", "N_batches", "Mean_SD")], row.names = FALSE)
if (MENDEL_SCOPE == "all" && TWINS_METRIC == "jaccard") {
  family_text <- paste0(
    "Trio-based Mendelian consistency was ", family_summary$Mean_SD[is_mc],
    ", and twin reproducibility, assessed using the Jaccard index, was ",
    family_summary$Mean_SD[!is_mc], " (mean \u00b1 s.d. across batches)."
  )
  cat("\n", family_text, "\n")
}

if (interactive()) print(p_cross)

if (length(args) == 2L) {
  dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
  for (ext in c("png", "pdf")) {
    ggsave(file.path(args[2], paste0("Figure2c.", ext)), plot = p_cross,
           width = 10, height = 6, dpi = 300, bg = "white",
           device = if (ext == "pdf") grDevices::cairo_pdf else ragg::agg_png)
  }
}
