# Summarize refGene annotation results by MAF
library(dplyr)
ID_COL_ANNO <- "rsid"   # rsID column name in the ANNOVAR file header
ID_COL_MAF  <- "rsid"   # rsID column name in the .frq file
MAF_COL_MAF <- "maf"    # MAF column name in the .frq file 
find_col <- function(cols, name, what) {
  idx <- match(tolower(name), tolower(trimws(as.character(cols))))
  if (is.na(idx)) {
    stop(what, ": column '", name, "' not found. Available columns: ", paste(cols, collapse = ", "))
  }
  idx
}

df_anno <- read.table("./annovar_my_results.hg38_multianno.txt",
                      sep = "\t", header = FALSE, stringsAsFactors = FALSE,
                      comment.char = "", fill = TRUE, quote = "")
header_names <- as.character(unlist(df_anno[1, ]))

id_idx <- find_col(header_names, ID_COL_ANNO, "ANNOVAR header")
cat("ANNOVAR rsID is in column ", id_idx, " (R column name ", names(df_anno)[id_idx],
    ", header ", header_names[id_idx], ")\n", sep = "")
pick_id <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x) | x %in% c("", ".", "NA", "na")] <- NA_character_
  tolower(x)
}

df_anno$key <- pick_id(df_anno[[id_idx]])

df_anno <- df_anno[!is.na(df_anno$V6) & df_anno$V6 != "Func.refGene", ]

cat("Annovar file loaded: ", nrow(df_anno), " variants\n")
cat("Variants without an ID (. / empty / NA): ", sum(is.na(df_anno$key)), "\n")

# ========== 2. Read the MAF file and create keys by ID ==========
df_maf <- read.table("frequency.frq",
                     sep = "", header = TRUE, stringsAsFactors = FALSE)

id_m  <- find_col(names(df_maf), ID_COL_MAF,  ".frq")
maf_m <- find_col(names(df_maf), MAF_COL_MAF, ".frq")
cat(".frq: ID column = ", names(df_maf)[id_m], ", MAF column = ", names(df_maf)[maf_m], "\n", sep = "")

df_maf_both <- data.frame(
  key = pick_id(df_maf[[id_m]]),
  MAF = df_maf[[maf_m]],
  stringsAsFactors = FALSE
)
df_maf_both <- df_maf_both %>%
  filter(!is.na(key)) %>%
  distinct(key, .keep_all = TRUE)     

cat("MAF file loaded: ", nrow(df_maf), " original rows, ", nrow(df_maf_both), " valid unique IDs\n")

# ========== 3. Merge by ID ==========
df_merged <- df_anno %>%
  left_join(df_maf_both, by = "key")

matched <- sum(!is.na(df_merged$MAF))
cat("Successfully matched MAF: ", matched, "; unmatched: ", nrow(df_merged) - matched, "\n")

# Write unmatched IDs to a file
unmatched <- df_merged %>%
  filter(is.na(MAF)) %>%
  mutate(source_file = "annovar_my_results.hg38_multianno.txt") %>%
  select(source_file, key, V1, V2, V4, V5, V6)

write.table(unmatched, "unmatched_keys.txt", sep = "\t",
            row.names = FALSE, quote = FALSE, na = ".")
cat("Unmatched keys saved to unmatched_keys.txt (", nrow(unmatched), " in total)\n")

# ========== 4. Divide MAF into three groups ==========
df_merged$MAF_group <- cut(
  df_merged$MAF,
  breaks = c(-Inf, 0.005, 0.05, Inf),
  labels = c("MAF<0.5%", "0.5%≤MAF≤5%", "MAF>5%"),
  right = TRUE, include.lowest = TRUE
)

# Match the Table S2 definition and both Python summaries at the lower boundary.
df_merged$MAF_group[!is.na(df_merged$MAF) & df_merged$MAF == 0.005] <- "0.5%≤MAF≤5%"

# ========== Func.refGene classification ==========
raw_func <- df_merged$V6

df_merged$Location <- case_when(
  raw_func %in% c("ncRNA_intronic", "ncRNA_exonic", "ncRNA_splicing", "ncRNA_exonic;splicing","ncRNA_UTR5") ~ "ncRNA",
  raw_func %in% c("exonic", "splicing", "exonic;splicing") ~ "coding and splicing regions",
  raw_func %in% c("UTR3", "UTR5", "UTR5;UTR3") ~ "UTR5/UTR3",
  raw_func %in% c("upstream", "downstream", "upstream;downstream") ~ "upstream/downstream",
  raw_func == "intergenic" ~ "intergenic",
  raw_func == "intronic" ~ "intronic",
  is.na(raw_func) | raw_func == "" | raw_func == "." ~ "unknown",

  TRUE ~ "unknown"
)

# ========== ExonicFunc.refGene classification ==========
coding_mask <- df_merged$Location == "coding and splicing regions"

df_merged$Function <- NA
df_merged$Function[coding_mask] <- case_when(
  df_merged$V9[coding_mask] %in% c("synonymous") ~ "Synonymous",
  df_merged$V9[coding_mask] %in% c("nonsynonymous") ~ "Nonsynonymous",
  df_merged$V9[coding_mask] %in% c("stoploss") ~ "Stoploss",
  df_merged$V9[coding_mask] %in% c("stopgain") ~ "Stopgain",
  df_merged$V9[coding_mask] %in% c("startloss") ~ "Startloss",
  df_merged$V9[coding_mask] %in% c("startgain", "startgain SNV") ~ "Startgain",
  df_merged$V9[coding_mask] %in% c("frameshift") ~ "Frameshift",
  df_merged$V9[coding_mask] %in% c("nonframeshift") ~ "Nonframeshift",
  df_merged$V9[coding_mask] %in% c(".", "unknown", "", "NA") ~ "Unknown",
  TRUE ~ "Unknown"
)

# ========== Summarize Location * MAF ==========
loc_order <- c("intergenic", "intronic", "ncRNA", "UTR5/UTR3",
               "upstream/downstream", "coding and splicing regions", "unknown")

loc_table <- df_merged %>%
  filter(!is.na(MAF_group)) %>%
  count(Location, MAF_group) %>%
  tidyr::spread(MAF_group, n, fill = 0) %>%
  mutate(Location = factor(Location, levels = loc_order)) %>%
  arrange(Location) %>%
  as.data.frame()

maf_cols <- c("MAF<0.5%", "0.5%≤MAF≤5%", "MAF>5%")
for (c in maf_cols) {
  if (!c %in% names(loc_table)) loc_table[[c]] <- 0
}
loc_table <- loc_table[, c("Location", maf_cols)]

# ========== Summarize Function * MAF ==========
func_order <- c("Synonymous", "Nonsynonymous", "Stoploss", "Stopgain",
                "Startloss", "Startgain",
                "Frameshift", "Nonframeshift", "Unknown")

func_table <- df_merged %>%
  filter(!is.na(MAF_group), !is.na(Function)) %>%
  count(Function, MAF_group) %>%
  tidyr::spread(MAF_group, n, fill = 0) %>%
  mutate(Function = factor(Function, levels = func_order)) %>%
  arrange(Function) %>%
  as.data.frame()

for (c in maf_cols) {
  if (!c %in% names(func_table)) func_table[[c]] <- 0
}
func_table <- func_table[, c("Function", maf_cols)]

# ========== 9. Output results ==========
cat("\n========== Location summary (column 6, 7 categories) ==========\n")
print(loc_table, row.names = FALSE)

cat("\n========== Function summary (column 9, coding and splicing regions only) ==========\n")
print(func_table, row.names = FALSE)
write.table(loc_table, "loc_stats.txt", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(func_table, "func_stats.txt", sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nResults saved to loc_stats.txt and func_stats.txt\n")
