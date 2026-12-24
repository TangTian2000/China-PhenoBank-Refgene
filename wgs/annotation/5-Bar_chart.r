library(ggplot2)
library(dplyr)
df <- read.table("frq_figure.txt", sep = " ", header = TRUE, stringsAsFactors = FALSE)
df$Type <- toupper(df$Type)
af_breaks <- c(0, 0.005, 0.01, 0.05, 0.5)
af_labels <- c("<0.005", "0.005-0.01", "0.01-0.05", "0.05-0.5")

df$AF_group <- cut(df$AF, breaks = af_breaks, labels = af_labels,
                   right = TRUE, include.lowest = TRUE)
df_count <- df %>% count(AF_group, Type, name = "Count")
df_count <- df_count %>% filter(!is.na(AF_group))
na_count <- sum(is.na(df$AF_group))
df_count$AF_group <- factor(df_count$AF_group, levels = af_labels)

type_order <- c( "INDEL","SNP")
type_order <- type_order[type_order %in% unique(df_count$Type)]
df_count$Type <- factor(df_count$Type, levels = type_order)
custom_colors <- c("SNP" = "#4A7FB5", "INDEL" = "#C85A4F")
p <- ggplot(df_count, aes(x = AF_group, y = Count, fill = Type)) +
  geom_bar(stat = "identity", width = 0.5, color = "white", linewidth = 0.5) +
  scale_y_continuous(
    labels = scales::unit_format(unit = "", scale = 1e-6),
    expand = expansion(mult = c(0, 0.1))  
  ) +
  scale_fill_manual(values = custom_colors, drop = FALSE) +
  labs(
    x = "Minor Allele Frequency (MAF)",
    y = "Number of Variants (millions)",
    fill = "Type"
  ) +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = 26, face = "bold", margin = margin(t = 12)),
    axis.title.y = element_text(size = 26, face = "bold", margin = margin(r = 12)),
    axis.text.x  = element_text(size = 20),
    axis.text.y  = element_text(size = 20),
    axis.ticks   = element_line(linewidth = 0.8),
    axis.line    = element_line(linewidth = 0.8),
    axis.ticks.length = unit(0.3, "cm"),
    legend.title = element_text(size = 24, face = "bold"),
    legend.text  = element_text(size = 22),
    legend.key.size = unit(1.2, "cm"),
    legend.position = "right",
    plot.margin = margin(20, 40, 20, 20, "pt")
  )
ggsave("stacked_bar.pdf", plot = p, width = 7, height = 6)
ggsave("stacked_bar.png", plot = p, width = 7, height = 6, dpi = 300)
