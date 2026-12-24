library(ggplot2)
library(dplyr)
library(RColorBrewer)
library(scales)

df <- read.table("coding.txt", sep = "\t", header = FALSE, stringsAsFactors = FALSE)

coding_rows <- df$V6 %in% c("exonic", "splicing", "exonic;splicing",
                            "splicing;exonic")
df_filtered <- df[coding_rows, ]

raw_exonic <- df_filtered$V9

raw_exonic <- raw_exonic[raw_exonic != "ExonicFunc.refGene"]

classified_data <- ifelse(
  is.na(raw_exonic) | raw_exonic == "" | raw_exonic == "." | raw_exonic == "unknown",
  "unknown",
  raw_exonic
)

plot_data <- data.frame(Category = classified_data) %>%
  filter(!is.na(Category)) %>%
  count(Category) %>%
  mutate(
    Percentage = n / sum(n) * 100,
    Label = paste0(Category, " (", sprintf("%.3f", Percentage), "%)")
  ) %>%
  arrange(desc(n))

final_order <- plot_data$Category
plot_data$Category <- factor(plot_data$Category, levels = final_order)

n_cats <- length(final_order)
getPalette <- colorRampPalette(brewer.pal(8, "Set2"))
custom_colors <- getPalette(n_cats)
names(custom_colors) <- final_order

p <- ggplot(plot_data, aes(x = 2, y = n, fill = Category)) +
  geom_bar(stat = "identity", width = 1, color = "white", linewidth = 0.8) +
  coord_polar(theta = "y", start = 0) +
  xlim(0.5, 3.5) +
  theme_void() +
  scale_fill_manual(
    values = custom_colors,
    labels = plot_data$Label
  ) +
  theme(
    legend.position = "left",
    legend.title = element_blank(),
    legend.text = element_text(size = 20, face = "bold"),
    legend.key.size = unit(1.2, "cm"),
    legend.key.height = unit(1.2, "cm"),
    legend.key.width = unit(1.2, "cm"),
    legend.spacing.y = unit(0.8, "cm"),
    legend.margin = margin(0, -1.5, 0, 0, "cm"),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  guides(fill = guide_legend(byrow = TRUE, label.position = "left", label.hjust = 1))

if (interactive()) print(p)
ggsave("ExonicFunc_Donut.pdf", plot = p, width = 9, height = 6)
