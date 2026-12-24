# Draw a donut chart
library(ggplot2)
library(dplyr)
library(RColorBrewer)
library(scales)

df <- read.table("./location.txt", sep = "\t", header = FALSE, stringsAsFactors = FALSE)

raw_func <- df$V6

raw_func <- raw_func[raw_func != "Func.refGene"]

classified_data <- case_when(
  raw_func %in% c("ncRNA_intronic", "ncRNA_exonic", "ncRNA_splicing", "ncRNA_exonic;splicing") ~ "ncRNA",

  raw_func %in% c("exonic", "splicing", "exonic;splicing") ~ "coding and splicing regions",

  raw_func %in% c("UTR3", "UTR5", "UTR5;UTR3") ~ "UTR5/UTR3",

  raw_func %in% c("upstream", "downstream", "upstream;downstream") ~ "upstream/downstream",

  raw_func == "intergenic" ~ "intergenic",

  raw_func == "intronic" ~ "intronic",

  is.na(raw_func) | raw_func == "" | raw_func == "." ~ "unknown",

  TRUE ~ "unknown"
)

plot_data <- data.frame(Category = classified_data) %>%
  filter(!is.na(Category)) %>%
  count(Category) %>%
  mutate(
    Percentage = n / sum(n) * 100,
    Label = paste0(Category, " (", sprintf("%.3f", Percentage), "%)")
  ) %>%
  arrange(desc(n))

desired_order <- c(
  "intergenic",
  "intronic",
  "ncRNA",
  "UTR5/UTR3",
  "upstream/downstream",
  "coding and splicing regions",
  "unknown"
)
desired_order <- desired_order[desired_order %in% plot_data$Category]
other_order <- setdiff(plot_data$Category, desired_order)
final_order <- c(desired_order, other_order)

plot_data$Category <- factor(plot_data$Category, levels = final_order)
plot_data <- plot_data %>% arrange(Category) %>%
  mutate(Label = paste0(Category, " (", sprintf("%.3f", Percentage), "%)"))

custom_colors <- c(
  "intergenic" = "#89BED8",
  "intronic" = "#2E76A7",
  "ncRNA" = "#A6D6A8",
  "UTR5/UTR3" = "#73B665",
  "upstream/downstream" = "#987BAB",
  "coding and splicing regions" = "#E8786E",
  "unknown" = "#7B6886"
)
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
    legend.margin = margin(0, -3, 0, 0, "cm"),     
    plot.margin = margin(10, 10, 10, 10)   
  ) +
  guides(fill = guide_legend(byrow = TRUE, label.position = "left", label.hjust = 1))
ggsave("Literature_Style_Donut_d.pdf", plot = p, width = 9, height = 6)
ggsave("Literature_Style_Donut_d.png", plot = p, width = 9, height = 6, dpi = 300)
