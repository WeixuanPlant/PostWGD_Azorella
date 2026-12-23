# Set the working directory to this folder before sourcing the script.
# The legend uses ggplot2 3.5.0 or later.
library(ggplot2)

input_file <- "02_nicheoverlap.csv"
if (!file.exists(input_file)) input_file <- file.choose()

matrix_csv <- read.csv(input_file, check.names = FALSE, na.strings = c("NA", ""))
row_order <- matrix_csv[[2]]
column_order <- names(matrix_csv)[-(1:2)]
scores <- as.matrix(matrix_csv[, -(1:2), drop = FALSE])

observed <- which(!is.na(scores), arr.ind = TRUE)
overlap <- data.frame(
  row_taxon = row_order[observed[, "row"]],
  column_taxon = column_order[observed[, "col"]],
  schoener_d = scores[observed]
)
stopifnot(
  nrow(overlap) == 55L,
  !anyDuplicated(overlap[c("row_taxon", "column_taxon")]),
  all(overlap$schoener_d >= 0 & overlap$schoener_d <= 1)
)

# Preserve the order of the original matrix.
overlap$column_taxon <- factor(overlap$column_taxon, levels = column_order)
overlap$row_taxon <- factor(overlap$row_taxon, levels = rev(row_order))
overlap$emphasis <- ifelse(overlap$schoener_d >= 0.65, "bold", "plain")

# Italicize botanical names and keep the rank abbreviation upright.
taxon_labels <- function(names) {
  parts <- strsplit(names, " subsp. ", fixed = TRUE)
  as.expression(lapply(parts, function(x) {
    if (length(x) == 1L) return(bquote(italic(.(x[1]))))
    bquote(italic(.(x[1])) ~ "subsp." ~ italic(.(x[2])))
  }))
}

heat_map <- ggplot(overlap, aes(column_taxon, row_taxon)) +
  geom_tile(aes(fill = schoener_d), colour = "white", linewidth = 0.5) +
  geom_text(
    aes(label = sprintf("%.2f", schoener_d), fontface = emphasis),
    colour = "#173337", size = 3.6
  ) +
  scale_x_discrete(labels = taxon_labels, expand = expansion(add = 0.5)) +
  scale_y_discrete(labels = taxon_labels, expand = expansion(add = 0.5)) +
  scale_fill_gradientn(
    colours = c("#F7FCFA", "#D9EFE9", "#3B9284", "#0E4749"),
    limits = c(0, 1), breaks = seq(0, 1, by = 0.2),
    name = expression("Schoener's " * italic(D))
  ) +
  coord_fixed() +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(colour = "black", angle = 53, hjust = 1, vjust = 1),
    axis.text.y = element_text(colour = "black", hjust = 1),
    legend.position = "inside",
    legend.position.inside = c(0.83, 0.70),  # x, y
    legend.justification.inside = c(0.5, 0.5),
    legend.margin = margin(0, 0, 0, 0)
  )

print(heat_map)
ggsave("Fig4_azorella_niche_overlap.png", heat_map, width = 9, height = 7, dpi = 300, bg = "white")
ggsave("Fig4_azorella_niche_overlap.pdf", heat_map, width = 9, height = 7, bg = "white")
