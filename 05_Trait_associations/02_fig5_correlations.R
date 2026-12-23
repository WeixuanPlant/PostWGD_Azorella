# Set the working directory to 05_Trait_associations before sourcing.
library(ape)
library(caper)
library(ggplot2)
library(cowplot)

output_dir <- "."
input_dir <- output_dir
tree_file <- file.path("../01_HybSeq_recovery/03_Treeoutput/03_PacBio_AssmbeledIllumina", "loci_gt07_n19_paralogs_Azorella.astral.reroot.treefile")
trait_file <- file.path(input_dir, "A.infor.sto.gps.csv")
stopifnot(file.exists(tree_file), file.exists(trait_file))

Azorella.merged <- read.tree(tree_file)
tax <- read.csv(trait_file)
stopifnot(all(c("TreeName", "PloidyLevel", "GenomeSize", "Guardcelllength",
                "haploidGS", "alt") %in% names(tax)))

# Preserve the clade and excluded trait rows from the original script.
Azorella.merged <- extract.clade(Azorella.merged, node = 26)
Azorella.merged$node.label <- NULL
tax <- tax[-c(2, 15, 19, 20), ]
tax$ploidy_group <- paste0(tax$PloidyLevel, "x")
cols <- c("4x" = "skyblue", "6x" = "seagreen3", "10x" = "yellow3")

plot_correlation <- function(i, j, x_label, y_label, show_legend = FALSE) {
  formula <- reformulate(i, response = j)
  model_columns <- c("TreeName", i, j)
  comp.data <- comparative.data(Azorella.merged, tax[model_columns],
                                names.col = "TreeName", vcv.dim = 3,
                                na.omit = TRUE, warn.dropped = TRUE)
  mod.pgls <- pgls(formula, data = comp.data, lambda = "ML")
  mod.lm <- lm(formula, data = tax)
  pgls_summary <- summary(mod.pgls)
  lm_summary <- summary(mod.lm)

  pgls_r2 <- signif(as.numeric(pgls_summary$adj.r.squared), 3)
  pgls_p <- signif(as.numeric(pgls_summary$coefficients[2, 4]), 2)
  pgls_label <- bquote("PGLS adj." ~ italic(R)^2 == .(pgls_r2) ~ "," ~
                        italic(P) == .(pgls_p))
  lm_label <- bquote("LM adj." ~ italic(R)^2 == .(signif(lm_summary$adj.r.squared, 3)) ~ "," ~
                      italic(P) == .(signif(lm_summary$coefficients[2, 4], 2)))

  label.x <- max(tax[[i]], na.rm = TRUE) - 5
  y_range <- range(tax[[j]], na.rm = TRUE)
  label.y <- y_range[2]
  label.y2 <- label.y - diff(y_range) / 12

  ggplot(tax, aes(x = .data[[i]], y = .data[[j]])) +
    geom_point(aes(colour = ploidy_group), size = 3, show.legend = show_legend) +
    geom_abline(intercept = coef(mod.pgls)[1], slope = coef(mod.pgls)[2],
                linewidth = 1, colour = "red") +
    geom_abline(intercept = coef(mod.lm)[1], slope = coef(mod.lm)[2],
                linewidth = 1, colour = "blue") +
    scale_colour_manual(values = cols, name = "Ploidy levels") +
    annotate("text", x = label.x, y = label.y,
             label = deparse1(pgls_label), parse = TRUE, size = 5, hjust = 0, colour = "red") +
    annotate("text", x = label.x, y = label.y2,
             label = deparse1(lm_label), parse = TRUE, size = 5, hjust = 0, colour = "blue") +
    labs(x = x_label, y = y_label) +
    theme(
      axis.text = element_text(size = 10),
      axis.line = element_line(colour = "grey50"),
      legend.position = c(0.9, 0.7),
      legend.key.size = grid::unit(0.5, "cm"),
      legend.title = element_text(size = 12),
      legend.text = element_text(size = 12),
      legend.key = element_rect(colour = "transparent", fill = "white"),
      legend.background = element_rect(colour = "black"),
      panel.background = element_rect(fill = "transparent")
    )
}

fig4.1 <- plot_correlation("GenomeSize", "Guardcelllength", "2C genome size (pg)",
                           expression("Guard cell length (" * mu * "m)"))
fig4.2 <- plot_correlation("PloidyLevel", "GenomeSize", "Ploidy level (x)", "2C genome size (pg)")
fig4.3 <- plot_correlation("PloidyLevel", "haploidGS", "Ploidy level (x)", "1Cx genome size (pg)")
fig4.4 <- plot_correlation("PloidyLevel", "alt", "Ploidy level (x)", "Elevation (m)", show_legend = TRUE)

fig5 <- plot_grid(fig4.1, fig4.2, fig4.3, fig4.4, ncol = 2,
                  labels = c("a)", "b)", "c)", "d)"), label_size = 12)
print(fig5)
ggsave(file.path(output_dir, "Fig5_Azorella_correlation_revised.pdf"),
       plot = fig5, width = 15, height = 10, bg = "white")
