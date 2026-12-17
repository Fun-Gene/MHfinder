library(optparse)
library(adegenet)
library(ggplot2)
library(plot3D)
library(tidyr)
library(dplyr)
library(patchwork)

parser <- OptionParser(description = "PCA using adegenet")
parser <- add_option(parser, c("-i", "--input"), type = "character",
                     help = "Input file path")
parser <- add_option(parser, c("-o", "--output_prefix"), type = "character",
                     help = "Output file prefix")
args <- parse_args(parser)

#args <- parse_args(parser, args = c("-i", "try_MHs_SNPs_genotypes_for_adegenet_PCA.txt", "-o", "test_pca_out"))

input_file <- args$input
output_prefix <- args$output_prefix

# PCA using adegenet
dataRaw <- read.table(input_file, header = TRUE, sep = " ", check.names = FALSE)
popDf <- dataRaw[, c(1, 2)]
genotypeDf <- dataRaw[, -c(1, 2)]
rownames(genotypeDf) <- dataRaw[, 1]
adeObjectRaw <- new("genind", tab = genotypeDf)
pop(adeObjectRaw) <- popDf$population
pcaResultRaw <- dudi.pca(adeObjectRaw, nf = 3, scannf = FALSE)
PC_contribution <- pcaResultRaw$eig / sum(pcaResultRaw$eig)

# Map colors to populations
palette <- c("#AC291F", "#0B5DA6", "#D8731E", "#1D753D", "#6460A1",
             "#0D9488", "#64748B", "#BE185D", "#0E7490", "#7C3AED")
pop_vec <- pop(adeObjectRaw)
pop_vec <- factor(pop_vec, levels = sort(levels(pop_vec)))
n_levels <- nlevels(pop_vec)
if (n_levels > 10) {
  stop("Too many populations: the palette supports at most 10 populations.")
}
pop_colors <- palette[as.integer(pop_vec)]
color_map <- setNames(palette[seq_len(n_levels)], levels(pop_vec))
pc_label <- sprintf("PC%d (%.2f%%)", seq_len(3), PC_contribution[seq_len(3)] * 100)

pc_df <- as.data.frame(pcaResultRaw$li[, seq_len(3)])
colnames(pc_df) <- c("PC1", "PC2", "PC3")
pc_df$population <- pop_vec

draw_pca_2d <- function(x_col, y_col, x_lab, y_lab) {
  ggplot(pc_df, aes(x = .data[[x_col]], y = .data[[y_col]], color = population)) +
    geom_point(size = 1.5) +
    scale_color_manual(values = color_map) +
    scale_x_continuous(expand = expansion(mult = 0.15)) +
    scale_y_continuous(expand = expansion(mult = 0.15)) +
    labs(x = x_lab, y = y_lab, color = NULL) +
    theme_classic() +
    theme(
      axis.text = element_text(size = 18),
      axis.title = element_text(size = 20),
      legend.text = element_text(size = 16),
      legend.position = "right",
      axis.line = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
      plot.margin = margin(t = 28, r = 24, b = 20, l = 20)
    )
}

plot_3d <- wrap_elements(full = ~ {
  par(mar = c(3.2, 2.4, 2.4, 3.0), oma = c(0, 0, 0, 0), xpd = NA)
  plot3D::scatter3D(
    x = pcaResultRaw$li[, 1],
    y = pcaResultRaw$li[, 2],
    z = pcaResultRaw$li[, 3],
    pch = 21,
    cex = 0.8,
    col = NA,
    bg = pop_colors,
    xlab = pc_label[1],
    ylab = pc_label[2],
    zlab = pc_label[3],
    ticktype = "detailed",
    bty = "b2",
    box = TRUE,
    theta = -40,
    phi = 20,
    d = 10,
    colkey = FALSE,
    cex.lab = 1.3
  )
})
plot_pc12 <- draw_pca_2d("PC1", "PC2", pc_label[1], pc_label[2])
plot_pc13 <- draw_pca_2d("PC1", "PC3", pc_label[1], pc_label[3])
plot_pc23 <- draw_pca_2d("PC2", "PC3", pc_label[2], pc_label[3])

pca_plot_list <- list(plot_3d, plot_pc12, plot_pc13, plot_pc23)
combined_plot <- wrap_plots(pca_plot_list, ncol = 2) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") &
  theme(
    plot.tag = element_text(face = "bold", size = 20),
    plot.tag.position = c(0.05, 1.05)
  )
ggsave(
  paste0(output_prefix, "_PCA_plots.tiff"),
  combined_plot,
  width = 12,
  height = 11,
  dpi = 600
)
