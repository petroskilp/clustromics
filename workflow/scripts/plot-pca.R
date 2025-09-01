log <- file(snakemake@log[[1]], open = "wt")
sink(log)
sink(log, type = "message")

library("DESeq2")
library(ggplot2)
library(ggrepel)

# load deseq2 data
dds <- readRDS(snakemake@input[[1]])

# obtain normalized counts
counts <- rlog(dds, blind=FALSE)

pcaData <- plotPCA(counts, intgroup = snakemake@wildcards[["variable"]], returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))

# PCA without labels
p1 <- ggplot(pcaData, aes(PC1, PC2, color = snakemake@wildcards[["variable"]])) +
  geom_point(size = 3, alpha = 0.8) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA") +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.title = element_blank(),
    legend.position = "right"
  )
ggsave(snakemake@output[[1]], p1, width = 10, height = 6, dpi = 300, units = "in")

# PCA with labels
p2 <- ggplot(pcaData, aes(PC1, PC2, color = snakemake@wildcards[["variable"]], label = name)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_text_repel(size = 3, max.overlaps = 100) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA") +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.title = element_blank(),
    legend.position = "right"
  )
ggsave(snakemake@output[[2]], p2, width = 10, height = 6, dpi = 300, units = "in")

