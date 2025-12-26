############################################################
## Script 02: Principal Component Analysis
############################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(FactoMineR)
  library(factoextra)
  library(ggplot2)
})

load("QC_normalized_expression.RData")

group <- factor(
  c(rep("Chow", 8), rep("MCD_12wk", 8)),
  levels = c("Chow", "MCD_12wk")
)

dat <- t(expr)
pca_res <- PCA(dat, graph = FALSE)

p <- fviz_pca_ind(
  pca_res,
  col.ind = group,
  addEllipses = TRUE,
  legend.title = "Group"
) +
  theme_bw()

ggsave("PCA_GSE154892.png", p, width = 6, height = 4)
sessionInfo()
