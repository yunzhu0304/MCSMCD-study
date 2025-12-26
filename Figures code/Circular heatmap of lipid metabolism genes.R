rm(list = ls())

## =========================================================
## 1. Load required packages
## =========================================================
suppressPackageStartupMessages({
  library(circlize)
  library(ComplexHeatmap)
  library(svglite)
})

## =========================================================
## 2. Input data (pre-computed)
## =========================================================
## Required objects:
##
## 1) heatmap_mat : numeric matrix
##    - rows: genes
##    - columns: conditions (e.g. MCD vs Chow, MCS vs Chow)
##    - values: log2 fold change
##
## 2) gene_split : factor or character vector
##    - length equals nrow(heatmap_mat)
##    - functional categories for splitting sectors
##
## Example:
## load("heatmap_input.RData")
## objects: heatmap_mat, gene_split

load("heatmap_input.RData")   ## <-- plotting input only

heatmap_mat[is.na(heatmap_mat)] <- 0
gene_split <- factor(
  gene_split,
  levels = c("DNL", "FAO", "Chol", "LD")
)

## =========================================================
## 3. Color mapping
## =========================================================
col_fun <- colorRamp2(
  breaks = c(-6, 0, 5),
  colors = c("#009977", "white", "#c82423")
)

## =========================================================
## 4. Open SVG device
## =========================================================
svglite(
  filename = "Lipid_Circos_Heatmap.svg",
  width = 6,
  height = 6,
  fix_text_size = FALSE
)

## =========================================================
## 5. Circos parameters
## =========================================================
circos.clear()
circos.par(
  start.degree = 0,
  gap.after = c(rep(1, length(levels(gene_split)) - 1), 15),
  cell.padding = c(0, 0, 0, 0),
  canvas.xlim = c(-1.2, 1.2),
  canvas.ylim = c(-1.2, 1.2)
)

par(family = "Arial")

## =========================================================
## 6. Draw circular heatmap
## =========================================================
circos.heatmap(
  heatmap_mat,
  col = col_fun,
  split = gene_split,
  cluster = TRUE,
  dend.side = NULL,
  rownames.side = "outside",
  rownames.cex = 0.5,
  rownames.font = 1,
  rownames.col = "black",
  track.height = 0.4,
  cell.border = "grey",
  cell.lwd = 0.8,
  bg.border = "black"
)

## =========================================================
## 7. Legend
## =========================================================
lgd <- Legend(
  at = c(-6, 0, 5),
  col_fun = col_fun,
  title = "Log2 fold change",
  title_position = "topleft"
)

draw(
  lgd,
  x = unit(1, "npc") - unit(2, "mm"),
  y = unit(4, "mm"),
  just = c("right", "bottom")
)

dev.off()
