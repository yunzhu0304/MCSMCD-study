############################################################
## Script 03: Differential expression analysis using limma
############################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(limma)
  library(dplyr)
  library(openxlsx)
})

load("QC_normalized_expression.RData")

group <- factor(
  c(rep("Chow", 8), rep("MCD_12wk", 8)),
  levels = c("Chow", "MCD_12wk")
)

design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

fit <- lmFit(expr, design)

contrast.matrix <- makeContrasts(
  MCD_vs_Chow = MCD_12wk - Chow,
  levels = design
)

fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

deg <- topTable(
  fit2,
  coef = "MCD_vs_Chow",
  number = Inf,
  adjust.method = "fdr"
)

deg <- deg %>%
  mutate(
    change = case_when(
      logFC >  1 & adj.P.Val < 0.05 ~ "up",
      logFC < -1 & adj.P.Val < 0.05 ~ "down",
      TRUE ~ "stable"
    )
  )

anno <- read.xlsx("probe_annotation.xlsx")
colnames(anno) <- c("ID", "Gene.Symbol")

deg$ID <- rownames(deg)

deg <- inner_join(deg, anno, by = "ID") %>%
  select(Gene.Symbol, everything())

write.csv(deg, "DEG_results_GSE154892.csv", row.names = FALSE)
sessionInfo()
