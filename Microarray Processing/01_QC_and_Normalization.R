############################################################
## Script 01: Quality control and normalization
## Raw data availability: GEO GSE154892
############################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(oligo)
})

## CEL files are deposited in GEO (GSE154892)
## RMA normalization performed according to standard protocol

load("expressionSet_GSE154892.RData")  ## eset

expr <- exprs(eset)

boxplot(expr,
        outline = FALSE,
        las = 2,
        main = "Post-RMA expression distribution")

save(expr, eset, file = "QC_normalized_expression.RData")
sessionInfo()
