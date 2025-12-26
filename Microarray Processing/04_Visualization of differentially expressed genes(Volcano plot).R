rm(list = ls())

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
})

## -------------------------------
## 1. Load DEG results
## -------------------------------

deg <- read.csv("DEG_results_GSE154892.csv",
                stringsAsFactors = FALSE)

## -------------------------------
## 2. Prepare data for volcano plot
## -------------------------------

# Remove duplicated gene symbols
dat <- deg %>%
  filter(!is.na(Gene.Symbol)) %>%
  distinct(Gene.Symbol, .keep_all = TRUE)

# Thresholds
logFC_t   <- 1
P.Value_t <- 0.05

# Ensure factor order for colors
dat$change <- factor(
  dat$change,
  levels = c("down", "stable", "up")
)

## -------------------------------
## 3. Volcano plot
## -------------------------------

p_volcano <- ggplot(
  dat,
  aes(x = logFC, y = -log10(P.Value))
) +
  geom_point(
    aes(color = change),
    alpha = 0.6,
    size = 3
  ) +
  scale_color_manual(
    values = c("blue", "grey70", "red")
  ) +
  geom_vline(
    xintercept = c(-logFC_t, logFC_t),
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_hline(
    yintercept = -log10(P.Value_t),
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_text_repel(
    data = subset(dat,
                  abs(logFC) > logFC_t &
                    P.Value < P.Value_t),
    aes(label = Gene.Symbol),
    size = 3,
    max.overlaps = 20
  ) +
  labs(
    x = "log2 fold change",
    y = "-log10(P value)",
    title = "Volcano plot of differentially expressed genes"
  ) +
  theme_bw()

p_volcano

## -------------------------------
## 4. Save figure (optional)
## -------------------------------

ggsave(
  filename = "Volcano_DEG_MCD_vs_Chow.pdf",
  plot = p_volcano,
  width = 7,
  height = 6
)

sessionInfo()
