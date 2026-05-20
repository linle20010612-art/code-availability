# ==============================================================================
# Script: Gradient_Analysis_Pipeline.R
# Purpose:
#   1. Gradient Statistical Analysis: Regional/Laterality, Hierarchy Ranks, 
#      Middle Zone Dynamics, Topology Metrics, and Raw Gradient comparisons.
#   2. Visualization: Vertical split-violin plots for principal functional gradients.
#   3. Metrics: Computes Beta, T-values, P_Uncorr, and FDR-corrected P-values.
# ==============================================================================

rm(list = ls())
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(broom); library(tidyr); 
  library(stringr); library(writexl); library(ggplot2); library(cowplot)
})

# ------------------------------------------------------------------------------
# Module 1: Path Configuration (Relative Paths)
# ------------------------------------------------------------------------------
dirs <- list(
  demo    = "./data/participants/Final_Included_Subjects_V3.3.csv",
  grad    = "./data/derivatives/Group_Gradient_Summary_Cleaned.csv",
  stats   = "./results/stats/gradient/",
  plots   = "./results/figures/gradient/"
)
dir.create(dirs$stats, recursive = TRUE, showWarnings = FALSE)
dir.create(dirs$plots, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Module 2: Data Alignment & GLM Engine
# ------------------------------------------------------------------------------
df_grad <- read_csv(dirs$grad, show_col_types = FALSE)
df_demo <- read_csv(dirs$demo, show_col_types = FALSE) %>% 
  mutate(Final_ID = as.character(trimws(Final_ID)), Sex = as.factor(Sex))

df_merged <- df_demo %>% 
  inner_join(df_grad, by = "Final_ID") %>%
  mutate(Group = if("Group_Label" %in% names(.)) Group_Label else Group,
         Detailed_Group = case_when(
           Group == "HC" ~ "HC",
           Subtype_Group %in% c("1", "1.0", "ADHD-I") ~ "ADHD-I",
           Subtype_Group %in% c("3", "3.0", "ADHD-C") ~ "ADHD-C",
           TRUE ~ "Other"
         ))

covariates <- "Age + Sex + IQ_Total + Mean_FD"
subregions <- c("Inferior", "Medial", "Anterior", "Superior", "Lateral")
all_rois <- c()
for(side in c("L", "R")) for(roi in subregions) all_rois <- c(all_rois, paste0(side, "_", roi))

# Advanced GLM Engine
run_glm_suite <- function(data, target, tag) {
  res <- list()
  format_glm <- function(t_df, contrast_name) {
    t_df %>% mutate(Metric = tag, Contrast = contrast_name, Statistic_Type = "t-value") %>%
      dplyr::select(Metric, Contrast, Beta = estimate, Statistic_Type, Statistic_Value = statistic, P_Uncorr = p.value)
  }
  
  d_tot <- data %>% filter(Group %in% c("HC", "ADHD")) %>% mutate(Grp_Bin = factor(Group, levels=c("HC","ADHD")))
  m1 <- tryCatch(lm(as.formula(paste(target, "~ Grp_Bin +", covariates)), data=d_tot), error=function(e) NULL)
  if(!is.null(m1)) {
    t1 <- tidy(m1) %>% filter(term=="Grp_BinADHD")
    if(nrow(t1)>0) res[[length(res)+1]] <- format_glm(t1, "ADHD-Total_vs_HC")
  }
  
  d_sub <- data %>% filter(Detailed_Group %in% c("HC", "ADHD-I", "ADHD-C")) %>% mutate(Sub_Factor = factor(Detailed_Group, levels=c("HC", "ADHD-I", "ADHD-C")))
  m2 <- tryCatch(lm(as.formula(paste(target, "~ Sub_Factor +", covariates)), data=d_sub), error=function(e) NULL)
  if(!is.null(m2)) {
    t2 <- tidy(m2)
    ti <- t2 %>% filter(term=="Sub_FactorADHD-I"); if(nrow(ti)>0) res[[length(res)+1]] <- format_glm(ti, "ADHD-I_vs_HC")
    tc <- t2 %>% filter(term=="Sub_FactorADHD-C"); if(nrow(tc)>0) res[[length(res)+1]] <- format_glm(tc, "ADHD-C_vs_HC")
  }
  return(bind_rows(res))
}

apply_fdr <- function(df) {
  df %>% group_by(Contrast) %>% mutate(P_FDR = p.adjust(P_Uncorr, method="fdr")) %>% ungroup() %>%
    mutate(Sig = case_when(P_FDR < 0.05 ~ "**", P_Uncorr < 0.05 ~ "*", TRUE ~ "ns"))
}

# ------------------------------------------------------------------------------
# Module 3: Statistical Computation
# ------------------------------------------------------------------------------
# Regional & Laterality
res_base <- list()
for(grad in c("G1", "G2")) {
  for(roi in subregions) {
    l_col <- paste0("L_", roi, "_", grad); r_col <- paste0("R_", roi, "_", grad); b_col <- paste0("Bi_", roi, "_", grad)
    if(l_col %in% names(df_merged)) {
      df_merged[[b_col]] <- (df_merged[[l_col]] + df_merged[[r_col]]) / 2
      df_merged[[paste0("AI_", roi, "_", grad)]] <- df_merged[[l_col]] - df_merged[[r_col]]
      res_base[[length(res_base)+1]] <- run_glm_suite(df_merged, l_col, l_col); res_base[[length(res_base)+1]] <- run_glm_suite(df_merged, r_col, r_col)
    }
  }
}
write_xlsx(apply_fdr(bind_rows(res_base)), file.path(dirs$stats, "Stats_Regional_Laterality.xlsx"))

# Hierarchy Rank Calculation
g1_all <- paste0(all_rois, "_G1")
df_rank <- df_merged %>% filter(Detailed_Group %in% c("HC", "ADHD-I", "ADHD-C")) %>%
  group_by(Detailed_Group) %>% summarise(across(all_of(g1_all), mean, na.rm=TRUE)) %>%
  pivot_longer(-Detailed_Group, names_to="ROI", values_to="Mean_Val") %>%
  group_by(Detailed_Group) %>% arrange(Detailed_Group, Mean_Val) %>% mutate(Rank = row_number()) %>% ungroup()
write_xlsx(df_rank, file.path(dirs$stats, "Hierarchy_Rank_Comparison.xlsx"))

# Dynamic Middle Zone
middle_rois <- df_rank %>% filter(`Detailed_Group` != "HC") %>% group_by(ROI) %>% filter(any(Rank != Rank[Detailed_Group=="HC"])) %>% pull(ROI) %>% unique()
df_merged$Middle_Span_G1 <- apply(df_merged[, middle_rois], 1, function(x) max(x, na.rm=T) - min(x, na.rm=T))
write_xlsx(apply_fdr(run_glm_suite(df_merged, "Middle_Span_G1", "Middle_Span_G1")), file.path(dirs$stats, "Stats_MiddleZone.xlsx"))

# ------------------------------------------------------------------------------
# Module 4: Visualization (Split Violin)
# ------------------------------------------------------------------------------
# Split Violin Geometry definition
GeomSplitViolin <- ggproto("GeomSplitViolin", GeomViolin, draw_group = function(self, data, ..., draw_quantiles = NULL) {
  data <- transform(data, xminv = x - violinwidth * (x - xmin), xmaxv = x + violinwidth * (xmax - x))
  is_hc <- (data[1, "group"] %% 2 == 1)
  newdata <- plyr::arrange(transform(data, x = if(is_hc) xminv else xmaxv), if(is_hc) y else -y)
  newdata <- rbind(newdata[1, ], newdata, newdata[nrow(newdata), ], newdata[1, ])
  newdata$x <- newdata$x + ifelse(is_hc, -0.05, 0.05)
  GeomPolygon$draw_panel(newdata, ...)
})
geom_split_violin <- function(...) layer(geom=GeomSplitViolin, stat="ydensity", position="identity", ...)

# Plotting
df_long <- df_merged %>% pivot_longer(cols = ends_with("_G1"), names_to = "ROI_Raw", values_to = "G1_Score") %>%
  mutate(ROI_Full = str_replace(ROI_Raw, "_G1$", ""), Group_Bin = factor(ifelse(Group=="HC", "HC", "ADHD"), levels=c("HC", "ADHD")))

p <- ggplot(df_long, aes(x=ROI_Full, y=G1_Score, fill=Group_Bin)) + 
  geom_split_violin(alpha=0.4) + 
  scale_fill_manual(values=c("HC"="#E41A1C", "ADHD"="#377EB8")) +
  theme_classic() + theme(axis.text.x = element_text(angle=45, hjust=1))
ggsave(file.path(dirs$plots, "G1_Split_Violin.pdf"), p, width=4, height=3)

cat("✅ Pipeline Finished. Results saved.\n")