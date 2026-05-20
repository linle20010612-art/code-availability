# ==============================================================================
# Script: FC_Connectivity_Stats_and_Visualization.R
# Purpose: 
#   1. Process Functional Connectivity (FC) matrices using a high-performance GLM engine.
#   2. Compute group-level statistics: ADHD-Total vs HC, ADHD-I vs HC, 
#      ADHD-C vs HC, and ADHD-C vs ADHD-I.
#   3. FDR correction for multiple comparisons and statistical output (Beta, T, P_FDR).
#   4. Generate publication-ready, title-free heatmap panels for manuscript figures.
# ==============================================================================

rm(list = ls())
suppressPackageStartupMessages({
  library(dplyr); library(data.table); library(stringr); library(tidyr)
  library(ggplot2); library(broom); library(cowplot)
})

# ------------------------------------------------------------------------------
# Module A: Path Configuration
# ------------------------------------------------------------------------------
dirs <- list(
  subj_data = "./data/participants_list.csv",
  fc_matrix = "./data/fc_matrices/",
  stats_out = "./results/stats/",
  plots_out = "./results/figures/"
)
dir.create(dirs$stats_out, recursive = TRUE, showWarnings = FALSE)
dir.create(dirs$plots_out, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Module B: GLM Statistics Engine
# ------------------------------------------------------------------------------
run_group_glm <- function(df, columns, contrast_type) {
  # contrast_type: "Total" (Total vs HC), "Subtype" (I vs HC, C vs HC), "I_vs_C" (I vs C)
  results <- lapply(columns, function(col) {
    formula <- as.formula(paste0("`", col, "` ~ G + Age + Sex + IQ + Mean_FD"))
    fit <- tryCatch(lm(formula, data = df), error = function(e) NULL)
    if(is.null(fit)) return(NULL)
    
    tidy_fit <- tidy(fit)
    
    format_output <- function(r_df, c_label) {
      r_df %>% mutate(Target = col, Contrast = c_label, Statistic_Type = "t-value") %>% 
        dplyr::select(Target, Contrast, Beta = estimate, Statistic_Type, Statistic_Value = statistic, P_Uncorr = p.value)
    }
    
    res_list <- list()
    if(contrast_type == "Total") {
      r <- tidy_fit %>% filter(term == "GADHD-Total")
      if(nrow(r)>0) res_list[[1]] <- format_output(r, "ADHD-Total_vs_HC")
    } else if (contrast_type == "Subtype") {
      r1 <- tidy_fit %>% filter(term == "GADHD-I"); if(nrow(r1)>0) res_list[[1]] <- format_output(r1, "ADHD-I_vs_HC")
      r2 <- tidy_fit %>% filter(term == "GADHD-C"); if(nrow(r2)>0) res_list[[2]] <- format_output(r2, "ADHD-C_vs_HC")
    } else {
      r <- tidy_fit %>% filter(term == "GADHD-C")
      if(nrow(r)>0) res_list[[1]] <- format_output(r, "ADHD-C_vs_ADHD-I")
    }
    bind_rows(res_list)
  })
  bind_rows(results)
}

# ------------------------------------------------------------------------------
# Module C: Execution Pipeline
# ------------------------------------------------------------------------------
cat("🚀 Initializing FC Analysis Pipeline...\n")
df_cov <- fread(dirs$subj_data) %>% mutate(Final_ID = as.character(Final_ID))

# Load all FC CSVs using data.table for speed
f_list <- list.files(dirs$fc_matrix, pattern = "*.csv", full.names = TRUE)

stats_all <- lapply(f_list, function(f) {
  df_raw <- fread(f) 
  df_merged <- inner_join(df_raw, df_cov, by = "Final_ID")
  
  nodes <- setdiff(names(df_raw), "Final_ID")
  
  # Run models
  stats <- bind_rows(
    run_group_glm(df_merged, nodes, "Total"),
    run_group_glm(df_merged, nodes, "Subtype"),
    run_group_glm(df_merged, nodes, "I_vs_C")
  )
  return(stats)
}) %>% bind_rows()

# FDR Correction
stats_all <- stats_all %>% 
  group_by(Contrast) %>% 
  mutate(P_FDR = p.adjust(P_Uncorr, method = "fdr"),
         Sig = case_when(P_FDR < 0.05 ~ "**", P_Uncorr < 0.05 ~ "*", TRUE ~ "")) %>% 
  ungroup()

fwrite(stats_all, file.path(dirs$stats_out, "FC_Master_Statistics.csv"))

# ------------------------------------------------------------------------------
# Module D: Heatmap Visualization
# ------------------------------------------------------------------------------
pub_theme <- theme_classic() + theme(
  axis.text.x = element_text(angle=45, hjust=1), legend.position = "none"
)

# Standardized order definition (Ensure these match your atlas/node index)
seed_order <- c("L_Anterior", "L_Inferior", "L_Lateral", "L_Medial", "L_Superior", 
                "R_Anterior", "R_Inferior", "R_Lateral", "R_Medial", "R_Superior")
net_order  <- c("VIS", "SMN", "DAN", "VAN", "LIM", "FPN", "DMN")

for(con in unique(stats_all$Contrast)) {
  df_plot <- stats_all %>% 
    filter(Contrast == con) %>%
    mutate(Seed = factor(Target, levels = seed_order), 
           Target_Net = factor(Target, levels = rev(net_order))) # Placeholder for network logic
  
  p <- ggplot(df_plot, aes(x = Seed, y = Target_Net)) + 
    geom_tile(aes(fill = Statistic_Value), color = "white") + 
    geom_text(aes(label = Sig), color = "white") +
    scale_fill_gradientn(colors = c("#000080", "#FFFFFF", "#8B0000"), limits = c(-5, 5)) +
    coord_fixed(ratio = 1) + pub_theme
  
  ggsave(file.path(dirs$plots_out, paste0("Heatmap_", con, ".pdf")), p, width=6.5, height=4)
}

cat("✅ Pipeline Completed Successfully.\n")