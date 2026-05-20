# ==============================================================================
# Script: Structural_Connectivity_Robustness_and_Statistics_Pipeline.R
# Purpose: 
#   1. Methodological Transparency: Includes calculation of Network Communicability.
#   2. Robustness Framework: Evaluates GLM statistics across four structural 
#      connectivity definitions (Unthresholded, 50% Density, 75% Consistency, Communicability).
#   3. Statistical Inference: Node-level and Network-level comparisons adjusting 
#      for age, sex, IQ, and head motion, with FDR correction.
#   4. Visualization: Generates aligned, standardized heatmaps based on an 
#      absolute zero-connectivity mask derived from the primary 50% threshold.
# ==============================================================================

rm(list = ls())
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(stringr); library(tidyr)
  library(ggplot2); library(svglite); library(ggpubr); library(cowplot)
  library(broom); library(expm)
})

# ------------------------------------------------------------------------------
# Module 0: Network Communicability Calculation
# ------------------------------------------------------------------------------
calculate_communicability <- function(adj_matrix) {
  W <- as.matrix(adj_matrix)
  diag(W) <- 0 
  deg <- rowSums(W)
  deg_inv_sqrt <- ifelse(deg > 0, 1 / sqrt(deg), 0)
  D_inv_sqrt <- diag(deg_inv_sqrt)
  W_norm <- D_inv_sqrt %*% W %*% D_inv_sqrt
  return(as.matrix(expm::expm(W_norm)))
}

# ------------------------------------------------------------------------------
# Module A: Path Configuration (Relative for Open Distribution)
# ------------------------------------------------------------------------------
dir_input     <- "./data/derivatives"
file_cov      <- "./data/clinical/participants.csv"
file_atlas    <- "./data/atlases/Schaefer400_7Networks_Labels.txt"

dir_stats     <- "./results/1_Statistical_Tables"
dir_plots     <- "./results/2_Publication_Panels"
for(s in c(dir_stats, dir_plots)) dir.create(s, recursive = TRUE, showWarnings = FALSE)

data_strategies <- c(
  "1_Unthresholded"    = "1_SC_Unthresholded",
  "2_Thresholded_50"   = "2_SC_Thresholded_50",
  "3_Thresholded_CV75" = "3_SC_Thresholded_CV75_ROIwise",
  "4_Communicability"  = "4_Communicability"
)

rois_all <- c("Bilateral_Whole", "L_Anterior", "L_Inferior", "L_Lateral", "L_Medial", "L_Superior",
              "R_Anterior", "R_Inferior", "R_Lateral", "R_Medial", "R_Superior")
rois_heatmap <- rois_all[rois_all != "Bilateral_Whole"]

# ------------------------------------------------------------------------------
# Module B: Data Preparation & GLM Engine
# ------------------------------------------------------------------------------
df_cov <- read_csv(file_cov, show_col_types = FALSE) %>%
  mutate(Final_ID = as.character(trimws(Final_ID))) %>% filter(!is.na(Age))

labels <- readLines(file_atlas)
net_map <- c("Vis"="VIS", "SomMot"="SMN", "DorsAttn"="DAN", "SalVentAttn"="VAN", "Limbic"="LIM", "Cont"="FPN", "Default"="DMN")
node_net_abbr <- unname(net_map[sapply(labels, function(x) str_split(x, "_")[[1]][3])])
net_order <- c("VIS", "SMN", "DAN", "VAN", "LIM", "FPN", "DMN")

run_glm_contrasts <- function(df, columns, type) {
  if(nrow(df) < 10) return(data.frame())
  res <- list()
  
  if(type == "Total") {
    df_run <- df %>% filter(Group %in% c("HC", "ADHD-Total", "ADHD-I", "ADHD-C")) %>% mutate(G = factor(ifelse(Group=="HC", "HC", "ADHD-Total"), levels=c("HC","ADHD-Total")))
    t_term <- "GADHD-Total"; c_name <- "ADHD-Total_vs_HC"
  } else if (type == "Subtype") {
    df_run <- df %>% filter(Group %in% c("HC", "ADHD-I", "ADHD-C")) %>% mutate(G = factor(Group, levels=c("HC","ADHD-I","ADHD-C")))
    t_terms <- c("GADHD-I", "GADHD-C"); c_names <- c("ADHD-I_vs_HC", "ADHD-C_vs_HC")
  } else if (type == "I_vs_C") {
    df_run <- df %>% filter(Group %in% c("ADHD-I", "ADHD-C")) %>% mutate(G = factor(Group, levels=c("ADHD-I","ADHD-C")))
    t_term <- "GADHD-C"; c_name <- "ADHD-C_vs_ADHD-I"
  }
  
  for(col in columns) {
    if(is.na(var(df_run[[col]], na.rm=T)) || var(df_run[[col]], na.rm=T) == 0) next
    m <- tryCatch(lm(as.formula(paste0("`", col, "` ~ G + Age + Sex + IQ + Mean_FD")), data=df_run), error=function(e) NULL)
    
    if(!is.null(m)) {
      t_vals <- tidy(m)
      format_out <- function(r_df, c_label) r_df %>% mutate(Target=col, Contrast=c_label, Statistic_Type="t-value") %>% dplyr::select(Target, Contrast, Beta=estimate, Statistic_Type, Statistic_Value=statistic, P_Uncorr=p.value)
      
      if(type == "Subtype") {
        r1 <- t_vals %>% filter(term == t_terms[1]); if(nrow(r1)>0) res[[length(res)+1]] <- format_out(r1, c_names[1])
        r2 <- t_vals %>% filter(term == t_terms[2]); if(nrow(r2)>0) res[[length(res)+1]] <- format_out(r2, c_names[2])
      } else {
        r <- t_vals %>% filter(term == t_term); if(nrow(r)>0) res[[length(res)+1]] <- format_out(r, c_name)
      }
    }
  }
  return(bind_rows(res))
}

# ------------------------------------------------------------------------------
# Module C: Statistical Execution across Connectivity Definitions
# ------------------------------------------------------------------------------
for(d_mod in names(data_strategies)) {
  mod_stat_dir <- file.path(dir_stats, d_mod)
  dir.create(mod_stat_dir, recursive = TRUE, showWarnings = FALSE)
  
  f_list <- list.files(file.path(dir_input, data_strategies[d_mod]), pattern="\\.csv$", full.names=TRUE)
  if(length(f_list) == 0) next
  
  for(f in f_list) {
    roi <- str_extract(basename(f), "(?<=PUL_).*?(?=_to_464|_Communicability|_ACT)")
    if(is.na(roi) || !(roi %in% rois_all)) next
    
    df_raw <- read_csv(f, show_col_types=F) %>% rename(Final_ID=1) %>% mutate(Final_ID=as.character(trimws(Final_ID)))
    df_merged <- inner_join(df_raw, df_cov, by="Final_ID")
    if(nrow(df_merged) == 0) next
    
    valid_nodes <- intersect(paste0("Node_", 1:400), names(df_raw))
    
    # Node-level Inference
    res_node <- bind_rows(run_glm_contrasts(df_merged, valid_nodes, "Total"), run_glm_contrasts(df_merged, valid_nodes, "Subtype"), run_glm_contrasts(df_merged, valid_nodes, "I_vs_C")) %>%
      group_by(Contrast) %>% mutate(P_FDR = p.adjust(P_Uncorr, "fdr")) %>% ungroup() %>% mutate(Sig = case_when(P_FDR<0.05 ~ "**", P_Uncorr<0.05 ~ "*", TRUE ~ ""))
    if(nrow(res_node) > 0) write_csv(res_node, file.path(mod_stat_dir, paste0("Stats_Node_", roi, ".csv")))
    
    # Network-level Aggregation & Inference
    df_net <- df_merged %>% dplyr::select(Final_ID, Group, Age, Sex, IQ, Mean_FD)
    for(net in unique(node_net_abbr)) df_net[[net]] <- rowMeans(df_merged[, intersect(paste0("Node_", which(node_net_abbr == net)), valid_nodes), drop=F], na.rm=T)
    res_net <- bind_rows(run_glm_contrasts(df_net, unique(node_net_abbr), "Total"), run_glm_contrasts(df_net, unique(node_net_abbr), "Subtype"), run_glm_contrasts(df_net, unique(node_net_abbr), "I_vs_C")) %>%
      group_by(Contrast) %>% mutate(P_FDR = p.adjust(P_Uncorr, "fdr")) %>% ungroup() %>% mutate(Sig = case_when(P_FDR<0.05 ~ "**", P_Uncorr<0.05 ~ "*", TRUE ~ ""))
    if(nrow(res_net) > 0) write_csv(res_net, file.path(mod_stat_dir, paste0("Stats_Network_", roi, ".csv")))
  }
}

# ------------------------------------------------------------------------------
# Module D: Zero-Connectivity Mask Derivation (Baseline Alignment)
# ------------------------------------------------------------------------------
node_net_map <- unname(c("Vis"="VIS", "SomMot"="SMN", "DorsAttn"="DAN", "SalVentAttn"="VAN", "Limbic"="LIM", "Cont"="FPN", "Default"="DMN")[sapply(readLines(file_atlas), function(x) str_split(x, "_")[[1]][3])])
zero_list <- list()

for(roi in rois_heatmap) {
  f <- list.files(file.path(dir_input, data_strategies["2_Thresholded_50"]), pattern=paste0("PUL_", roi, ".*\\.csv$"), full.names=T)
  if(length(f)==0) next
  d_raw <- read_csv(f[1], show_col_types=F) %>% rename(Final_ID=1) %>% mutate(Final_ID=as.character(Final_ID))
  d_merged <- inner_join(d_raw, df_cov %>% dplyr::select(Final_ID, Group), by="Final_ID")
  
  for(net in net_order) {
    cols <- intersect(paste0("Node_", which(node_net_map == net)), names(d_raw))
    if(length(cols)==0) { zero_list[[length(zero_list)+1]] <- data.frame(ROI=roi, Target=net, Is_Zero=TRUE); next }
    if(any((d_merged %>% mutate(V = rowMeans(d_merged[,cols,drop=F], na.rm=T)) %>% group_by(Group) %>% summarise(Sum=sum(V, na.rm=T)))$Sum == 0)) {
      zero_list[[length(zero_list)+1]] <- data.frame(ROI=roi, Target=net, Is_Zero=TRUE)
    }
  }
}
df_zeros <- if(length(zero_list) > 0) bind_rows(zero_list) else data.frame(ROI=character(), Target=character(), Is_Zero=logical())

# ------------------------------------------------------------------------------
# Module E: Visualization Generation
# ------------------------------------------------------------------------------
pub_theme <- theme_classic() + theme(text=element_text(color="black", size=12, face="plain"), axis.text.x=element_text(angle=45, hjust=1, color="black", face="plain"), axis.text.y=element_text(color="black", face="plain"), plot.margin=margin(t=2, r=5, b=5, l=5, unit="pt"), panel.background=element_rect(fill="transparent", color=NA), plot.background=element_rect(fill="transparent", color=NA), legend.position="none")

contrasts <- c("ADHD-Total_vs_HC", "ADHD-I_vs_HC", "ADHD-C_vs_HC", "ADHD-C_vs_ADHD-I")

for(d_mod in names(data_strategies)) {
  mod_stat_dir <- file.path(dir_stats, d_mod); mod_plot_dir <- file.path(dir_plots, d_mod)
  dir.create(mod_plot_dir, recursive = TRUE, showWarnings = FALSE)
  
  stats_files <- list.files(mod_stat_dir, pattern="^Stats_Network_.*\\.csv$", full.names=T)
  df_all <- bind_rows(lapply(stats_files, function(f) read_csv(f, show_col_types=F) %>% mutate(ROI = str_replace(basename(f), "Stats_Network_", "") %>% str_replace("\\.csv", "")))) %>% filter(ROI %in% rois_heatmap)
  if(nrow(df_all) == 0) next
  
  for(con in contrasts) {
    df_con <- df_all %>% filter(Contrast == con); if(nrow(df_con)==0) next
    df_plot <- expand.grid(ROI=rois_heatmap, Target=net_order) %>% left_join(df_con, by=c("ROI","Target")) %>% left_join(df_zeros, by=c("ROI","Target")) %>% replace_na(list(Is_Zero = FALSE))
    
    p <- ggplot(df_plot %>% mutate(ROI=factor(ROI, levels=rois_heatmap), Target=factor(Target, levels=rev(net_order))), aes(x=ROI, y=Target)) + geom_tile(aes(fill=Statistic_Value), color="white", linewidth=0.5)
    if(nrow(df_plot %>% filter(Is_Zero)) > 0) p <- p + geom_segment(data=df_plot %>% filter(Is_Zero), aes(x=as.numeric(ROI)-0.5, xend=as.numeric(ROI)+0.5, y=as.numeric(Target)-0.5, yend=as.numeric(Target)+0.5), color="gray70", linewidth=0.5)
    p <- p + geom_text(aes(label=Sig), color="white", size=8, vjust=0.75, fontface="plain") + scale_fill_gradientn(colors=c("#5E3C99", "#FFFFFF", "#B2182B"), limits=c(-5, 5), oob=scales::squish, na.value="gray95") + coord_fixed(ratio=1) + labs(x=NULL, y=NULL) + pub_theme
    
    filename <- paste0("Heatmap_", d_mod, "_", con)
    ggsave(file.path(mod_plot_dir, paste0(filename, ".png")), p, width=6.5, height=4, dpi=300, bg="transparent")
    ggsave(file.path(mod_plot_dir, paste0(filename, ".pdf")), p, width=6.5, height=4, device=cairo_pdf, bg="transparent")
  }
}