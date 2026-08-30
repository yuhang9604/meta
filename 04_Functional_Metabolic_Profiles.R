# ==============================================================================
# Script Name: 04_Functional_Metabolic_Profiles.R
# Description: Integrated pipeline for functional prediction (FAPROTAX/PICRUSt2)
#              and visualization of metabolic pathway shifts via paired forest plots.
# ==============================================================================

library(tidyverse)
library(ggplot2)
library(cowplot)

# ------------------------------------------------------------------------------
# Part 1: Data Initialization
# ------------------------------------------------------------------------------
cat("Step 1: Loading functional pathways and metadata...\n")
pathway_df <- read.csv("Meta_11Primers_Total_Pathways_Final.csv", check.names = FALSE, stringsAsFactors = FALSE)
metadata <- read.delim("metadata_perfect_match.txt", sep="\t", check.names = FALSE, stringsAsFactors = FALSE)

colnames(pathway_df)[1] <- "Pathway_ID"
colnames(metadata)[1] <- "SampleID"

# Clean IDs and metadata
pathway_df$Pathway_ID <- toupper(trimws(pathway_df$Pathway_ID))
metadata$SampleID <- trimws(as.character(metadata$SampleID))

# Harmonize column names
clean_cols <- colnames(pathway_df)
clean_cols[2:length(clean_cols)] <- gsub("_.*|\\..*", "", clean_cols[2:length(clean_cols)])
colnames(pathway_df) <- trimws(clean_cols)

# Filter for rhizosphere (R) samples
pathway_long <- pathway_df %>%
  pivot_longer(cols = -Pathway_ID, names_to = "SampleID", values_to = "Abundance") %>%
  inner_join(metadata, by = "SampleID") %>%
  filter(toupper(trimws(SampleType)) == "R")

# ------------------------------------------------------------------------------
# Part 2: Pathway Analysis Engine
# ------------------------------------------------------------------------------
# Define the 6 core metabolic pathways identified in your study
pathway_dict <- c(
  "HCAMHPDEG-PWY" = "4-Hydroxycinnamate Degradation",
  "PWY-6690"      = "Ferulate Degradation to Vanillin",
  "PWY-1422"      = "Acidophiline Biosynthesis",
  "PWY0-1338"     = "Polymyxin Resistance Pathway",
  "PWY-1541"      = "Sucrose Degradation IV",
  "CRNFORCAT-PWY" = "Creatinine Degradation I"
)

sub_levels <- c("Exogenous\nsubstance", "Planting\nmethods", "Stress\nState")
plot_list <- list()

cat("Step 2: Executing comparative metabolic engines...\n")

for (pwy_keyword in names(pathway_dict)) {
  sub_data <- pathway_long %>% filter(grepl(pwy_keyword, Pathway_ID, fixed = TRUE))
  if (nrow(sub_data) == 0) next
  
  # Structuring data for visualization
  v_planting <- sub_data %>% filter(!is.na(`Planting methods`) & trimws(`Planting methods`) != "") %>%
    select(SampleID, Abundance, Class = `Planting methods`) %>% mutate(Subgroup = "Planting methods")
  
  v_stress <- sub_data %>% filter(!is.na(Stress) & trimws(Stress) != "") %>%
    select(SampleID, Abundance, Class = Stress) %>% mutate(Subgroup = "Stress State")
  
  v_sub_base <- sub_data %>% filter(!is.na(`Exogenous substance`) & trimws(`Exogenous substance`) != "")
  v_sub <- bind_rows(
    v_sub_base %>% filter(!trimws(`Exogenous substance`) %in% c("Compound PGPR", "Compound_PGPR")) %>% select(SampleID, Abundance, Class = `Exogenous substance`),
    v_sub_base %>% filter(trimws(`Exogenous substance`) %in% c("Compound PGPR", "Compound_PGPR")) %>% select(SampleID, Abundance) %>% mutate(Class = "PGPR"),
    v_sub_base %>% filter(trimws(`Exogenous substance`) %in% c("Compound PGPR", "Compound_PGPR")) %>% select(SampleID, Abundance) %>% mutate(Class = "Compound")
  ) %>% mutate(Subgroup = "Exogenous substance")
  
  all_views <- bind_rows(v_planting, v_sub, v_stress) %>%
    mutate(Subgroup = factor(gsub(" ", "\n", Subgroup), levels = sub_levels))
  
  # A. Bar Chart Data
  stat_bar <- all_views %>% group_by(Subgroup, Class) %>%
    summarise(Mean = mean(Abundance, na.rm = TRUE), SE = sd(Abundance, na.rm = TRUE)/sqrt(n()), .groups = 'drop') %>%
    filter(!is.na(Class))
  
  # B. Forest Plot (Difference) Engine
  stat_for_diff <- all_views %>% group_by(Subgroup, Class) %>%
    summarise(N = n(), Mean = mean(Abundance, na.rm = TRUE), Var = var(Abundance, na.rm = TRUE), .groups = 'drop') %>%
    mutate(Var = if_else(is.na(Var) | Var == 0, 0.01, Var))
  
  forest_raw <- NULL
  for (subg in unique(stat_for_diff$Subgroup)) {
    df_subg <- stat_for_diff %>% filter(Subgroup == subg)
    classes <- unique(df_subg$Class)
    ctrl_idx <- which(toupper(classes) %in% c("CK", "NONE", "MONOCROP", "CONTROL", "MONO_CROP", "NONE_SUBSTANCE"))
    if (length(classes) >= 2) {
      ctrl <- classes[ifelse(length(ctrl_idx) > 0, ctrl_idx[1], length(classes))]
      st_c <- df_subg %>% filter(Class == ctrl)
      for (trt in classes[classes != ctrl]) {
        st_t <- df_subg %>% filter(Class == trt)
        diff <- st_t$Mean - st_c$Mean
        se <- sqrt((st_t$Var / st_t$N) + (st_c$Var / st_c$N))
        forest_raw <- bind_rows(forest_raw, tibble(Subgroup = subg, Class = trt, Diff = diff, CI_low = diff - 1.96 * se, CI_high = diff + 1.96 * se))
      }
    }
  }
  
  forest_df <- stat_bar %>% select(Subgroup, Class) %>%
    left_join(forest_raw, by = c("Subgroup", "Class")) %>%
    mutate(Significant = ifelse(is.na(Diff), "Baseline", ifelse(CI_low > 0 | CI_high < 0, "Significant", "Non-significant")))
  
  # Plotting Panels
  p_left <- ggplot(stat_bar, aes(x = Class, y = Mean, fill = Subgroup)) +
    geom_bar(stat="identity", color="black", width=0.6, linewidth=0.4) + 
    geom_errorbar(aes(ymin = Mean, ymax = Mean + SE), width = 0.2, linewidth=0.4) +
    coord_flip() + facet_grid(Subgroup ~ ., scales = "free_y", space = "free_y") +
    scale_fill_manual(values = c("Planting\nmethods" = "#409EFF", "Exogenous\nsubstance" = "#67C23A", "Stress\nState" = "#F56C6C")) +
    theme_bw() + theme(panel.grid.major.y = element_blank(), strip.background = element_blank(), strip.text = element_blank(), 
                       axis.text.y = element_text(size = 9, face = "bold"), axis.title.y = element_blank(), legend.position = "none",
                       plot.margin = margin(5,2,5,5), plot.title = element_text(size = 11, face = "bold", hjust = 0.5)) + 
    labs(y = "Relative abundance", title = pathway_dict[[pwy_keyword]])
  
  p_right <- ggplot(forest_df, aes(x = Class, y = Diff, ymin = CI_low, ymax = CI_high)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_pointrange(aes(fill = Significant), shape = 21, size = 0.6, color = "black", linewidth=0.5) +
    scale_fill_manual(values = c("Significant" = "#E6A23C", "Non-significant" = "white", "Baseline" = "transparent")) +
    coord_flip() + facet_grid(Subgroup ~ ., scales = "free_y", space = "free_y") +
    theme_bw() + theme(panel.grid.major.y = element_blank(), strip.background = element_rect(fill = "gray90"), 
                       strip.text.y = element_text(angle = -90, size = 9, face = "bold"), axis.text.y = element_blank(), 
                       axis.ticks.y = element_blank(), axis.title.y = element_blank(), legend.position = "none",
                       plot.margin = margin(5,8,5,2), plot.title = element_text(size = 11, face = "bold")) + 
    labs(y = "Mean difference (Treatment - Control)", title = " ")
  
  plot_list[[pwy_keyword]] <- cowplot::plot_grid(p_left, p_right, align = 'h', axis = 'tb', rel_widths = c(1, 1.25))
}

cat("Step 3: Exporting combined multi-panel figure...\n")
final_plot <- cowplot::plot_grid(plotlist = plot_list, ncol = 2)
ggsave("Figure3a_Metabolic_Pathways.pdf", final_plot, width = 15.5, height = 11.5)
cat("🏁 All functional profile analyses and visualizations are complete.\n")
