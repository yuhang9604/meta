# ==============================================================================
# Script Name: 02_Community_Assembly_and_Biomarkers.R
# Description: Comprehensive pipeline for core microbiome identification, 
#              differential abundance analysis (DESeq2) and 
#              biomarker visualization (heatmaps and UpSet plots).
# Required inputs: feature-table.tsv, taxonomy.tsv, metadata_perfect_match.txt
# ==============================================================================

# ------------------------------------------------------------------------------
# Part 1: Environment Setup & Data Initialization
# ------------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(stringr)
  library(UpSetR)
  library(pheatmap)
  library(DESeq2)
  library(ggplot2)
  library(tidyr)
  library(forcats)
})

cat("Step 1: Loading input datasets and standardizing nomenclature...\n")

# Load datasets
meta <- read.table("metadata_perfect_match.txt", sep="\t", header=TRUE, row.names=1, check.names=FALSE, comment.char="")
asv <- read.table("feature-table.tsv", sep="\t", header=TRUE, row.names=1, check.names=FALSE, comment.char="", skip=1)
tax <- read.table("taxonomy.tsv", sep="\t", header=TRUE, row.names=1, stringsAsFactors=FALSE, quote="", comment.char="")

# Standardize taxonomy nomenclature
colnames(tax)[1] <- "Taxon"
tax_clean <- tax %>%
  rownames_to_column("OTU_ID") %>%
  separate(Taxon, into = c("Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species"), sep = ";\\s*", fill = "right", extra = "drop") %>%
  mutate(across(c(Domain, Phylum, Class, Order, Family, Genus, Species), ~ gsub("^[a-z]__", "", .))) %>%
  mutate(across(everything(), ~ ifelse(is.na(.) | . == "", "Unclassified", .)))

rownames(tax_clean) <- tax_clean$OTU_ID

# Filter for rhizosphere samples only
meta_R <- subset(meta, SampleType == "R")
common_samples <- intersect(rownames(meta_R), colnames(asv))
meta_R <- meta_R[common_samples, ]
asv_counts <- asv[, common_samples]

# Standardize metadata inconsistencies
meta_R$Stress[meta_R$Stress == "ST"] <- "Stress"
meta_R$`Planting methods` <- trimws(meta_R$`Planting methods`)
meta_R$`Exogenous substance` <- trimws(meta_R$`Exogenous substance`)

# Convert to relative abundance
asv_rel <- sweep(asv_counts, 2, colSums(asv_counts), "/")

# ------------------------------------------------------------------------------
# Part 2: Core Microbiome Assembly & Heatmap Visualization
# ------------------------------------------------------------------------------
cat("Step 2: Identifying core microbiome across divergent agricultural practices...\n")

# Aggregate relative abundance to Genus level
asv_tax <- merge(asv_rel, tax_clean["Genus"], by="row.names")
genus_rel <- asv_tax %>%
  group_by(Genus) %>%
  summarise(across(all_of(common_samples), sum), .groups = 'drop') %>%
  filter(Genus != "Unclassified" & !grepl("uncultured", Genus, ignore.case=TRUE)) %>%
  as.data.frame()

rownames(genus_rel) <- genus_rel$Genus
genus_rel$Genus <- NULL

# Define core taxa extraction function (Abundance > 0.01%, Prevalence > 75%)
get_core_taxa <- function(sample_list, table_rel, abund_thresh=0.0001, prev_thresh=0.75) {
  sub_table <- table_rel[, sample_list, drop=FALSE]
  if(ncol(sub_table) == 0) return(character(0))
  prevalence <- rowSums(sub_table > abund_thresh) / ncol(sub_table)
  names(prevalence[prevalence >= prev_thresh])
}

# Group samples
samples_monocrop <- rownames(subset(meta_R, `Planting methods` == "Monocrop"))
samples_continuous <- rownames(subset(meta_R, `Planting methods` == "Continuous cropping"))
samples_ck <- rownames(subset(meta_R, Stress == "CK"))
samples_stress <- rownames(subset(meta_R, Stress == "Stress"))
samples_exo_none <- rownames(subset(meta_R, `Exogenous substance` == "None"))
samples_fertilizer <- rownames(subset(meta_R, `Exogenous substance` == "Fertilizer"))
samples_pgpr <- rownames(subset(meta_R, grepl("PGPR", `Exogenous substance`)))
samples_compound <- rownames(subset(meta_R, grepl("Compound", `Exogenous substance`)))

core_list_genus <- list(
  "PM_Monocrop" = get_core_taxa(samples_monocrop, genus_rel),
  "PM_Continuous" = get_core_taxa(samples_continuous, genus_rel),
  "Stress_CK" = get_core_taxa(samples_ck, genus_rel),
  "Stress_Stress" = get_core_taxa(samples_stress, genus_rel),
  "Exo_None" = get_core_taxa(samples_exo_none, genus_rel),
  "Exo_PGPR" = get_core_taxa(samples_pgpr, genus_rel),
  "Exo_Compound" = get_core_taxa(samples_compound, genus_rel),
  "Exo_Fertilizer" = get_core_taxa(samples_fertilizer, genus_rel)
)

# Export Absolute Core Genera
absolute_core_genera <- Reduce(intersect, core_list_genus)
write.table(absolute_core_genera, "Absolute_Core_Genera.txt", sep="\t", row.names=FALSE, col.names="Core_Genus", quote=FALSE)

# Plot Core Microbiome UpSet
pdf("Fig_Core_Genera_UpSet.pdf", width = 10, height = 6)
upset(fromList(core_list_genus), nsets = 8, nintersects = 30, order.by = "freq", 
      main.bar.color = "#FFC125", matrix.color = "#2b2b2b", point.size = 3, line.size = 1,
      mainbar.y.label = "Number of Core Genera in Intersection", sets.x.label = "Total Core Genera per Group")
dev.off()

# Heatmap Visualization for Absolute Core Genera
core_abund <- genus_rel[absolute_core_genera, ]
rownames(core_abund) <- gsub("Allorhizobium-Neorhizobium-Pararhizobium-Rhizobium", "Rhizobium_complex", rownames(core_abund))

annotation_col <- meta_R[, c("Planting methods", "Exogenous substance", "Stress")]
colnames(annotation_col) <- c("Planting_Method", "Exogenous_Substance", "Stress_Condition")
annotation_col[] <- lapply(annotation_col, as.factor)

ann_colors <- list(
  Planting_Method = c("Monocrop" = "#E64B35", "Continuous cropping" = "#4DBBD5"),
  Exogenous_Substance = c("None" = "#F39B7F", "PGPR" = "#3C5488", "Compound" = "#8491B4", "Fertilizer" = "#91D1C2", "Compound PGPR" = "#7E6148"),
  Stress_Condition = c("CK" = "#00A087", "Stress" = "#DC0000")
)

pdf("Fig_Core_Genera_Heatmap.pdf", width = 12, height = 5)
pheatmap(mat = core_abund, scale = "row", annotation_col = annotation_col, annotation_colors = ann_colors,
         color = colorRampPalette(c("#313695", "white", "#a50026"))(50), breaks = seq(-3, 3, length.out = 51),
         cluster_rows = TRUE, cluster_cols = TRUE, show_colnames = FALSE, fontsize_row = 11, fontface_row = "italic",
         border_color = NA, main = "Relative Abundance Dynamics of Strict-Core Genera")
dev.off()

# ------------------------------------------------------------------------------
# Part 3: Differential Abundance (DESeq2) & Biomarker Visualization
# ------------------------------------------------------------------------------
cat("Step 3: Executing DESeq2 analysis for context-dependent biomarker identification...\n")

# DESeq2 Execution Engine
draw_macro_micro_plots <- function(meta_data, counts_data, target_col, test_group, ref_group, out_prefix) {
  
  colnames(meta_data)[colnames(meta_data) == target_col] <- "Condition"
  if("Study" %in% colnames(meta_data)) meta_data$Study <- factor(meta_data$Study)
  meta_data$Condition <- factor(meta_data$Condition)
  meta_data$Condition <- relevel(meta_data$Condition, ref = ref_group)
  
  design_formula <- if(length(unique(meta_data$Study)) > 1) as.formula("~ Study + Condition") else as.formula("~ Condition")
  
  # DESeq2 object construction & count conversion
  counts_mat <- as.matrix(counts_data)
  mode(counts_mat) <- "integer"
  dds <- DESeqDataSetFromMatrix(countData = counts_mat, colData = meta_data, design = design_formula)
  
  dds <- dds[rowSums(counts(dds)) >= 10, ]
  dds <- estimateSizeFactors(dds, type = "poscounts")
  dds <- DESeq(dds, quiet = TRUE)
  
  res <- as.data.frame(results(dds, contrast = c("Condition", test_group, ref_group)))
  res$OTU_ID <- rownames(res)
  
  # Filter significant features
  sig_res <- res %>% 
    filter(!is.na(pvalue) & !is.na(log2FoldChange) & padj < 0.05 & abs(log2FoldChange) > 1 & baseMean > 2) %>%
    mutate(Status = ifelse(log2FoldChange > 0, paste("Enriched in", test_group), paste("Depleted in", test_group)))
  
  if(nrow(sig_res) == 0) return(NULL)
  
  sig_tax <- merge(sig_res, tax_clean, by="OTU_ID", all.x=TRUE)
  
  # Export results
  write.csv(sig_tax, paste0("Output_", out_prefix, "_Significant_Taxa.csv"), row.names = FALSE)
  
  # Phylum Manhattan Plot
  top_phyla <- sig_tax %>% count(Phylum) %>% top_n(8, n) %>% pull(Phylum)
  sig_tax$Plot_Phylum <- ifelse(sig_tax$Phylum %in% top_phyla, sig_tax$Phylum, "Others")
  
  my_colors <- setNames(c("#DC0000", "#3C5488"), c(paste("Enriched in", test_group), paste("Depleted in", test_group)))
  
  p_man <- ggplot(sig_tax, aes(x = Plot_Phylum, y = log2FoldChange, color = Status, size = baseMean)) +
    geom_jitter(width = 0.2, alpha = 0.7) + geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.5) +
    scale_color_manual(values = my_colors) + theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic")) +
    labs(title = paste("Manhattan Plot:", out_prefix), x = "Phylum", y = "log2(Fold Change)")
  
  ggsave(paste0("Fig_Manhattan_", out_prefix, ".pdf"), p_man, width = 10, height = 6)
  
  # Genus Lollipop Plot
  top20 <- sig_tax %>% arrange(padj) %>% head(20) %>% mutate(Label = paste0(OTU_ID, " (", Genus, ")"))
  p_lol <- ggplot(top20, aes(x = log2FoldChange, y = fct_reorder(Label, log2FoldChange), color = Plot_Phylum)) +
    geom_segment(aes(x = 0, xend = log2FoldChange, y = Label, yend = Label), color = "gray60", linewidth = 1) +
    geom_point(aes(size = baseMean), alpha = 0.9) + theme_bw() +
    labs(title = paste("Top 20 OTUs:", out_prefix), x = "log2(Fold Change)", y = "OTU (Genus)")
  
  ggsave(paste0("Fig_Lollipop_", out_prefix, ".pdf"), p_lol, width = 11, height = 7)
}

# Execute for major hypotheses
draw_macro_micro_plots(meta_R[samples_continuous | samples_monocrop, ], asv_counts[, c(samples_continuous, samples_monocrop)], "Planting methods", "Continuous cropping", "Monocrop", "Continuous_vs_Monocrop")
draw_macro_micro_plots(meta_R[samples_stress | samples_ck, ], asv_counts[, c(samples_stress, samples_ck)], "Stress", "Stress", "CK", "Stress_vs_CK")

# ------------------------------------------------------------------------------
# Soil-compartment analyses used for Fig. 1 and Fig. 2 are intentionally kept
# in scripts 05 and 06. Candidate prioritization in this script uses
# rhizosphere samples only and does not depend on rhizosphere-versus-bulk-soil
# contrasts.
# ------------------------------------------------------------------------------
cat("Execution completed. Rhizosphere candidate-prioritization outputs were generated successfully.\n")
