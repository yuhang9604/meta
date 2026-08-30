# ==============================================================================
# Script Name: 06_Fig2_Soil_Compartment_Reanalysis.R
# Fig. 2 reanalysis: rhizosphere versus bulk-soil differential genera
#
# Statistical design
#   1. Within-study comparable subset:
#      stratified Wilcoxon rank-sum test (samples are independent, stratified by
#      Study), followed by Benjamini-Hochberg correction across genera.
#   2. Integrated dataset:
#      ANCOM-BC2 with Study as a fixed covariate.
#
# Positive effect = enriched in rhizosphere; negative = enriched in bulk soil.
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)
set.seed(20260830)
publication_font <- "Arial"
width_mm = 183
height_mm = 180

# ----------------------------- 1. User settings -------------------------------
input_dir <- "."
feature_path <- file.path(input_dir, "feature-table.tsv")
taxonomy_path <- file.path(input_dir, "taxonomy.tsv")
metadata_path <- file.path(input_dir, "metadata_perfect_match.txt")
output_dir <- file.path(input_dir, "Fig2_Reanalysis")

prevalence_cutoff <- 0.10  # genus must occur in >=10% of the 60-sample subset
minimum_total_count <- 10
fdr_cutoff <- 0.05
top_n_taxa <- 15
permutations <- 9999       # used only by the stratified rank test

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# --------------------------- 2. Package checking ------------------------------
cran_packages <- c(
  "dplyr", "tidyr", "tibble", "stringr", "ggplot2", "coin",
  "patchwork", "ggrepel", "scales", "CVXR"
)
missing_cran <- cran_packages[!vapply(cran_packages, requireNamespace,
                                     logical(1), quietly = TRUE)]
if (length(missing_cran) > 0) {
  stop(
    "Missing required package(s): ", paste(missing_cran, collapse = ", "),
    ". Install them in a clean R session before running this script."
  )
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  stop("BiocManager is not installed. Install it in a clean R session first.")
}
missing_bioc <- c("ANCOMBC", "phyloseq")
missing_bioc <- missing_bioc[!vapply(missing_bioc, requireNamespace,
                                    logical(1), quietly = TRUE)]
if (length(missing_bioc) > 0) {
  stop(
    "Missing required Bioconductor package(s): ",
    paste(missing_bioc, collapse = ", "),
    ". Install them in a clean R session before running this script."
  )
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(ggplot2)
  library(coin)
  library(patchwork)
  library(ggrepel)
  library(phyloseq)
})

# ----------------------------- 3. Read inputs ---------------------------------
read_feature_table <- function(path) {
  x <- read.delim(path, skip = 1, check.names = FALSE, quote = "",
                  comment.char = "", row.names = 1)
  x[] <- lapply(x, function(z) as.numeric(as.character(z)))
  x <- as.matrix(x)
  x[is.na(x)] <- 0
  storage.mode(x) <- "numeric"
  x
}

normalise_compartment <- function(x) {
  z <- tolower(trimws(as.character(x)))
  out <- ifelse(
    z %in% c("r", "rhizosphere", "rhizosphere soil", "rhizosphere_soil"),
    "Rhizosphere",
    ifelse(z %in% c("b", "bulk", "bulk soil", "bulk_soil"),
           "Bulk Soil", NA_character_)
  )
  out
}

strip_rank <- function(x) {
  x <- trimws(x)
  x <- sub("^[A-Za-z]__", "", x)
  x[x %in% c("", "NA", "na", "Unassigned", "unassigned")] <- NA_character_
  x
}

counts_otu <- read_feature_table(feature_path)

meta <- read.delim(metadata_path, check.names = FALSE, quote = "",
                   comment.char = "")
colnames(meta)[1] <- "SampleID"
required_meta <- c("SampleID", "SampleType", "Study")
if (!all(required_meta %in% colnames(meta))) {
  stop("Metadata must contain SampleID, SampleType and Study columns.")
}
meta <- meta %>%
  mutate(
    SampleID = as.character(SampleID),
    Study = factor(Study),
    Compartment = normalise_compartment(SampleType)
  ) %>%
  filter(!is.na(Compartment))

tax <- read.delim(taxonomy_path, check.names = FALSE, quote = "",
                  comment.char = "")
colnames(tax)[1:2] <- c("FeatureID", "Taxon")
tax_split <- str_split_fixed(tax$Taxon, ";\\s*", 7)
tax$Phylum <- strip_rank(tax_split[, 2])
tax$Genus <- strip_rank(tax_split[, 6])
tax <- tax %>%
  filter(
    FeatureID %in% rownames(counts_otu),
    !is.na(Phylum), !is.na(Genus),
    !str_detect(str_to_lower(Genus), "uncultured|unclassified|unknown"),
    !str_detect(str_to_lower(Taxon), "chloroplast|mitochond")
  ) %>%
  mutate(GenusKey = paste(Phylum, Genus, sep = "||"))

common_samples <- intersect(meta$SampleID, colnames(counts_otu))
if (length(common_samples) < 10) stop("Too few common samples between metadata and feature table.")
meta <- meta %>% filter(SampleID %in% common_samples)
meta <- meta[match(common_samples, meta$SampleID), , drop = FALSE]
counts_otu <- counts_otu[, common_samples, drop = FALSE]

# Aggregate 99% closed-reference OTUs to genus level.
tax <- tax[match(intersect(rownames(counts_otu), tax$FeatureID), tax$FeatureID), ]
counts_for_tax <- counts_otu[tax$FeatureID, , drop = FALSE]
genus_counts <- rowsum(counts_for_tax, group = tax$GenusKey, reorder = FALSE)
genus_annotation <- tax %>%
  distinct(GenusKey, Phylum, Genus) %>%
  filter(GenusKey %in% rownames(genus_counts))

# Relative abundances are calculated before genus filtering.
library_sizes <- colSums(genus_counts)
if (any(library_sizes <= 0)) stop("At least one sample has zero classified bacterial counts.")
genus_rel <- sweep(genus_counts, 2, library_sizes, "/")

# ------------------- 4. Identify within-study comparison ----------------------
study_composition <- meta %>%
  count(Study, Compartment, name = "n") %>%
  pivot_wider(names_from = Compartment, values_from = n, values_fill = 0)

if (!all(c("Bulk Soil", "Rhizosphere") %in% colnames(study_composition))) {
  stop("No studies contain both rhizosphere and bulk-soil samples.")
}

eligible_studies <- study_composition %>%
  filter(`Bulk Soil` > 0, Rhizosphere > 0) %>%
  pull(Study) %>% as.character()

meta_within <- meta %>% filter(as.character(Study) %in% eligible_studies)
within_samples <- meta_within$SampleID

write.csv(study_composition,
          file.path(output_dir, "Fig2_study_sample_composition.csv"),
          row.names = FALSE)

cat("Studies containing both compartments:", paste(eligible_studies, collapse = ", "), "\n")
cat("Within-study sample number:", length(within_samples), "\n")

# Use one prespecified tested-genus universe for both analyses.
prevalence <- rowMeans(genus_counts[, within_samples, drop = FALSE] > 0)
total_count <- rowSums(genus_counts)
tested_taxa <- names(prevalence)[
  prevalence >= prevalence_cutoff & total_count >= minimum_total_count
]
if (length(tested_taxa) < 2) stop("Too few genera passed the prevalence/count filters.")

genus_counts_test <- genus_counts[tested_taxa, , drop = FALSE]
genus_rel_test <- genus_rel[tested_taxa, , drop = FALSE]

positive_values <- genus_rel_test[, within_samples, drop = FALSE]
positive_values <- positive_values[positive_values > 0]
pseudocount <- if (length(positive_values) > 0) max(min(positive_values) / 2, 1e-8) else 1e-8

# ---------------- 5. Stratified Wilcoxon rank-sum analysis --------------------
analyse_one_genus <- function(taxon_key) {
  dat <- meta_within %>%
    transmute(
      SampleID,
      Study = droplevels(factor(Study)),
      Compartment = factor(Compartment, levels = c("Bulk Soil", "Rhizosphere")),
      RelativeAbundance = as.numeric(genus_rel_test[taxon_key, SampleID]),
      Log2Abundance = log2(RelativeAbundance + pseudocount)
    )

  if (length(unique(dat$RelativeAbundance)) < 2) {
    p_value <- 1
  } else {
    wt <- suppressWarnings(
      coin::wilcox_test(
        RelativeAbundance ~ Compartment | Study,
        data = dat,
        distribution = coin::approximate(nresample = permutations)
      )
    )
    # coin::pvalue() retains distribution-specific attributes.  Strip those
    # attributes so results from different genera can be combined safely.
    p_value <- as.numeric(coin::pvalue(wt))
  }

  fit_effect <- lm(Log2Abundance ~ Study + Compartment, data = dat)
  coef_name <- "CompartmentRhizosphere"
  adjusted_log2_difference <- if (coef_name %in% names(coef(fit_effect))) {
    unname(coef(fit_effect)[coef_name])
  } else {
    NA_real_
  }

  study_effects <- dat %>%
    group_by(Study, Compartment) %>%
    summarise(mean_rel = mean(RelativeAbundance), .groups = "drop") %>%
    pivot_wider(names_from = Compartment, values_from = mean_rel) %>%
    mutate(log2FC = log2((Rhizosphere + pseudocount) / (`Bulk Soil` + pseudocount)))

  direction_consistent <- if (nrow(study_effects) > 0 && is.finite(adjusted_log2_difference)) {
    all(sign(study_effects$log2FC) == sign(adjusted_log2_difference))
  } else {
    FALSE
  }

  list(
    result = data.frame(
      GenusKey = taxon_key,
      effect_log2 = adjusted_log2_difference,
      p_value = p_value,
      direction_consistent_across_studies = direction_consistent
    ),
    study_effects = study_effects %>% mutate(GenusKey = taxon_key)
  )
}

within_list <- lapply(tested_taxa, analyse_one_genus)
within_results <- bind_rows(lapply(within_list, function(x) x$result)) %>%
  mutate(
    q_value = p.adjust(p_value, method = "BH"),
    significant = !is.na(q_value) & q_value < fdr_cutoff,
    direction = ifelse(effect_log2 >= 0, "Rhizosphere", "Bulk Soil")
  ) %>%
  left_join(genus_annotation, by = "GenusKey") %>%
  arrange(q_value, desc(abs(effect_log2)))

per_study_effects <- bind_rows(lapply(within_list, function(x) x$study_effects)) %>%
  left_join(genus_annotation, by = "GenusKey")

write.csv(within_results,
          file.path(output_dir, "Fig2_within_study_stratified_Wilcoxon.csv"),
          row.names = FALSE)
write.csv(per_study_effects,
          file.path(output_dir, "Fig2_per_study_log2FC.csv"),
          row.names = FALSE)

# ---------------------- 6. Study-adjusted ANCOM-BC2 ----------------------------
sample_df <- meta %>%
  select(SampleID, Study, Compartment) %>%
  mutate(
    Study = droplevels(factor(Study)),
    Compartment = factor(Compartment, levels = c("Bulk Soil", "Rhizosphere"))
  ) %>%
  column_to_rownames("SampleID")

tax_df <- genus_annotation %>%
  filter(GenusKey %in% tested_taxa) %>%
  column_to_rownames("GenusKey")

count_matrix <- round(genus_counts_test[, rownames(sample_df), drop = FALSE])
ps <- phyloseq(
  otu_table(count_matrix, taxa_are_rows = TRUE),
  sample_data(sample_df),
  tax_table(as.matrix(tax_df[, c("Phylum", "Genus"), drop = FALSE]))
)

ancom_fit <- ANCOMBC::ancombc2(
  data = ps,
  tax_level = NULL,
  fix_formula = "Study + Compartment",
  rand_formula = NULL,
  p_adj_method = "BH",
  pseudo_sens = TRUE,
  prv_cut = 0,
  lib_cut = 0,
  s0_perc = 0.05,
  group = "Compartment",
  struc_zero = TRUE,
  neg_lb = TRUE,
  alpha = fdr_cutoff,
  n_cl = 1,
  verbose = FALSE,
  global = FALSE,
  pairwise = FALSE,
  dunnet = FALSE,
  trend = FALSE
)

ancom_raw <- as.data.frame(ancom_fit$res)
if (!"taxon" %in% colnames(ancom_raw)) {
  ancom_raw$taxon <- rownames(ancom_raw)
}

lfc_col <- grep("^lfc_.*Compartment.*Rhizosphere", colnames(ancom_raw), value = TRUE)
if (length(lfc_col) != 1) {
  stop(
    "Could not uniquely identify the ANCOM-BC2 rhizosphere coefficient. Available columns: ",
    paste(colnames(ancom_raw), collapse = ", ")
  )
}
suffix <- sub("^lfc_", "", lfc_col)
p_col <- paste0("p_", suffix)
q_col <- paste0("q_", suffix)
diff_col <- paste0("diff_", suffix)

if (!all(c(p_col, q_col) %in% colnames(ancom_raw))) {
  stop("ANCOM-BC2 result did not contain the expected p/q columns.")
}

ancom_results <- ancom_raw %>%
  transmute(
    GenusKey = taxon,
    effect_log2 = .data[[lfc_col]] / log(2),
    p_value = .data[[p_col]],
    q_value = .data[[q_col]],
    significant = if (diff_col %in% colnames(ancom_raw)) {
      as.logical(.data[[diff_col]])
    } else {
      !is.na(q_value) & q_value < fdr_cutoff
    },
    direction = ifelse(effect_log2 >= 0, "Rhizosphere", "Bulk Soil")
  ) %>%
  left_join(genus_annotation, by = "GenusKey") %>%
  arrange(q_value, desc(abs(effect_log2)))

write.csv(ancom_results,
          file.path(output_dir, "Fig2_integrated_ANCOMBC2_Study_adjusted.csv"),
          row.names = FALSE)

# ------------------------- 7. Concordance summary ------------------------------
merged_results <- within_results %>%
  select(GenusKey, Phylum, Genus,
         within_effect_log2 = effect_log2,
         within_p = p_value,
         within_q = q_value,
         within_significant = significant,
         direction_consistent_across_studies) %>%
  full_join(
    ancom_results %>%
      select(GenusKey,
             ancom_effect_log2 = effect_log2,
             ancom_p = p_value,
             ancom_q = q_value,
             ancom_significant = significant),
    by = "GenusKey"
  ) %>%
  mutate(
    same_direction = sign(within_effect_log2) == sign(ancom_effect_log2),
    overlap_class = case_when(
      within_significant & ancom_significant & same_direction ~ "Both, concordant",
      within_significant & ancom_significant & !same_direction ~ "Both, discordant",
      within_significant & !ancom_significant ~ "Within-study only",
      !within_significant & ancom_significant ~ "ANCOM-BC2 only",
      TRUE ~ "Not significant"
    ),
    strict_recurrent = within_significant & ancom_significant & same_direction &
      direction_consistent_across_studies
  )

write.csv(merged_results,
          file.path(output_dir, "Fig2_merged_concordance_results.csv"),
          row.names = FALSE)
write.csv(filter(merged_results, strict_recurrent),
          file.path(output_dir, "Fig2_strict_recurrent_genera.csv"),
          row.names = FALSE)

# ------------------------------- 8. Plotting -----------------------------------
colours <- c("Rhizosphere" = "#D89A2B", "Bulk Soil" = "#3A8FB7",
             "Not significant" = "#B7B7B7")

make_effect_panel <- function(res, title_text, panel_letter) {
  plot_dat <- res %>%
    mutate(rank_q = ifelse(is.na(q_value), 1, q_value)) %>%
    arrange(rank_q, desc(abs(effect_log2))) %>%
    # slice_head() already returns all rows when fewer than top_n_taxa exist.
    # Keep n as a constant/external scalar for compatibility with recent dplyr.
    slice_head(n = top_n_taxa) %>%
    mutate(
      display_status = ifelse(significant, direction, "Not significant"),
      Genus = factor(Genus, levels = rev(Genus))
    )

  ggplot(plot_dat, aes(x = effect_log2, y = Genus, colour = display_status)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey65", linewidth = 0.35) +
    geom_segment(aes(x = 0, xend = effect_log2, yend = Genus), linewidth = 0.55) +
    geom_point(size = 2.4) +
    scale_colour_manual(values = colours, drop = FALSE) +
    labs(title = title_text, x = "Study-adjusted log2 abundance difference",
         y = NULL, colour = NULL, tag = panel_letter) +
    theme_classic(base_size = 8.5, base_family = publication_font) +
    theme(
      axis.text.y = element_text(face = "italic"),
      legend.position = "bottom",
      plot.title = element_text(face = "bold", size = 9),
      plot.tag = element_text(face = "bold")
    )
}

make_phylum_panel <- function(res, title_text, panel_letter) {
  dat <- res %>%
    filter(significant, !is.na(Phylum)) %>%
    count(Phylum, direction, name = "n") %>%
    mutate(signed_n = ifelse(direction == "Rhizosphere", n, -n))

  if (nrow(dat) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0.5, y = 0.5, label = "No genus met BH q < 0.05",
                 size = 3.1) +
        labs(title = title_text, tag = panel_letter) +
        xlim(0, 1) + ylim(0, 1) +
        theme_void(base_size = 8.5, base_family = publication_font) +
        theme(plot.title = element_text(face = "bold", size = 9),
              plot.tag = element_text(face = "bold"))
    )
  }

  phylum_order <- dat %>% group_by(Phylum) %>%
    summarise(total = sum(n), .groups = "drop") %>%
    arrange(total) %>% pull(Phylum)
  dat$Phylum <- factor(dat$Phylum, levels = phylum_order)

  ggplot(dat, aes(x = signed_n, y = Phylum, fill = direction)) +
    geom_col(width = 0.72) +
    geom_vline(xintercept = 0, colour = "grey45", linewidth = 0.35) +
    scale_fill_manual(values = colours[c("Rhizosphere", "Bulk Soil")]) +
    scale_x_continuous(labels = abs) +
    labs(title = title_text, x = "Number of significant genera", y = NULL,
         fill = NULL, tag = panel_letter) +
    theme_classic(base_size = 8.5, base_family = publication_font) +
    theme(legend.position = "bottom",
          axis.text.y = element_text(face = "italic"),
          plot.title = element_text(face = "bold", size = 9),
          plot.tag = element_text(face = "bold"))
}

scatter_colours <- c(
  "Both, concordant" = "#138A72",
  "Both, discordant" = "#B2182B",
  "Within-study only" = "#6A51A3",
  "ANCOM-BC2 only" = "#E08214",
  "Not significant" = "#C8C8C8"
)

label_dat <- merged_results %>% filter(strict_recurrent)
p_e <- ggplot(merged_results,
              aes(x = within_effect_log2, y = ancom_effect_log2,
                  colour = overlap_class)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey70", linewidth = 0.35) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey70", linewidth = 0.35) +
  geom_abline(slope = 1, intercept = 0, colour = "grey55", linewidth = 0.35) +
  geom_point(alpha = 0.82, size = 1.9) +
  ggrepel::geom_text_repel(
    data = label_dat, aes(label = Genus), size = 2.5, fontface = "italic",
    max.overlaps = Inf, min.segment.length = 0
  ) +
  scale_colour_manual(values = scatter_colours, drop = FALSE) +
  labs(
    title = "Cross-analysis effect concordance",
    subtitle = paste0("Strict recurrent genera: ", sum(merged_results$strict_recurrent, na.rm = TRUE)),
    x = "Within-study adjusted effect (log2)",
    y = "ANCOM-BC2 effect (log2)", colour = NULL, tag = "e"
  ) +
  theme_classic(base_size = 8.5, base_family = publication_font) +
  theme(legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 9),
        plot.subtitle = element_text(size = 7.5),
        plot.tag = element_text(face = "bold"))

p_a <- make_effect_panel(within_results,
                         "Within-study stratified rank-sum analysis", "a")
p_b <- make_effect_panel(ancom_results,
                         "Integrated ANCOM-BC2 (Study adjusted)", "b")
p_c <- make_phylum_panel(within_results,
                         "Within-study significant genera", "c")
p_d <- make_phylum_panel(ancom_results,
                         "ANCOM-BC2 significant genera", "d")

top_row <- (p_a | p_b) + plot_layout(widths = c(1, 1))
bottom_row <- (p_c | p_d | p_e) + plot_layout(widths = c(0.8, 0.8, 1.25))
fig2 <- top_row / bottom_row +
  plot_layout(heights = c(1.15, 1)) +
  plot_annotation(
    title = "Rhizosphere-associated taxonomic differences across studies",
    theme = theme(plot.title = element_text(face = "bold", size = 11, hjust = 0.5))
  )

grDevices::svg(file.path(output_dir, "Fig2_reanalysis.svg"),
               width = width_mm / 25.4, height = height_mm / 25.4,
               family = publication_font)
print(fig2)
dev.off()

grDevices::cairo_pdf(file.path(output_dir, "Fig2_reanalysis.pdf"),
                     width = width_mm / 25.4, height = height_mm / 25.4,
                     family = publication_font)
print(fig2)
dev.off()

ggsave(file.path(output_dir, "Fig2_reanalysis.png"), fig2,
       width = width_mm, height = height_mm, units = "mm", dpi = 600,
       bg = "white")
ggsave(file.path(output_dir, "Fig2_reanalysis.tiff"), fig2,
       width = width_mm, height = height_mm, units = "mm", dpi = 600,
       compression = "lzw", bg = "white")

# ------------------------------ 9. Text summary --------------------------------
summary_lines <- c(
  "FIGURE 2 REANALYSIS SUMMARY",
  "===========================",
  paste0("Integrated samples: ", nrow(meta)),
  paste0("Within-study comparable samples: ", nrow(meta_within)),
  paste0("Eligible studies: ", paste(eligible_studies, collapse = ", ")),
  paste0("Tested genera: ", length(tested_taxa)),
  paste0("Within-study significant genera (BH q < 0.05): ",
         sum(within_results$significant, na.rm = TRUE)),
  paste0("ANCOM-BC2 significant genera (BH q < 0.05): ",
         sum(ancom_results$significant, na.rm = TRUE)),
  paste0("Significant in both with concordant direction: ",
         sum(merged_results$overlap_class == "Both, concordant", na.rm = TRUE)),
  paste0("Strict recurrent genera (also direction-consistent in both studies): ",
         sum(merged_results$strict_recurrent, na.rm = TRUE)),
  "",
  "Interpretation: positive effects indicate higher abundance in rhizosphere;",
  "negative effects indicate higher abundance in bulk soil."
)
writeLines(summary_lines, file.path(output_dir, "Fig2_analysis_summary.txt"))
capture.output(sessionInfo(), file = file.path(output_dir, "R_sessionInfo.txt"))

cat(paste(summary_lines, collapse = "\n"), "\n")
cat("\nAll outputs were written to:\n", normalizePath(output_dir), "\n")
