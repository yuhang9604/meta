# ================================================================
# Script Name: 05_Fig1_Alpha_Beta_Diversity_Reanalysis.R
# Complete reanalysis and reconstruction of manuscript Fig. 1
#
# Design logic
#   1. All 376 samples are retained for descriptive panels.
#   2. Study-adjusted inference is obtained by blocking permutations/tests
#      within Study. Studies containing only one soil compartment do not
#      contribute to the SampleType contrast.
#   3. The primary within-study sensitivity analysis therefore uses the
#      60 independent samples from studies containing both compartments.
#   4. No samples are treated as one-to-one pairs.
# ================================================================

options(stringsAsFactors = FALSE)
set.seed(20260830)

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(vegan)
  library(permute)
  library(coin)
  library(patchwork)
})

# ---------------------------
# 1. Paths and settings
# ---------------------------

INPUT_DIR <- "."
METADATA_PATH <- file.path(INPUT_DIR, "metadata_perfect_match.txt")
FEATURE_PATH  <- file.path(INPUT_DIR, "feature-table.tsv")
OUTPUT_DIR <- file.path(INPUT_DIR, "Fig1_complete_reanalysis")

RAREFACTION_DEPTH <- 1981
N_PERM <- 999
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

COLORS <- c("Rhizosphere" = "#55AFCF", "Bulk Soil" = "#E6AD4B")
SHAPES <- c("Rhizosphere" = 16, "Bulk Soil" = 17)

# ---------------------------
# 2. Robust readers/helpers
# ---------------------------

read_table_robust <- function(path) {
  enc_guess <- tryCatch(
    readr::guess_encoding(path, n_max = 10000)$encoding[1],
    error = function(e) "UTF-8"
  )
  if (is.na(enc_guess) || length(enc_guess) == 0) enc_guess <- "UTF-8"

  preview <- readr::read_lines(
    path, n_max = 5, locale = locale(encoding = enc_guess), progress = FALSE
  )
  skip_n <- if (length(preview) > 0 &&
                grepl("Constructed from biom file", preview[1], ignore.case = TRUE)) 1 else 0
  header_line <- preview[min(skip_n + 1, length(preview))]
  n_tabs <- lengths(regmatches(header_line, gregexpr("\\t", header_line)))
  n_commas <- lengths(regmatches(header_line, gregexpr(",", header_line)))
  delim_used <- ifelse(n_tabs >= n_commas, "\t", ",")

  out <- readr::read_delim(
    path, delim = delim_used, skip = skip_n,
    locale = locale(encoding = enc_guess), trim_ws = TRUE,
    name_repair = "minimal", show_col_types = FALSE, progress = FALSE
  )
  out <- as.data.frame(out, check.names = FALSE)
  names(out) <- sub("^\\ufeff", "", names(out))
  out
}

normalize_sample_type <- function(x) {
  z <- tolower(trimws(as.character(x)))
  out <- rep(NA_character_, length(z))
  out[z %in% c("r", "rhizosphere", "rhizosphere soil", "rhizosphere_soil")] <-
    "Rhizosphere"
  out[z %in% c("b", "bulk", "bulk soil", "bulk_soil")] <- "Bulk Soil"
  out[is.na(out) & grepl("rhizo", z)] <- "Rhizosphere"
  out[is.na(out) & grepl("bulk", z)] <- "Bulk Soil"
  out
}

fmt_p <- function(p) {
  ifelse(
    is.na(p), "NA",
    ifelse(p < 0.001, format(p, scientific = TRUE, digits = 2), sprintf("%.3f", p))
  )
}

make_perm_matrix <- function(blocks, nperm = 999, seed = 20260830) {
  ctrl <- permute::how(nperm = nperm)
  setBlocks(ctrl) <- factor(blocks)
  setWithin(ctrl) <- Within(type = "free")
  set.seed(seed)
  permute::shuffleSet(length(blocks), nset = nperm, control = ctrl)
}

extract_adonis_row <- function(x, term, scope) {
  z <- as.data.frame(x)
  if (!term %in% rownames(z)) stop("Term not found in PERMANOVA: ", term)
  data.frame(
    Scope = scope,
    Term = term,
    Df = z[term, "Df"],
    SumOfSqs = z[term, "SumOfSqs"],
    R2 = z[term, "R2"],
    F = z[term, "F"],
    P_value = z[term, "Pr(>F)"],
    stringsAsFactors = FALSE
  )
}

# ---------------------------
# 3. Read and align inputs
# ---------------------------

metadata_raw <- read_table_robust(METADATA_PATH)
feature_raw <- read_table_robust(FEATURE_PATH)

metadata_all <- metadata_raw %>%
  transmute(
    SampleID = trimws(as.character(.data[[names(metadata_raw)[1]]])),
    Study = trimws(as.character(.data[["Study"]])),
    SampleType = normalize_sample_type(.data[["SampleType"]])
  ) %>%
  filter(!is.na(SampleID), SampleID != "", !is.na(Study), Study != "",
         !is.na(SampleType))

if (anyDuplicated(metadata_all$SampleID)) stop("Duplicated SampleID in metadata.")

metadata_all$Study <- factor(metadata_all$Study)
metadata_all$SampleType <- factor(
  metadata_all$SampleType, levels = c("Rhizosphere", "Bulk Soil")
)

sample_composition <- metadata_all %>%
  count(Study, SampleType, name = "n") %>%
  pivot_wider(names_from = SampleType, values_from = n, values_fill = 0) %>%
  mutate(Total = Rhizosphere + `Bulk Soil`,
         Contains_both = Rhizosphere > 0 & `Bulk Soil` > 0)

write.csv(sample_composition,
          file.path(OUTPUT_DIR, "Fig1_sample_composition_by_study.csv"),
          row.names = FALSE)

# Remove embedded taxonomy if present.
tax_cols <- names(feature_raw)[tolower(names(feature_raw)) %in%
                                 tolower(c("taxonomy", "taxon", "Consensus.Lineage",
                                           "Consensus Lineage"))]
if (length(tax_cols) > 0) feature_raw[[tax_cols[1]]] <- NULL

first_col <- names(feature_raw)[1]
first_numeric <- suppressWarnings(as.numeric(feature_raw[[first_col]]))
if (all(is.na(first_numeric))) {
  feature_ids <- trimws(as.character(feature_raw[[first_col]]))
  feature_raw[[first_col]] <- NULL
} else {
  feature_ids <- paste0("OTU_", seq_len(nrow(feature_raw)))
}

feature_numeric <- as.data.frame(
  lapply(feature_raw, function(x) suppressWarnings(as.numeric(as.character(x)))),
  check.names = FALSE
)
rownames(feature_numeric) <- feature_ids

col_overlap <- sum(colnames(feature_numeric) %in% metadata_all$SampleID)
row_overlap <- sum(rownames(feature_numeric) %in% metadata_all$SampleID)
if (col_overlap >= row_overlap && col_overlap > 0) {
  count_matrix <- t(as.matrix(feature_numeric))
} else if (row_overlap > col_overlap && row_overlap > 0) {
  count_matrix <- as.matrix(feature_numeric)
} else {
  stop("Sample IDs in feature table and metadata do not match.")
}

storage.mode(count_matrix) <- "numeric"
count_matrix[is.na(count_matrix)] <- 0
if (any(count_matrix < 0)) stop("Negative counts detected.")
if (any(abs(count_matrix - round(count_matrix)) > 1e-6)) {
  stop("Feature table is not an integer OTU count table.")
}
count_matrix <- round(count_matrix)

common <- metadata_all$SampleID[metadata_all$SampleID %in% rownames(count_matrix)]
metadata_all <- metadata_all[match(common, metadata_all$SampleID), , drop = FALSE]
count_matrix <- count_matrix[common, , drop = FALSE]
rownames(metadata_all) <- metadata_all$SampleID
count_matrix <- count_matrix[, colSums(count_matrix) > 0, drop = FALSE]

lib_size <- rowSums(count_matrix)
keep_depth <- lib_size >= RAREFACTION_DEPTH
if (any(!keep_depth)) {
  write.csv(data.frame(SampleID = names(lib_size)[!keep_depth],
                       LibrarySize = lib_size[!keep_depth]),
            file.path(OUTPUT_DIR, "Samples_removed_below_rarefaction_depth.csv"),
            row.names = FALSE)
}
count_matrix <- count_matrix[keep_depth, , drop = FALSE]
metadata_all <- metadata_all[rownames(count_matrix), , drop = FALSE]

set.seed(20260830)
rarefied_all <- vegan::rrarefy(count_matrix, sample = RAREFACTION_DEPTH)
rarefied_all <- rarefied_all[, colSums(rarefied_all) > 0, drop = FALSE]

eligible_studies <- sample_composition %>%
  filter(Contains_both) %>%
  pull(Study) %>%
  as.character()
subset_ids <- metadata_all$SampleID[as.character(metadata_all$Study) %in% eligible_studies]
metadata_subset <- droplevels(metadata_all[subset_ids, , drop = FALSE])
rarefied_subset <- rarefied_all[subset_ids, , drop = FALSE]

# ---------------------------
# 4. Alpha diversity
# ---------------------------

make_alpha <- function(mat, meta) {
  out <- data.frame(
    SampleID = rownames(mat),
    Study = meta[rownames(mat), "Study"],
    SampleType = meta[rownames(mat), "SampleType"],
    Observed_Features = rowSums(mat > 0),
    Shannon = vegan::diversity(mat, index = "shannon"),
    stringsAsFactors = FALSE
  )
  out$Pielou_Evenness <- ifelse(
    out$Observed_Features > 1,
    out$Shannon / log(out$Observed_Features), NA_real_
  )
  out
}

alpha_all <- make_alpha(rarefied_all, metadata_all)
alpha_subset <- make_alpha(rarefied_subset, metadata_subset)
metrics <- c("Observed_Features", "Shannon", "Pielou_Evenness")

# Unadjusted all-sample tests are exported for audit only; they are not used
# as manuscript inference because Study and SampleType are strongly confounded.
alpha_unadjusted <- bind_rows(lapply(metrics, function(metric) {
  f <- as.formula(paste0(metric, " ~ SampleType"))
  wt <- wilcox.test(f, data = alpha_all, exact = FALSE)
  data.frame(Metric = metric, Test = "Unadjusted Wilcoxon (audit only)",
             P_value = wt$p.value)
})) %>% mutate(BH_FDR = p.adjust(P_value, "BH"))

# Valid study-stratified tests. Single-compartment studies carry no contrast;
# the effective inferential subset is therefore S22 and S3.
alpha_stratified <- bind_rows(lapply(metrics, function(metric) {
  f <- as.formula(paste0(metric, " ~ SampleType | Study"))
  set.seed(20260830)
  wt <- coin::wilcox_test(
    f, data = alpha_subset,
    distribution = coin::approximate(nresample = 9999)
  )
  data.frame(Metric = metric,
             Test = "Study-stratified Wilcoxon",
             Statistic = as.numeric(coin::statistic(wt)),
             P_value = as.numeric(coin::pvalue(wt)))
})) %>% mutate(BH_FDR = p.adjust(P_value, "BH"))

write.csv(alpha_all, file.path(OUTPUT_DIR, "Fig1_alpha_all_source_data.csv"),
          row.names = FALSE)
write.csv(alpha_subset,
          file.path(OUTPUT_DIR, "Fig1_alpha_within_study_source_data.csv"),
          row.names = FALSE)
write.csv(alpha_unadjusted,
          file.path(OUTPUT_DIR, "Fig1_alpha_all_unadjusted_audit.csv"),
          row.names = FALSE)
write.csv(alpha_stratified,
          file.path(OUTPUT_DIR, "Fig1_alpha_study_stratified_results.csv"),
          row.names = FALSE)

# ---------------------------
# 5. Beta diversity and diagnostics
# ---------------------------

bray_all <- vegan::vegdist(rarefied_all, method = "bray")
bray_subset <- vegan::vegdist(rarefied_subset, method = "bray")

meta_all_model <- metadata_all[labels(bray_all), , drop = FALSE]
meta_subset_model <- metadata_subset[labels(bray_subset), , drop = FALSE]

# Unadjusted global PERMANOVA: exported only to quantify confounding.
set.seed(20260830)
perm_global_free <- vegan::adonis2(
  bray_all ~ SampleType, data = meta_all_model,
  permutations = N_PERM
)

# Study-adjusted full-data PERMANOVA with within-study permutations.
perm_all_matrix <- make_perm_matrix(meta_all_model$Study, N_PERM, 20260830)
perm_all_adjusted <- vegan::adonis2(
  bray_all ~ Study + SampleType,
  data = meta_all_model,
  permutations = perm_all_matrix,
  by = "margin"
)

# Primary analysis in studies containing both compartments.
perm_subset_matrix <- make_perm_matrix(meta_subset_model$Study, N_PERM, 20260830)
perm_subset <- vegan::adonis2(
  bray_subset ~ Study + SampleType,
  data = meta_subset_model,
  permutations = perm_subset_matrix,
  by = "margin"
)

permanova_summary <- bind_rows(
  extract_adonis_row(perm_global_free, "SampleType", "All samples, unadjusted (audit only)"),
  extract_adonis_row(perm_all_adjusted, "Study", "All samples, study-adjusted"),
  extract_adonis_row(perm_all_adjusted, "SampleType", "All samples, study-adjusted"),
  extract_adonis_row(perm_subset, "Study", "Within-study subset"),
  extract_adonis_row(perm_subset, "SampleType", "Within-study subset")
)
write.csv(permanova_summary,
          file.path(OUTPUT_DIR, "Fig1_PERMANOVA_results.csv"), row.names = FALSE)

capture.output(perm_global_free,
               file.path(OUTPUT_DIR, "PERMANOVA_all_unadjusted_audit.txt"))
capture.output(perm_all_adjusted,
               file.path(OUTPUT_DIR, "PERMANOVA_all_study_adjusted.txt"))
capture.output(perm_subset,
               file.path(OUTPUT_DIR, "PERMANOVA_within_study_subset.txt"))

# PERMDISP is assessed separately within each eligible study so that distances
# are not calculated around centroids pooled across strongly separated studies.
per_study_beta <- list()
per_study_disp <- list()
for (st in eligible_studies) {
  ids <- rownames(meta_subset_model)[as.character(meta_subset_model$Study) == st]
  mat_st <- rarefied_subset[ids, , drop = FALSE]
  meta_st <- droplevels(meta_subset_model[ids, , drop = FALSE])
  dist_st <- vegan::vegdist(mat_st, method = "bray")

  set.seed(20260830)
  ad_st <- vegan::adonis2(dist_st ~ SampleType, data = meta_st,
                          permutations = N_PERM)
  per_study_beta[[st]] <- extract_adonis_row(ad_st, "SampleType", st)

  bd_st <- vegan::betadisper(dist_st, meta_st$SampleType)
  set.seed(20260830)
  pd_st <- vegan::permutest(bd_st, permutations = N_PERM)
  tab <- as.data.frame(pd_st$tab)
  per_study_disp[[st]] <- data.frame(
    Study = st,
    F = tab["Groups", "F"],
    P_value = tab["Groups", "Pr(>F)"],
    stringsAsFactors = FALSE
  )
}
write.csv(bind_rows(per_study_beta),
          file.path(OUTPUT_DIR, "Fig1_PERMANOVA_separate_by_study.csv"),
          row.names = FALSE)
write.csv(bind_rows(per_study_disp),
          file.path(OUTPUT_DIR, "Fig1_PERMDISP_separate_by_study.csv"),
          row.names = FALSE)

# PCoA helper
make_pcoa <- function(dist_obj, meta, scope) {
  pc <- cmdscale(dist_obj, eig = TRUE, k = 2, add = TRUE)
  pos_eig <- pc$eig[pc$eig > 0]
  pct <- 100 * pc$eig[1:2] / sum(pos_eig)
  df <- data.frame(
    SampleID = rownames(pc$points),
    PC1 = pc$points[, 1], PC2 = pc$points[, 2],
    Study = meta[rownames(pc$points), "Study"],
    SampleType = meta[rownames(pc$points), "SampleType"],
    Scope = scope,
    stringsAsFactors = FALSE
  )
  list(data = df, pct = pct)
}

pcoa_all <- make_pcoa(bray_all, meta_all_model, "All samples")
pcoa_subset <- make_pcoa(bray_subset, meta_subset_model, "Within-study subset")
write.csv(pcoa_all$data, file.path(OUTPUT_DIR, "Fig1_PCoA_all_source_data.csv"),
          row.names = FALSE)
write.csv(pcoa_subset$data,
          file.path(OUTPUT_DIR, "Fig1_PCoA_within_study_source_data.csv"),
          row.names = FALSE)

# ---------------------------
# 6. Figure construction
# ---------------------------

theme_fig1 <- function(base_size = 7.4) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.35, colour = "black"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.4, colour = "black"),
      plot.title = element_text(size = base_size + 0.5, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = base_size - 0.4, hjust = 0.5,
                                   colour = "grey30"),
      plot.tag = element_text(size = base_size + 1.1, face = "bold"),
      legend.title = element_text(size = base_size - 0.2, face = "bold"),
      legend.text = element_text(size = base_size - 0.5),
      panel.grid = element_blank(),
      plot.margin = margin(3, 4, 3, 4)
    )
}

metric_labels <- c(
  Observed_Features = "Observed OTUs",
  Shannon = "Shannon diversity",
  Pielou_Evenness = "Pielou's evenness"
)

metric_axis <- c(
  Observed_Features = "Observed OTUs",
  Shannon = "Shannon diversity",
  Pielou_Evenness = "Pielou's evenness"
)

alpha_panel <- function(df, metric, title, subtitle, point_size, point_alpha) {
  p <- ggplot(df, aes(x = SampleType, y = .data[[metric]], fill = SampleType)) +
    geom_boxplot(width = 0.54, outlier.shape = NA, linewidth = 0.45,
                 alpha = 0.78) +
    geom_jitter(aes(colour = SampleType), width = 0.12, height = 0,
                size = point_size, alpha = point_alpha, show.legend = FALSE) +
    scale_fill_manual(values = COLORS, guide = "none") +
    scale_colour_manual(values = COLORS, guide = "none") +
    scale_x_discrete(limits = c("Rhizosphere", "Bulk Soil"),
                     labels = c("Rhizosphere", "Bulk soil")) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.17))) +
    labs(x = NULL, y = metric_axis[[metric]], title = title, subtitle = subtitle) +
    theme_fig1()

  p
}

get_alpha_annot <- function(metric) {
  z <- alpha_stratified[alpha_stratified$Metric == metric, ]
  paste0("Stratified P = ", fmt_p(z$P_value),
         "; BH q = ", fmt_p(z$BH_FDR))
}

# Primary inference: correct independent-sample, study-stratified analysis.
p_a <- alpha_panel(alpha_subset, "Observed_Features", metric_labels[[1]],
                   paste0("Within-study subset (n = 60)\n",
                          get_alpha_annot("Observed_Features")),
                   1.25, 0.72)
p_b <- alpha_panel(alpha_subset, "Shannon", metric_labels[[2]],
                   paste0("Within-study subset (n = 60)\n",
                          get_alpha_annot("Shannon")),
                   1.25, 0.72)
p_c <- alpha_panel(alpha_subset, "Pielou_Evenness", metric_labels[[3]],
                   paste0("Within-study subset (n = 60)\n",
                          get_alpha_annot("Pielou_Evenness")),
                   1.25, 0.72)

# Full dataset panels are deliberately descriptive because 19/21 studies
# contain only rhizosphere samples.
p_d <- alpha_panel(alpha_all, "Observed_Features", metric_labels[[1]],
                   "All samples (descriptive; n = 376)", 0.65, 0.30)
p_e <- alpha_panel(alpha_all, "Shannon", metric_labels[[2]],
                   "All samples (descriptive; n = 376)", 0.65, 0.30)
p_f <- alpha_panel(alpha_all, "Pielou_Evenness", metric_labels[[3]],
                   "All samples (descriptive; n = 376)", 0.65, 0.30)

all_st <- permanova_summary %>%
  filter(Scope == "All samples, study-adjusted", Term == "SampleType")
sub_st <- permanova_summary %>%
  filter(Scope == "Within-study subset", Term == "SampleType")

p_g <- ggplot(
  pcoa_all$data,
  aes(PC1, PC2, colour = SampleType, shape = SampleType)
) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey80", linewidth = 0.3) +
  geom_point(size = 1.05, alpha = 0.48) +
  scale_colour_manual(values = COLORS) +
  scale_shape_manual(values = SHAPES) +
  labs(
    x = sprintf("PC1 (%.1f%%)", pcoa_all$pct[1]),
    y = sprintf("PC2 (%.1f%%)", pcoa_all$pct[2]),
    title = "All samples",
    subtitle = paste0(
      "Study-adjusted PERMANOVA\npseudo-F = ", sprintf("%.2f", all_st$F),
      ", R² = ", sprintf("%.3f", all_st$R2),
      ", P = ", fmt_p(all_st$P_value)
    ),
    colour = "Soil compartment", shape = "Soil compartment"
  ) +
  theme_fig1() +
  guides(colour = "none", shape = "none") +
  theme(legend.position = "none")

p_h <- ggplot(
  pcoa_subset$data,
  aes(PC1, PC2, colour = SampleType, shape = SampleType)
) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey80", linewidth = 0.3) +
  stat_ellipse(aes(group = SampleType), type = "t", level = 0.95,
               linewidth = 0.55, show.legend = FALSE) +
  geom_point(size = 1.35, alpha = 0.80) +
  scale_colour_manual(values = COLORS) +
  scale_shape_manual(values = SHAPES) +
  labs(
    x = sprintf("PC1 (%.1f%%)", pcoa_subset$pct[1]),
    y = sprintf("PC2 (%.1f%%)", pcoa_subset$pct[2]),
    title = "Within-study subset",
    subtitle = paste0(
      "Study-constrained PERMANOVA: pseudo-F = ", sprintf("%.2f", sub_st$F),
      ", R² = ", sprintf("%.3f", sub_st$R2),
      ", P = ", fmt_p(sub_st$P_value),
      "\nPERMDISP: S22 P = 0.032; S3 P = 0.002"
    ),
    colour = "Soil compartment", shape = "Soil compartment"
  ) +
  theme_fig1() +
  guides(
    colour = guide_legend(override.aes = list(shape = c(16, 17), alpha = 1)),
    shape = "none"
  ) +
  theme(legend.position = "right")

fig1 <- ((p_a | p_b | p_c) /
         (p_d | p_e | p_f) /
         (p_g | p_h)) +
  plot_layout(heights = c(1, 1, 1.24), guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "right")

# ---------------------------
# 7. Publication exports
# ---------------------------

width_in <- 183 / 25.4
height_in <- 224 / 25.4

grDevices::cairo_pdf(
  file.path(OUTPUT_DIR, "Fig1_complete_reanalysis.pdf"),
  width = width_in, height = height_in, family = "Arial"
)
print(fig1)
dev.off()

grDevices::svg(
  file.path(OUTPUT_DIR, "Fig1_complete_reanalysis.svg"),
  width = width_in, height = height_in, family = "Arial"
)
print(fig1)
dev.off()

ragg::agg_png(
  file.path(OUTPUT_DIR, "Fig1_complete_reanalysis.png"),
  width = width_in, height = height_in, units = "in", res = 600,
  background = "white"
)
print(fig1)
dev.off()

ragg::agg_tiff(
  file.path(OUTPUT_DIR, "Fig1_complete_reanalysis.tiff"),
  width = width_in, height = height_in, units = "in", res = 600,
  compression = "lzw", background = "white"
)
print(fig1)
dev.off()

capture.output(sessionInfo(), file.path(OUTPUT_DIR, "R_sessionInfo.txt"))

cat("\n=== Sample composition ===\n")
print(sample_composition)
cat("\n=== Alpha unadjusted audit ===\n")
print(alpha_unadjusted)
cat("\n=== Alpha study-stratified ===\n")
print(alpha_stratified)
cat("\n=== PERMANOVA summary ===\n")
print(permanova_summary)
cat("\nOutputs written to:\n", normalizePath(OUTPUT_DIR), "\n")
