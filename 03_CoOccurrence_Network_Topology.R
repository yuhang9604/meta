# ==============================================================================
# Script Name: 03_CoOccurrence_Network_Topology.R
# Description: Comprehensive pipeline for constructing co-occurrence networks 
#              using the SparCC algorithm, evaluating topological module 
#              structures, and identifying keystone taxa via Zi-Pi metrics.
# Required inputs: feature-table.tsv, taxonomy.tsv, metadata_perfect_match.txt
# ==============================================================================

suppressPackageStartupMessages({
  library(igraph)
  library(SpiecEasi) 
  library(ggplot2)
  library(reshape2)
  library(dplyr)
  library(ggrepel)
})

set.seed(20260512)

# ------------------------------------------------------------------------------
# Part 1: I/O Configurations & Data Loading Functions
# ------------------------------------------------------------------------------
feature_path  <- "feature-table.tsv"
metadata_path <- "metadata_perfect_match.txt"
taxonomy_path <- "taxonomy.tsv"
output_dir    <- "Network_Topology_Outputs"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

clean_taxon_label <- function(values) {
  values <- trimws(as.character(values))
  values <- sub("^[a-z]__", "", values)
  values <- gsub("_", " ", values)
  values[values == "" | is.na(values)] <- "Unclassified"
  values[grepl("unclassified|uncultured|unknown", values, ignore.case = TRUE)] <- "Unclassified"
  return(values)
}

read_feature_table <- function(path) {
  feature_table <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, comment.char = "")
  feature_id <- trimws(feature_table[[1]])
  count_table <- feature_table[, -1, drop = FALSE]
  rownames(count_table) <- feature_id
  count_table[] <- lapply(count_table, function(column) as.numeric(as.character(column)))
  count_matrix <- as.matrix(count_table)
  storage.mode(count_matrix) <- "numeric"
  count_matrix[is.na(count_matrix)] <- 0
  return(count_matrix)
}

read_taxonomy_table <- function(path) {
  taxonomy <- read.delim(path, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE, comment.char = "")
  all_cols <- colnames(taxonomy)
  
  clean_df <- data.frame(feature_id = rownames(taxonomy), phylum = "Unclassified", genus = "Unclassified", stringsAsFactors = FALSE)
  taxon_col <- all_cols[grepl("taxon", all_cols, ignore.case = TRUE)][1]
  
  if (!is.na(taxon_col)) {
    taxon_list <- strsplit(as.character(taxonomy[[taxon_col]]), ";|\\,")
    clean_df$phylum <- sapply(taxon_list, function(x) {
      p_match <- x[grepl("p__", x, ignore.case = TRUE)]
      if(length(p_match) > 0) return(p_match[1]) else if(length(x) >= 2) return(x[2]) else return("Unclassified")
    })
    clean_df$genus <- sapply(taxon_list, function(x) {
      g_match <- x[grepl("g__", x, ignore.case = TRUE)]
      if(length(g_match) > 0) return(g_match[1]) else if(length(x) >= 6) return(x[6]) else return("Unclassified")
    })
  } else {
    phylum_col <- all_cols[grepl("phylum|^p__", all_cols, ignore.case = TRUE)][1]
    genus_col  <- all_cols[grepl("genus|^g__", all_cols, ignore.case = TRUE)][1]
    if (!is.na(phylum_col)) clean_df$phylum <- taxonomy[[phylum_col]]
    if (!is.na(genus_col))  clean_df$genus  <- taxonomy[[genus_col]]
  }
  
  clean_df$phylum <- clean_taxon_label(clean_df$phylum)
  clean_df$genus  <- clean_taxon_label(clean_df$genus)
  return(clean_df)
}

# ------------------------------------------------------------------------------
# Part 2: Network Layout & Algorithmic Engines
# ------------------------------------------------------------------------------
rescale_layout <- function(layout_matrix) {
  if (!is.matrix(layout_matrix)) layout_matrix <- matrix(layout_matrix, ncol = 2)
  centered <- sweep(layout_matrix, 2, colMeans(layout_matrix), FUN = "-")
  scale_value <- max(abs(centered))
  if (!is.finite(scale_value) || scale_value == 0) return(matrix(0, nrow(centered), ncol(centered)))
  return(centered / scale_value)
}

build_module_layout <- function(graph_object, memberships) {
  vertex_names <- V(graph_object)$name
  module_list <- split(vertex_names, memberships)
  module_sizes <- vapply(module_list, length, numeric(1))
  module_list <- module_list[order(module_sizes, decreasing = TRUE)]
  module_sizes <- module_sizes[order(module_sizes, decreasing = TRUE)]
  
  module_count <- length(module_list)
  centers <- if (module_count == 1) matrix(c(0, 0), ncol = 2) else {
    angles <- seq(0, 2 * pi, length.out = module_count + 1)[-1]
    orbit_radius <- max(4, sqrt(sum(module_sizes)) * 1.2)
    cbind(cos(angles) * orbit_radius, sin(angles) * orbit_radius)
  }
  
  layout_matrix <- matrix(0, nrow = vcount(graph_object), ncol = 2, dimnames = list(vertex_names, c("x", "y")))
  for (index in seq_along(module_list)) {
    members <- module_list[[index]]
    local_layout <- if (length(members) == 1) matrix(c(0, 0), ncol = 2) else if (length(members) == 2) matrix(c(-1, 0, 1, 0), ncol = 2, byrow = TRUE) else layout_in_circle(induced_subgraph(graph_object, vids = members), order = members)
    local_layout <- rescale_layout(local_layout) * max(1.8, sqrt(length(members)) * 1.25)
    layout_matrix[members, ] <- sweep(local_layout, 2, centers[index, ], FUN = "+")
  }
  return(layout_matrix)
}

select_labels <- function(graph_object, max_labels = 8) {
  vertex_table <- data.frame(name = V(graph_object)$name, genus = V(graph_object)$genus, degree = degree(graph_object), betweenness = betweenness(graph_object, weights = NA), stringsAsFactors = FALSE)
  vertex_table <- vertex_table[order(vertex_table$degree, vertex_table$betweenness, decreasing = TRUE), ]
  vertex_table <- vertex_table[vertex_table$genus != "Unclassified", ]
  if (nrow(vertex_table) == 0) return(character(0))
  return(head(vertex_table[!duplicated(vertex_table$genus), ]$name, max_labels))
}

choose_edge_mask <- function(correlation_matrix, p_matrix, sample_size) {
  upper_mask <- upper.tri(correlation_matrix)
  adjusted_values <- p.adjust(p_matrix[upper_mask], method = "BH")
  adjusted_matrix <- matrix(1, nrow(correlation_matrix), ncol(correlation_matrix), dimnames = dimnames(correlation_matrix))
  adjusted_matrix[upper_mask] <- adjusted_values
  adjusted_matrix[lower.tri(adjusted_matrix)] <- t(adjusted_matrix)[lower.tri(adjusted_matrix)]
  
  candidate_rules <- list(
    list(rho = 0.25, p_values = adjusted_matrix, p_cutoff = 0.05, label = "BH<0.05, SparCC |r|>=0.25"),
    list(rho = 0.20, p_values = adjusted_matrix, p_cutoff = 0.05, label = "BH<0.05, SparCC |r|>=0.20"),
    list(rho = 0.15, p_values = adjusted_matrix, p_cutoff = 0.05, label = "BH<0.05, SparCC |r|>=0.15"),
    list(rho = 0.10, p_values = p_matrix,         p_cutoff = 0.05, label = "raw p<0.05, SparCC |r|>=0.10")
  )
  
  for (rule in candidate_rules) {
    mask <- abs(correlation_matrix) >= rule$rho & rule$p_values < rule$p_cutoff
    mask[lower.tri(mask, diag = TRUE)] <- FALSE
    if (sum(mask) >= 12) return(list(mask = mask, rule = rule$label, adjusted_matrix = adjusted_matrix))
  }
  
  # Adaptive fallback for maintaining topological structural integrity
  fallback_threshold <- as.numeric(stats::quantile(abs(correlation_matrix[upper_mask]), 0.95, na.rm = TRUE))
  fallback_mask <- abs(correlation_matrix) >= fallback_threshold
  fallback_mask[lower.tri(fallback_mask, diag = TRUE)] <- FALSE
  return(list(mask = fallback_mask, rule = paste0("top 5% SparCC edges, |r|>=", format(round(fallback_threshold, 2), nsmall = 2)), adjusted_matrix = adjusted_matrix))
}

# ------------------------------------------------------------------------------
# Part 3: Core Co-Occurrence & Topological Roles (Zi-Pi) Computation
# ------------------------------------------------------------------------------
calculate_zipi <- function(g) {
  if (vcount(g) < 5) return(NULL)
  modules <- as.numeric(V(g)$module)
  if (length(unique(modules)) <= 1 || any(is.na(modules))) return(NULL)
  
  deg <- degree(g)
  nodes <- V(g)$name
  zi <- numeric(length(nodes)); pi <- numeric(length(nodes))
  
  for (i in seq_along(nodes)) {
    m_i <- modules[i]
    nodes_in_m <- which(modules == m_i)
    if (length(nodes_in_m) <= 1) { zi[i] <- 0 } else {
      sub_g <- induced_subgraph(g, nodes_in_m)
      all_ki <- degree(sub_g)
      k_i_sub <- degree(sub_g, v = nodes[i])
      zi[i] <- (k_i_sub - mean(all_ki)) / ifelse(sd(all_ki) == 0, 1, sd(all_ki))
    }
    if (deg[i] == 0) { pi[i] <- 0 } else {
      k_im_vals <- sapply(unique(modules), function(m) sum(neighbors(g, nodes[i]) %in% V(g)[modules == m]))
      pi[i] <- 1 - sum((k_im_vals / deg[i])^2)
    }
  }
  
  res <- data.frame(ID = nodes, Phylum = V(g)$phylum, Genus = V(g)$genus, Zi = zi, Pi = pi, Role = "Peripherals", stringsAsFactors = FALSE)
  res$Role[res$Zi > 2.5 & res$Pi <= 0.62] <- "Module hubs"
  res$Role[res$Zi <= 2.5 & res$Pi > 0.62] <- "Connectors"
  res$Role[res$Zi > 2.5 & res$Pi > 0.62] <- "Network hubs"
  return(res)
}

build_group_network <- function(count_matrix, taxonomy_table, sample_ids, group_name) {
  sample_ids <- intersect(sample_ids, colnames(count_matrix))
  matched_sample_n <- length(sample_ids)
  
  if (length(sample_ids) < 6) return(list(ok = FALSE, group = group_name, reason = "Insufficient samples (<6)"))
  
  group_counts <- count_matrix[, sample_ids, drop = FALSE]
  group_counts <- group_counts[rowSums(group_counts) > 0, colSums(group_counts) > 0, drop = FALSE]
  
  relative_abundance <- sweep(group_counts, 2, colSums(group_counts), FUN = "/")
  relative_abundance[is.na(relative_abundance)] <- 0
  
  prevalence_cutoff <- max(2, ceiling(0.08 * ncol(relative_abundance)))
  keep_features <- rowSums(relative_abundance > 0) >= prevalence_cutoff & rowMeans(relative_abundance) >= 1e-05
  
  if (sum(keep_features) < 40) keep_features <- rowSums(relative_abundance > 0) >= 2 & rowMeans(relative_abundance) >= 1e-06
  filtered_matrix <- relative_abundance[keep_features, , drop = FALSE]
  if (nrow(filtered_matrix) > 260) filtered_matrix <- filtered_matrix[order(rowMeans(filtered_matrix), decreasing = TRUE)[1:260], , drop = FALSE]
  
  if (nrow(filtered_matrix) < 8) return(list(ok = FALSE, group = group_name, reason = "Insufficient taxa after filtering"))
  
  # SparCC Computation
  sparcc_out <- SpiecEasi::sparcc(t(filtered_matrix))
  correlation_matrix <- sparcc_out$Cor
  taxa_names <- rownames(filtered_matrix)
  rownames(correlation_matrix) <- colnames(correlation_matrix) <- taxa_names
  diag(correlation_matrix) <- 0
  
  z_scores <- correlation_matrix * sqrt((ncol(filtered_matrix) - 2) / (1 - correlation_matrix^2 + 1e-12))
  p_matrix <- 2 * (1 - pnorm(abs(z_scores)))
  diag(p_matrix) <- 0
  
  edge_selection <- choose_edge_mask(correlation_matrix, p_matrix, ncol(filtered_matrix))
  selected_mask <- edge_selection$mask
  adjacency_matrix <- correlation_matrix
  adjacency_matrix[!selected_mask & !t(selected_mask)] <- 0
  diag(adjacency_matrix) <- 0
  
  graph_object <- graph_from_adjacency_matrix(adjacency_matrix, mode = "undirected", weighted = TRUE, diag = FALSE)
  graph_object <- delete_vertices(graph_object, degree(graph_object) == 0)
  
  if (vcount(graph_object) < 5 || ecount(graph_object) < 5) return(list(ok = FALSE, group = group_name, reason = "Network structure too sparse"))
  
  taxonomy_match <- taxonomy_table[match(V(graph_object)$name, taxonomy_table$feature_id), ]
  V(graph_object)$phylum <- taxonomy_match$phylum
  V(graph_object)$genus <- taxonomy_match$genus
  E(graph_object)$sign <- ifelse(E(graph_object)$weight > 0, "Positive", "Negative")
  
  community <- cluster_louvain(graph_object, weights = abs(E(graph_object)$weight))
  V(graph_object)$module <- as.numeric(membership(community))
  V(graph_object)$degree <- degree(graph_object)
  
  layout_matrix <- build_module_layout(graph_object, membership(community))
  label_vertices <- select_labels(graph_object, max_labels = 8)
  V(graph_object)$highlight <- V(graph_object)$name %in% label_vertices
  
  summary_table <- data.frame(
    group = group_name, matched_sample_n = matched_sample_n, sample_n = ncol(filtered_matrix), 
    taxa_retained = nrow(filtered_matrix), node_n = vcount(graph_object), edge_n = ecount(graph_object), 
    positive_ratio = round(mean(E(graph_object)$sign == "Positive"), 4), negative_ratio = round(mean(E(graph_object)$sign == "Negative"), 4), 
    modularity = round(modularity(community), 4), rule = edge_selection$rule, stringsAsFactors = FALSE
  )
  
  return(list(ok = TRUE, group = group_name, graph = graph_object, layout = layout_matrix, summary = summary_table, labels = label_vertices))
}

# ------------------------------------------------------------------------------
# Part 4: Visualization Modules (Network & Scatter Plots)
# ------------------------------------------------------------------------------
collect_phyla <- function(network_results) {
  phyla <- unique(unlist(lapply(network_results, function(result) if (isTRUE(result$ok)) V(result$graph)$phylum else character(0))))
  base_palette <- c(Acidobacteriota = "#9FD3F2", Actinobacteriota = "#2C7FB8", Bacteroidota = "#B8E186", Chloroflexi = "#33A02C", Firmicutes = "#E31A1C", Gemmatimonadota = "#F4A3A8", Nitrospirota = "#FDB863", Planctomycetota = "#F39C12", Proteobacteria = "#C7B0D9", Verrucomicrobiota = "#6A3D9A", Myxococcota = "#66C2A5", Cyanobacteria = "#A6CEE3", Unclassified = "#BDBDBD")
  missing_phyla <- setdiff(sort(phyla), names(base_palette))
  if (length(missing_phyla) > 0) base_palette <- c(base_palette, setNames(grDevices::hcl.colors(length(missing_phyla), "Set 3"), missing_phyla))
  return(base_palette[sort(unique(c(phyla, "Unclassified")))])
}

draw_network_panel <- function(network_result, phylum_colors) {
  if (!isTRUE(network_result$ok)) {
    plot.new()
    plot.window(xlim = c(-5, 5), ylim = c(-5, 5), asp = 1)
    title(main = network_result$group, line = -1, font.main = 2, col.main = "grey40")
    text(0, 1.2, "Network Unavailable", cex = 1.1, col = "#E31A1C", font = 2)
    text(0, -0.8, network_result$reason, cex = 0.85, col = "grey40")
    box(col = "grey80", lty = "dashed") 
    return(invisible(NULL))
  }
  
  graph_object <- network_result$graph
  coords <- network_result$layout
  labels <- network_result$labels
  
  x_range <- range(coords[, 1]); y_range <- range(coords[, 2])
  x_padding <- diff(x_range) * 0.20 + 2; y_padding <- diff(y_range) * 0.22 + 2
  
  plot(NA, xlim = c(x_range[1] - x_padding, x_range[2] + x_padding), ylim = c(y_range[1] - y_padding, y_range[2] + y_padding), axes = FALSE, xlab = "", ylab = "", asp = 1)
  
  edge_ends <- ends(graph_object, E(graph_object), names = TRUE)
  edge_colors <- ifelse(E(graph_object)$sign == "Positive", "#C8F5CF", "#F5C7CF")
  segments(x0 = coords[edge_ends[, 1], 1], y0 = coords[edge_ends[, 1], 2], x1 = coords[edge_ends[, 2], 1], y1 = coords[edge_ends[, 2], 2], col = grDevices::adjustcolor(edge_colors, alpha.f = 0.18), lwd = 0.2 + 1.2 * abs(E(graph_object)$weight))
  
  points(coords[, 1], coords[, 2], pch = 21, bg = phylum_colors[V(graph_object)$phylum], col = ifelse(V(graph_object)$highlight, "#1ED8E8", grDevices::adjustcolor("white", 0.85)), lwd = ifelse(V(graph_object)$highlight, 2.1, 0.5), cex = 0.5 + (V(graph_object)$degree / max(V(graph_object)$degree)) * 0.8)
  
  if (length(labels) > 0) {
    label_coords <- coords[labels, , drop = FALSE]
    radial_vector <- label_coords / pmax(sqrt(rowSums(label_coords^2)), 1e-6)
    offsets <- radial_vector * 1.1
    text(x = label_coords[, 1] + offsets[, 1], y = label_coords[, 2] + offsets[, 2], labels = V(graph_object)$genus[match(labels, V(graph_object)$name)], cex = 0.78, col = "#8A4F00", font = 2)
  }
  
  summary_row <- network_result$summary[1, ]
  title(main = network_result$group, line = -1, font.main = 2)
  usr <- par("usr")
  text(usr[1] + 0.3, usr[4] - 0.4, paste0("Nodes=", summary_row$node_n, " Edges=", summary_row$edge_n, "\nModularity=", format(summary_row$modularity, nsmall = 2)), adj = c(0, 1), cex = 0.88)
  text(usr[2] - 0.3, usr[4] - 0.4, paste0("Positive ", format(100 * summary_row$positive_ratio, digits = 3), "%\nNegative ", format(100 * summary_row$negative_ratio, digits = 3), "%"), adj = c(1, 1), cex = 0.88)
}

# ------------------------------------------------------------------------------
# Part 5: Execution Flow
# ------------------------------------------------------------------------------
cat("Step 1: Loading aligned datasets...\n")
feature_matrix <- read_feature_table(feature_path)
metadata_table <- read.delim(metadata_path, check.names = FALSE, stringsAsFactors = FALSE)
taxonomy_table <- read_taxonomy_table(taxonomy_path)

id_col <- colnames(metadata_table)[1]
sample_id_vec <- as.character(metadata_table[[id_col]])

group_definitions <- list(
  Continuous_cropping = sample_id_vec[grepl("Continuous", metadata_table[["Planting methods"]], ignore.case = TRUE)],
  Monocrop            = sample_id_vec[grepl("Mono", metadata_table[["Planting methods"]], ignore.case = TRUE)],
  Group_PGPR          = sample_id_vec[grepl("PGPR", metadata_table[["Exogenous substance"]], ignore.case = TRUE)],
  Group_Compound      = sample_id_vec[grepl("Compound", metadata_table[["Exogenous substance"]], ignore.case = TRUE)],
  Group_Fertilizer    = sample_id_vec[grepl("Fertilizer", metadata_table[["Exogenous substance"]], ignore.case = TRUE)],
  Group_None          = sample_id_vec[grepl("None", metadata_table[["Exogenous substance"]], ignore.case = TRUE)],
  Stress_Stress       = sample_id_vec[grepl("Stress", metadata_table[["Stress"]], ignore.case = TRUE)],
  Stress_CK           = sample_id_vec[grepl("CK", metadata_table[["Stress"]], ignore.case = TRUE)]
)

cat("Step 2: Constructing co-occurrence networks via SparCC...\n")
network_results <- lapply(names(group_definitions), function(group_name) {
  build_group_network(feature_matrix, taxonomy_table, group_definitions[[group_name]], group_name)
})
names(network_results) <- names(group_definitions)

summary_table <- do.call(rbind, lapply(network_results, function(res) if (isTRUE(res$ok)) res$summary else NULL))
write.csv(summary_table, file.path(output_dir, "Network_Topological_Summary.csv"), row.names = FALSE)

phylum_colors <- collect_phyla(network_results)

cat("Step 3: Rendering and exporting combined 9-panel network layouts...\n")
pdf(file.path(output_dir, "Combined_Networks_Panel.pdf"), width = 13.00, height = 12.00, useDingbats = FALSE)
layout(matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9), nrow = 3, byrow = TRUE))
par(mar = c(0.5, 0.5, 2.2, 0.5), oma = c(0, 0, 0, 0), xpd = NA)
for (group_name in names(network_results)) draw_network_panel(network_results[[group_name]], phylum_colors)
plot.new()
legend("center", legend = names(phylum_colors), pt.bg = unname(phylum_colors), pch = 21, pt.cex = 1.6, ncol = 2, bty = "n", title = "Phylum")
dev.off()

cat("Step 4: Evaluating keystone taxa via Zi-Pi metrics...\n")
all_zipi_list <- list()
for (group_name in names(network_results)) {
  res <- network_results[[group_name]]
  if (isTRUE(res$ok)) {
    zp <- calculate_zipi(res$graph)
    if (!is.null(zp)) {
      zp$Group <- group_name
      all_zipi_list[[group_name]] <- zp
    }
  }
}

if (length(all_zipi_list) > 0) {
  df_zipi <- do.call(rbind, all_zipi_list)
  write.csv(df_zipi, file.path(output_dir, "ZiPi_Keystone_Taxa_Results.csv"), row.names = FALSE)
  
  df_valid_taxa <- df_zipi[!is.na(df_zipi$Genus) & df_zipi$Genus != "Unclassified", ]
  df_labels <- df_valid_taxa %>% group_by(Group) %>% slice_max(order_by = (Zi + Pi), n = 5, with_ties = FALSE) %>% ungroup()
  
  p_zipi <- ggplot(df_zipi, aes(x = Pi, y = Zi, color = Role)) +
    geom_point(alpha = 0.55, size = 1.5) +
    geom_hline(yintercept = 2.5, linetype = "dashed", color = "grey40", size = 0.6) +
    geom_vline(xintercept = 0.62, linetype = "dashed", color = "grey40", size = 0.6) +
    geom_text_repel(data = df_labels, aes(label = Genus), size = 2.8, fontface = "bold.italic", color = "grey10", max.overlaps = 12, box.padding = 0.45, point.padding = 0.25, segment.color = "grey50", segment.size = 0.35) +
    scale_color_manual(values = c("Peripherals" = "#C0C0C0", "Connectors" = "#E31A1C", "Module hubs" = "#1F78B4", "Network hubs" = "#FF7F00")) +
    facet_wrap(~ Group, nrow = 2) +
    labs(x = "Participation Coefficient (Pi)", y = "Within-module Degree (Zi)", title = "Topological Roles of ASVs (Keystone Taxa Highlighted)") +
    theme_bw() + 
    theme(strip.background = element_rect(fill = "#F5F5F5"), panel.grid = element_blank(), text = element_text(size = 11, face = "bold"))
  
  ggsave(file.path(output_dir, "ZiPi_Facets_Plot.pdf"), p_zipi, width = 12, height = 7.5)
}

cat("Execution completed successfully. Network graphs and Zi-Pi metrics exported.\n")
