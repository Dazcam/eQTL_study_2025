#--------------------------------------------------------------------------------------
#
#    General helper functions (shared across pipelines)
#
#--------------------------------------------------------------------------------------
#
# Functions: normalise_counts()  Normalise / filter a CPM matrix by one of four methods
#            get_mhc_genes()     Gene IDs overlapping the extended MHC (or any region)
#            relabel_cell_types() Pipeline -> manuscript cell type labels
#            cell_type_levels()   Cell types present, in config order (family or level layout)
#            heatmap_fill_scale() Shared single-gradient fill scale for pi1 / r heatmaps
#
# Packages:  Base R only; limma must be installed (not loaded) for
#            normalise_counts(norm_method = "quantile"); ggplot2 for heatmap_fill_scale()
#
# Used in:   tensorqtl_prep_input_files.R (normalise_counts);
#            smr_create_query.R, ctwas_run.R (get_mhc_genes);
#            16 tables and 17 figures scripts (relabel_cell_types, cell_type_levels);
#            18 data sharing R scripts (relabel_cell_types);
#            repl_sc_report.Rmd (heatmap_fill_scale)
#
#--------------------------------------------------------------------------------------

#' Apply one of four normalisation/filtering strategies to a CPM matrix.
#' Used in tensorqtl_prep_input_files.R
#'
#' @param normalised_cnts A genes x samples matrix of TMM-normalised CPM values
#'   (output of edgeR::cpm() upstream in the pipeline).
#' @param norm_method One of "bryois", "fujita", "quantile", "xue".
#' @return The filtered/transformed matrix for the chosen method.
normalise_counts <- function(normalised_cnts, norm_method, cell_type = NA) {

  if (norm_method == "bryois") {
    # Bryois: filter genes with mean CPM < 1; PMID:35915177
    mean_cpm <- rowMeans(normalised_cnts)
    low_expr_genes <- mean_cpm < 1
    if (sum(low_expr_genes) > 0) {
      message('Removed ', sum(low_expr_genes), ' genes with mean CPM < 1 for ', cell_type)
      normalised_cnts <- normalised_cnts[!low_expr_genes, , drop = FALSE]
    }
    print(normalised_cnts[1:5, 1:5])

  } else if (norm_method == "fujita") {
    # Fujita: log2(CPM + 1), filter genes with log2 CPM < 2.0 in all samples; PMID:38514782
    normalised_cnts <- log2(normalised_cnts + 1)
    low_expr_genes <- rowSums(normalised_cnts >= 2.0) == 0
    if (sum(low_expr_genes) > 0) {
      message('Removed ', sum(low_expr_genes), ' genes with log2 CPM < 2.0 in all samples for ', cell_type)
      normalised_cnts <- normalised_cnts[!low_expr_genes, , drop = FALSE]
    }
    print(normalised_cnts[1:5, 1:5])

  } else if (norm_method == "quantile") {
    # Fujita steps + quantile normalisation
    normalised_cnts <- log2(normalised_cnts + 1)
    low_expr_genes <- rowSums(normalised_cnts >= 2.0) == 0
    if (sum(low_expr_genes) > 0) {
      message('Removed ', sum(low_expr_genes), ' genes with log2 CPM < 2.0 for ', cell_type)
      normalised_cnts <- normalised_cnts[!low_expr_genes, , drop = FALSE]
    }
    normalised_cnts <- limma::normalizeQuantiles(normalised_cnts)
    print(normalised_cnts[1:5, 1:5])

  } else if (norm_method == "xue") {
    # Xue Option #11: QC (>=90% zeros), log1p, z-score (STD); PMID:36823676
    zero_prop <- rowMeans(normalised_cnts == 0)
    low_expr_genes <- zero_prop >= 0.9
    if (sum(low_expr_genes) > 0) {
      message('Removed ', sum(low_expr_genes), ' genes with >=90% zeros for ', cell_type)
      normalised_cnts <- normalised_cnts[!low_expr_genes, , drop = FALSE]
    }
    normalised_cnts <- log(normalised_cnts + 1)
    normalised_cnts <- t(scale(t(normalised_cnts)))
    print(normalised_cnts[1:5, 1:5])

  } else {
    stop("Unknown norm_method: ", norm_method)
  }

  normalised_cnts
}


## Extended MHC genes  ------------------------------------------------------------------
# Returns the unique gene IDs in gene_lookup that overlap chr:start-end. A gene counts
# if any part of it overlaps (inclusive)
get_mhc_genes <- function(gene_lookup, chr, start, end,
                          id_col = "ensembl_gene_id", chr_col = "chromosome_name",
                          start_col = "start_position", end_col = "end_position") {

  missing_cols <- setdiff(c(id_col, chr_col, start_col, end_col), names(gene_lookup))
  if (length(missing_cols) > 0) {
    stop("Gene lookup is missing column(s): ", paste(missing_cols, collapse = ", "))
  }

  gene_chr <- sub("^chr", "", as.character(gene_lookup[[chr_col]]))
  gene_st  <- as.numeric(gene_lookup[[start_col]])
  gene_en  <- as.numeric(gene_lookup[[end_col]])
  lo <- pmin(gene_st, gene_en)
  hi <- pmax(gene_st, gene_en)

  in_region <- gene_chr == sub("^chr", "", as.character(chr)) &
    hi >= as.numeric(start) & lo <= as.numeric(end)

  unique(as.character(gene_lookup[[id_col]][in_region %in% TRUE]))
}

#' Relabel pipeline cell type names with manuscript names.
#' Used in 16 tables, 17 figures and 18 data sharing scripts
#'
#' Applies each substitution in config manuscript_labels, in order, to every
#' occurrence in each string, so it works on plain cell types
#' ("Glu-UL-0" -> "Glu-A-0") and on strings that contain them
#' ("NPC-to-Glu-UL-Q4-Bin1" -> "NPC-to-Glu-A-Bin1").
#'
#' @param x Character (or factor) vector of labels.
#' @param labels Named list or vector: pipeline text -> manuscript text.
#' @return Character vector of relabelled strings (NA kept as NA).
relabel_cell_types <- function(x, labels) {
  labels <- unlist(labels)
  if (is.null(names(labels)) || any(names(labels) == "")) {
    stop("relabel_cell_types: labels must be a named list or vector")
  }
  x <- as.character(x)
  for (old in names(labels)) {
    x <- gsub(old, labels[[old]], x, fixed = TRUE)
  }
  x
}

#' Order cell types as in config cell_types.
#' Used in 16 tables and 17 figures scripts
#'
#' L2 subclusters are named "<L1>-<n>"; pseudotime bins contain "-to-".
#' layout = "family": each L1 type followed by its L2 subclusters, in config
#'   order, then pseudotime bins (as on the Fig 2 y-axis).
#' layout = "level": all L1, then all L2, then pseudotime bins, each in config
#'   order.
#'
#' @param x Cell types to order (character or factor; duplicates allowed).
#' @param cell_types Config cell_types (pipeline labels).
#' @param labels Optional named list (config manuscript_labels). When given,
#'   cell_types are relabelled first, so x can use manuscript labels.
#' @param layout "family" or "level".
#' @return Unique cell types of x in order, for use as factor levels. Stops if
#'   x holds a cell type not in cell_types.
cell_type_levels <- function(x, cell_types, labels = NULL, layout = c("family", "level")) {
  layout <- match.arg(layout)
  ref <- as.character(unlist(cell_types))
  if (!is.null(labels)) ref <- relabel_cell_types(ref, labels)

  is_pt  <- grepl("-to-", ref, fixed = TRUE)
  parent <- ifelse(is_pt, NA_character_, sub("-[0-9]+$", "", ref))
  is_l2  <- !is_pt & parent != ref & parent %in% ref
  l1 <- ref[!is_pt & !is_l2]
  l2 <- ref[is_l2]
  pt <- ref[is_pt]

  ordered <- if (layout == "level") {
    c(l1, l2, pt)
  } else {
    c(unlist(lapply(l1, function(p) c(p, l2[parent[is_l2] == p])), use.names = FALSE), pt)
  }

  x <- unique(as.character(x))
  unknown <- setdiff(x, ordered)
  if (length(unknown) > 0) {
    stop("cell_type_levels: not in config cell_types: ", paste(unknown, collapse = ", "))
  }
  ordered[ordered %in% x]
}

#--------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------


#' Single-gradient fill scale (white to red) shared by the pi1 and correlation heatmaps
#' in reports and figures, so they all read the same way. Values outside the limits are
#' shown in grey rather than clipped.
#'
#' @param name   Legend title (string or expression).
#' @param limits Numeric range of the scale; default 0 to 1.
#' @return A ggplot2 fill scale.
heatmap_fill_scale <- function(name, limits = c(0, 1)) {
  ggplot2::scale_fill_gradient(low = "white", high = "#B2182B", limits = limits,
                               na.value = "grey80", name = name)
}


#' Join each cell type's eGenes to the O'Brien 2018 bulk overlap flags and the genes
#' tested in bulk. Used by the 08 replication_bulk report and 17 bulk_egene_overlaps_fig
#' (Supp Fig 9), so the two plots are drawn from the same counts.
#'
#' @param egenes_per_celltype 08 extract_unique_egenes output (cell_type, level,
#'   phenotype_id).
#' @param overlap 08 overlap_obrien output (phenotype_id, in_gene_bulk,
#'   in_transcript_bulk).
#' @param bulk_tested_gene,bulk_tested_tx Gene IDs (no version) tested in bulk at gene
#'   and transcript level (08 bulk_tested_genes).
#' @return One row per (cell_type, eGene) with tested_gene_bulk, tested_transcript_bulk.
join_bulk_overlap <- function(egenes_per_celltype, overlap, bulk_tested_gene, bulk_tested_tx) {
  egenes_per_celltype |>
    dplyr::left_join(overlap, by = "phenotype_id") |>
    dplyr::mutate(gene_id                = sub("\\..*$", "", phenotype_id),
                  tested_gene_bulk       = gene_id %in% bulk_tested_gene,
                  tested_transcript_bulk = gene_id %in% bulk_tested_tx)
}

#' Per cell type eGene counts for the bulk overlap plots. eGenes significant in bulk
#' count as tested there.
#'
#' @param joined Output of join_bulk_overlap().
#' @return One row per cell type: n_egenes, overlap and tested counts per bulk level.
count_bulk_overlap <- function(joined) {
  joined |>
    dplyr::group_by(cell_type, level) |>
    dplyr::summarise(
      n_egenes                  = dplyr::n_distinct(phenotype_id),
      n_gene_bulk_overlap       = sum(in_gene_bulk, na.rm = TRUE),
      n_transcript_bulk_overlap = sum(in_transcript_bulk, na.rm = TRUE),
      n_gene_bulk_tested        = sum(tested_gene_bulk | in_gene_bulk %in% TRUE),
      n_transcript_bulk_tested  = sum(tested_transcript_bulk | in_transcript_bulk %in% TRUE),
      .groups = "drop")
}

#' Two-panel bulk eGene overlap figure (A gene level, B transcript level). Each bar:
#' significant in bulk (light, bottom), tested in bulk but not significant (cell type
#' colour) and not tested in bulk (grey, top); labels give the tested and significant
#' counts. Three level blocks (L1, L2, pseudotime), each in config cell_types order.
#'
#' @param counts Output of count_bulk_overlap() (pipeline cell type names).
#' @param cell_types Config cell_types (pipeline labels).
#' @param labels Optional config manuscript_labels; when given, axis labels use the
#'   manuscript names (colours are the same either way).
#' @return A cowplot figure; drawn at 8 x 10 in for Supp Fig 9.
plot_bulk_overlap <- function(counts, cell_types, labels = NULL) {
  palette <- c(
    'Glu-UL'               = '#4363d8',
    'Glu-DL'               = '#00B6EB',
    'NPC'                  = '#FF5959',
    'GABA'                 = '#3CBB75FF',
    'Endo-Peri'            = '#B200ED',
    'MG'                   = '#F58231',
    'OPC'                  = '#FDE725FF',
    'Trajectory-to-Glu-UL' = '#E91E8C')
  not_tested_fill <- "grey60"
  bar_width <- 0.9
  block_gap <- 1

  lighten_colour <- function(hex, amount = 0.55) {
    rgb_mat   <- grDevices::col2rgb(hex)
    rgb_light <- rgb_mat + (255 - rgb_mat) * amount
    grDevices::rgb(rgb_light[1, ], rgb_light[2, ], rgb_light[3, ], maxColorValue = 255)
  }

  # Colour group from pipeline names; trajectory first, as its name contains NPC
  counts <- counts |>
    dplyr::mutate(
      main_type = dplyr::case_when(
        grepl("-to-Glu-UL", cell_type, fixed = TRUE) ~ "Trajectory-to-Glu-UL",
        grepl("Glu-UL", cell_type, fixed = TRUE)     ~ "Glu-UL",
        grepl("Glu-DL", cell_type, fixed = TRUE)     ~ "Glu-DL",
        grepl("GABA", cell_type, fixed = TRUE)       ~ "GABA",
        grepl("NPC", cell_type, fixed = TRUE)        ~ "NPC",
        grepl("OPC", cell_type, fixed = TRUE)        ~ "OPC",
        grepl("MG", cell_type, fixed = TRUE)         ~ "MG",
        grepl("Endo-Peri", cell_type, fixed = TRUE)  ~ "Endo-Peri",
        TRUE ~ cell_type),
      cell_type = if (is.null(labels)) cell_type else relabel_cell_types(cell_type, labels))

  cell_order <- cell_type_levels(counts$cell_type, cell_types, labels, layout = "level")

  # x position: 1 unit between bars, plus block_gap at the L1 -> L2 and
  # L2 -> pseudotime boundaries
  block_order <- counts |>
    dplyr::distinct(cell_type, level) |>
    dplyr::mutate(cell_type = factor(cell_type, levels = cell_order),
                  level     = factor(level, levels = c("L1", "L2", "pseudotime"))) |>
    dplyr::arrange(level, cell_type) |>
    dplyr::mutate(block_change = level != dplyr::lag(level, default = dplyr::first(level)),
                  x_pos        = dplyr::row_number() + cumsum(block_change) * block_gap,
                  cell_type    = as.character(cell_type))

  counts <- counts |>
    dplyr::left_join(dplyr::select(block_order, cell_type, x_pos), by = "cell_type")

  base_theme <- ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      axis.text.y        = ggplot2::element_text(size = 10),
      axis.text.x        = ggplot2::element_text(angle = 45, hjust = 1, size = 10),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor   = ggplot2::element_blank(),
      legend.position    = "none",
      plot.title         = ggplot2::element_blank(),
      plot.margin        = ggplot2::margin(t = 18, r = 6, b = 6, l = 6))

  plot_panel <- function(overlap_col, tested_col) {
    dat <- counts |>
      dplyr::rename(overlap_n = dplyr::all_of(overlap_col), tested_n = dplyr::all_of(tested_col))
    light_fill <- lighten_colour(palette[dat$main_type])
    ggplot2::ggplot(dat, ggplot2::aes(x = x_pos)) +
      ggplot2::geom_col(ggplot2::aes(y = n_egenes), fill = not_tested_fill,
                        width = bar_width, colour = "black") +
      ggplot2::geom_col(ggplot2::aes(y = tested_n, fill = main_type),
                        width = bar_width, colour = "black") +
      ggplot2::geom_col(ggplot2::aes(y = overlap_n), fill = light_fill,
                        width = bar_width, colour = "black") +
      ggplot2::geom_text(ggplot2::aes(y = tested_n, label = tested_n),
                         vjust = -0.6, size = 2.3) +
      ggplot2::geom_text(ggplot2::aes(y = overlap_n, label = overlap_n),
                         vjust = -0.6, size = 2.3, colour = "grey20") +
      ggplot2::scale_x_continuous(breaks = block_order$x_pos, labels = block_order$cell_type) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.08))) +
      ggplot2::scale_fill_manual(values = palette) +
      base_theme +
      ggplot2::labs(x = NULL, y = "eGenes")
  }

  cowplot::plot_grid(
    plot_panel("n_gene_bulk_overlap", "n_gene_bulk_tested"),
    plot_panel("n_transcript_bulk_overlap", "n_transcript_bulk_tested"),
    labels = c("A", "B"), label_size = 20, label_x = 0, label_y = 1,
    hjust = -0.3, vjust = 1.1, ncol = 1, align = "v") +
    ggplot2::theme(plot.margin = ggplot2::margin(t = 10, r = 10, b = 10, l = 10))
}


#' Per-gene SD of normalised expression across samples, from a tensorQTL expression
#' BED (before covariates). Used to put tensorQTL slopes on the SingleBrain (Jang
#' et al. 2026) scale, per allele per SD of expression: slope / SD, slope_se / SD.
#' Used in 15 heterogeneity_test and the 20 jang_scale_test rule.
#'
#' @param bed_file tensorQTL expression BED: chr, start, end, gene ID, then samples.
#' @return Tibble: phenotype_id (version suffix removed), expr_sd.
gene_expression_sd <- function(bed_file) {
  bed <- data.table::fread(bed_file, showProgress = FALSE)
  expr <- as.matrix(bed[, -(1:4)])
  tibble::tibble(phenotype_id = sub("\\..*$", "", bed[[4]]),
                 expr_sd      = apply(expr, 1, stats::sd))
}
