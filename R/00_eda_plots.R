
# Plot gene biotypes

plot_gene_biotypes <- function(
    dds,
    biotype_col = "gene_biotype",
    palette = NULL,
    levels = NULL
) {
  if (!inherits(dds, "DESeqDataSet")) {
    cli::cli_abort("{.arg dds} must be a {.cls DESeqDataSet} object.")
  }
  
  row_df <- as.data.frame(SummarizedExperiment::rowData(dds))
  if (!biotype_col %in% colnames(row_df)) {
    cli::cli_abort(
      "Column {.val {biotype_col}} not found in {.code rowData(dds)}."
    )
  }
  
  if (is.null(levels)) {
    levels <- default_biotype_levels()
  }
  
  if (is.null(palette)) {
    palette <- default_biotype_palette()
  }
  
  missing_colors <- setdiff(levels, names(palette))
  if (length(missing_colors) > 0L) {
    cli::cli_abort(
      "{.arg palette} is missing colors for biotype level(s): {.val {missing_colors}}."
    )
  }
  
  assay_mat <- SummarizedExperiment::assay(dds, "counts")
  if (nrow(assay_mat) > 0L && all(rowSums(assay_mat == 0L) > 0L)) {
    cli::cli_inform(
      "Every gene contains a zero count; using {.code type = \"iterate\"} in {.fn DESeq2::estimateSizeFactors}."
    )
    dds <- DESeq2::estimateSizeFactors(dds, type = "iterate")
  } else {
    dds <- DESeq2::estimateSizeFactors(dds)
  }
  
  annot_tbl <- tibble::tibble(
    gene_id = rownames(dds),
    raw_biotype = as.character(row_df[[biotype_col]])
  ) %>%
    dplyr::mutate(
      biotype = dplyr::case_when(
        .data$raw_biotype == "protein_coding" ~ "Protein coding",
        .data$raw_biotype %in% c("lncRNA", "lincRNA") ~ "lncRNA",
        .data$raw_biotype %in% c("snRNA", "snoRNA", "miRNA", "scaRNA", "sRNA") ~ "Small ncRNA",
        .data$raw_biotype == "Mt_rRNA" ~ "Mt-rRNA",
        .data$raw_biotype == "Mt_tRNA" ~ "Mt-tRNA",
        stringr::str_detect(.data$raw_biotype, "pseudogene") ~ "Pseudogene",
        .data$raw_biotype == "TR_C_gene" ~ "T-cell receptor C",
        .data$raw_biotype == "TR_D_gene" ~ "T-cell receptor D",
        .data$raw_biotype == "TR_J_gene" ~ "T-cell receptor J",
        .data$raw_biotype == "TR_V_gene" ~ "T-cell receptor V",
        .data$raw_biotype %in% c("rRNA", "rRNA_pseudogene") ~ "rRNA (nuclear)",
        stringr::str_detect(.data$raw_biotype, "^(TR|IG)_.*_gene$") ~ "IG / TR genes",
        TRUE ~ "Other"
      ),
      biotype = factor(.data$biotype, levels = levels)
    )
  
  sample_levels <- stringr::str_sort(colnames(dds), numeric = TRUE)
  
  biotypes_df <- DESeq2::counts(dds, normalized = TRUE) %>%
    tibble::as_tibble(rownames = "gene_id") %>%
    tidyr::pivot_longer(
      cols = -dplyr::all_of("gene_id"),
      names_to = "sample_id",
      values_to = "count"
    ) %>%
    dplyr::left_join(annot_tbl, by = "gene_id") %>%
    dplyr::group_by(.data$sample_id, .data$biotype) %>%
    dplyr::summarise(total_count = sum(.data$count), .groups = "drop") %>%
    dplyr::mutate(sample_id = factor(.data$sample_id, levels = sample_levels))
  
  ggplot2::ggplot(
    biotypes_df,
    ggplot2::aes(
      x = .data$sample_id,
      y = .data$total_count,
      group = .data$biotype,
      color = .data$biotype
    )
  ) +
    ggplot2::geom_point() +
    ggplot2::geom_line() +
    ggplot2::scale_y_log10(breaks = 10^(0:10)) +
    ggplot2::scale_color_manual(values = palette, breaks = levels, drop = FALSE) +
    ggplot2::labs(x = "Sample ID", y = "Total normalized count", color = "Biotype") +
    cowplot::theme_cowplot() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5),
      panel.grid.major.x = ggplot2::element_line(
        linetype = "66",
        linewidth = ggplot2::rel(0.4),
        color = "gray"
      )
    )
}


# Plot library size

plot_library_size <- function(
    dds,
    fill_col = NULL,
    order_by_size = FALSE,
    palette = NULL
) {
  if (!inherits(dds, "DESeqDataSet")) {
    cli::cli_abort("{.arg dds} must be a {.cls DESeqDataSet} object.")
  }
  
  lib_sizes <- colSums(SummarizedExperiment::assay(dds, "counts"))
  sample_names <- names(lib_sizes)
  
  df <- tibble::tibble(
    sample = sample_names,
    library_size = as.numeric(lib_sizes)
  )
  
  if (!is.null(fill_col)) {
    meta_df <- as.data.frame(SummarizedExperiment::colData(dds))
    if (!fill_col %in% colnames(meta_df)) {
      cli::cli_abort("Column {.val {fill_col}} not found in {.code colData(dds)}.")
    }
    df[[fill_col]] <- meta_df[[fill_col]]
  }
  
  if (isTRUE(order_by_size)) {
    df <- dplyr::arrange(df, dplyr::desc(.data$library_size))
    df$sample <- factor(df$sample, levels = df$sample)
  } else {
    df$sample <- factor(df$sample, levels = sample_names)
  }
  
  p <- if (is.null(fill_col)) {
    ggplot2::ggplot(df, ggplot2::aes(x = .data$sample, y = .data$library_size)) +
      ggplot2::geom_col(fill = "#2B8CBEFF", width = 0.7)
  } else {
    ggplot2::ggplot(
      df,
      ggplot2::aes(
        x = .data$sample,
        y = .data$library_size,
        fill = .data[[fill_col]]
      )
    ) +
      ggplot2::geom_col(width = 0.7)
  }
  
  if (!is.null(fill_col) && !is.null(palette)) {
    p <- p + ggplot2::scale_fill_manual(values = palette)
  }
  
  p +
    ggplot2::scale_y_continuous(
      labels = scales::label_number(scale_cut = scales::cut_short_scale()),
      expand = ggplot2::expansion(mult = c(0, 0.05))
    ) +
    ggplot2::labs(
      x = NULL,
      y = "Library size (total counts)",
      fill = fill_col
    ) +
    cowplot::theme_cowplot() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1)
    )
}

# Barplot gene detection

barplot_gene_detection <- function(
    dds,
    count_thres = 0,
    fill_col = NULL,
    order_by_size = FALSE,
    palette = NULL
) {
  if (!inherits(dds, "DESeqDataSet")) {
    cli::cli_abort("{.arg dds} must be a {.cls DESeqDataSet} object.")
  }
  
  gene_detected <- colSums(SummarizedExperiment::assay(dds, "counts") > count_thres)
  sample_names <- names(gene_detected)
  
  df <- tibble::tibble(
    sample = sample_names,
    gene_detect = as.numeric(gene_detected)
  )
  
  if (!is.null(fill_col)) {
    meta_df <- as.data.frame(SummarizedExperiment::colData(dds))
    if (!fill_col %in% colnames(meta_df)) {
      cli::cli_abort("Column {.val {fill_col}} not found in {.code colData(dds)}.")
    }
    df[[fill_col]] <- meta_df[[fill_col]]
  }
  
  if (isTRUE(order_by_size)) {
    df <- dplyr::arrange(df, dplyr::desc(.data$gene_detect))
    df$sample <- factor(df$sample, levels = df$sample)
  } else {
    df$sample <- factor(df$sample, levels = sample_names)
  }
  
  p <- if (is.null(fill_col)) {
    ggplot2::ggplot(df, ggplot2::aes(x = .data$sample, y = .data$gene_detect)) +
      ggplot2::geom_col(fill = "#2B8CBEFF", width = 0.7)
  } else {
    ggplot2::ggplot(
      df,
      ggplot2::aes(
        x = .data$sample,
        y = .data$gene_detect,
        fill = .data[[fill_col]]
      )
    ) +
      ggplot2::geom_col(width = 0.7)
  }
  
  if (!is.null(fill_col) && !is.null(palette)) {
    p <- p + ggplot2::scale_fill_manual(values = palette)
  }
  
  p +
    ggplot2::scale_y_continuous(
      labels = scales::label_number(scale_cut = scales::cut_short_scale()),
      expand = ggplot2::expansion(mult = c(0, 0.1))
    ) +
    ggplot2::labs(
      x = NULL,
      y = paste0("Number of Genes (counts > ", count_thres, ")"),
      fill = fill_col
    ) +
    cowplot::theme_cowplot() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1)
    )
}

# Save grid plot
save_grid_plot_png <- function(plot_expr, filename, width = 10, height = 8, res = 300) {
  grDevices::png(
    filename = filename,
    width = width,
    height = height,
    units = "in",
    res = res,
    bg = "white"
  )
  on.exit(grDevices::dev.off(), add = TRUE)
  print(plot_expr)
  invisible(filename)
}

# Sae heatmap
save_pheatmap_png <- function(mat, filename, width = 10.5, height = 8.5, res = 300, ...) {
  grDevices::png(
    filename = filename,
    width = width,
    height = height,
    units = "in",
    res = res,
    bg = "white"
  )
  on.exit(grDevices::dev.off(), add = TRUE)
  pheatmap::pheatmap(mat = mat, ...)
  invisible(filename)
}

# Clean samples ids.
clean_sample_ids <- function(ids, pattern) {
  if (is.null(pattern) || !nzchar(pattern)) return(ids)
  sub(pattern, "", ids)
}

