# ------------------------------------------------------------------------------
# Prepare expression data
# ------------------------------------------------------------------------------
prepare_expression_data <- function(
    dds,
    genes,
    sample_metadata_cols = c("genotype", "clone")
) {
  
  # ---------------------------------
  # 1. Normalized counts
  # ---------------------------------
  norm_counts <- counts(
    dds,
    normalized = TRUE
  )
  
  # ---------------------------------
  # 2. Keep genes of interest
  # ---------------------------------
  genes_present <- intersect(
    genes,
    rownames(norm_counts)
  )
  
  genes_missing <- setdiff(
    genes,
    genes_present
  )
  
  if (length(genes_missing) > 0){
    warning(
      sprintf(
        "%d gene(s) were not found in the expression data: %s",
        length(genes_missing),
        paste(genes_missing, collapse = ", ")
      )
    )
    
  }
  
  if (length(genes_present) == 0) {
    stop(
      "None of the requested genes were found in the expression data."
    )
  }
  
  norm_counts <- norm_counts[
    genes_present,
    ,
    drop = FALSE
  ]
  
  # ---------------------------------
  # 3. Convert counts to tidy format
  # ---------------------------------
  expression_data <- norm_counts %>%
    as.data.frame() %>%
    tibble::rownames_to_column("ENSEMBL_ID") %>%
    pivot_longer(
      cols = -ENSEMBL_ID,
      names_to = "sample",
      values_to = "expression"
    )
  
  
  # ---------------------------------
  # 4. Extract sample metadata
  # --------------------------------
  sample_metadata <- colData(dds) %>%
    as.data.frame() %>%
    rownames_to_column("sample") %>%
    dplyr::select(
      sample,
      all_of(sample_metadata_cols)
    )
  
  # ---------------------------------
  # 4. Extract sample metadata
  # --------------------------------
  gene_metadata <- rowData(dds) %>%
    as.data.frame() %>% 
    rownames_to_column("ENSEMBL_ID") %>%
    dplyr::select(ENSEMBL_ID, gene_name) %>%
    mutate(
      gene_name = coalesce(gene_name, ENSEMBL_ID)
    )
  
  # ---------------------------------
  # 6. Add experimental condition
  # ---------------------------------
  expression_data <- expression_data %>%
    dplyr::left_join(
      sample_metadata,
      by = "sample"
    )
  
  # ---------------------------------
  # 7. Add gene name
  # ---------------------------------
  expression_data <- expression_data %>%
    dplyr::left_join(
      gene_metadata,
      by = "ENSEMBL_ID"
    )
  
  
  return(expression_data)
  
  
}


# ------------------------------------------------------------------------------
# Splits DEGs into panels
# ------------------------------------------------------------------------------

split_degs_into_panels <- function(
    degs,
    panel_size = 6
) {
  
  degs %>%
    dplyr::group_by(DE_category) %>%
    dplyr::mutate(
      panel = ceiling(dplyr::row_number() / panel_size)
    ) %>%
    dplyr::ungroup()
}



# ------------------------------------------------------------------------------
# Make expression plots
# ------------------------------------------------------------------------------
make_EXPRESSION_plot <- function(
    data,
    show_boxplot = FALSE,
    comparison = c("genotype", "TP53_KO", "WT"),
    paired = FALSE,
    paired_id = NULL,
    colors = NULL
) {
  
  
  # --------------------------------------------------
  # 1. Checks
  # --------------------------------------------------
  
  condition_col <- comparison[[1]]
  
  if (!condition_col %in% colnames(data)) {
    stop(
      "Column '", condition_col, "' not found in data."
    )
  }
  
  if (paired && is.null(paired_id)) {
    stop(
      "When paired = TRUE, you must provide 'paired_id'."
    )
  }
  
  if (paired && !paired_id %in% colnames(data)) {
    stop(
      "Column '", paired_id, "' not found in data."
    )
  }
  
  
  # --------------------------------------------------
  # 2. Prepare data to avoid zeros in plots.
  # --------------------------------------------------
  data <- data %>%
    mutate(
      expression_plot = dplyr::if_else(
        expression <= 0,
        1,
        expression
      )
    )
  
  # --------------------------------------------------
  # 3. Base plot
  # --------------------------------------------------
  
  p <- ggplot(
    data,
    aes(
      x = .data[[condition_col]], # renombrar
      y = expression_plot,
      color = .data[[condition_col]] # renombrar
    )
  ) +
    geom_jitter(
      size = 3,
      alpha = 0.8,
      position = position_jitter(width = 0.15, height = 0)
    ) 
  
  
  # --------------------------------------------------
  # 4. Paired lines
  # --------------------------------------------------
  
  if (paired) {
    
    p <- p +
      geom_line(
        aes(
          group = .data[[paired_id]]
        ),
        color = "grey50",
        linewidth = 0.7,
        alpha = 0.7
      )
  }
  
  # --------------------------------------------------
  # 5. Boxplot
  # --------------------------------------------------
  
  if (show_boxplot) {
    
    p <- p +
      geom_boxplot(
        width = 0.5,
        outlier.shape = NA,
        alpha = 0
      )
  }
  
  # --------------------------------------------------
  # 6. Colors
  # --------------------------------------------------
  
  if (!is.null(colors)) {
    
    p <- p +
      scale_color_manual(
        values = colors
      )
  }
  
  p + 
    facet_wrap(
      ~gene_name,
      scales = "free_y",
      ncol = 3
    ) +
    scale_y_log10() +
    labs(
      x = NULL,
      y = "Normalized counts (log10)"
    ) +
    theme_bw(base_size = 22) +
    theme(
      legend.position = "none",
      strip.background = element_rect(
        fill = "white",
        colour = "black"
      ),
      strip.text = element_text(
        face = "bold"
      )
    )
}


# ------------------------------------------------------------------------------
# Make expression panels
# ------------------------------------------------------------------------------

make_EXPRESSION_panels <- function(
    expression_data,
    degs,
    comparison,
    show_boxplot = FALSE,
    paired = FALSE,
    paired_id = NULL,
    colors = NULL
) {
  
  # ---------------------------------
  # 1. Generate one plot per panel
  # ---------------------------------
  
  plots <- degs %>%
    dplyr::group_by(DE_category, panel) %>%
    dplyr::group_split() %>%
    purrr::map(
      function(panel_genes) {
        
        plot_data <- expression_data %>%
          dplyr::filter(
            ENSEMBL_ID %in% panel_genes$ENSEMBL_ID
          )
        
        make_EXPRESSION_plot(
          data = plot_data,
          show_boxplot = show_boxplot,
          comparison = comparison,
          paired = paired,
          paired_id = paired_id,
          colors = colors
        )
      }
    )
  
  plot_names <- degs %>%
    dplyr::distinct(DE_category, panel) %>%
    dplyr::mutate(
      name = paste0(
        DE_category,
        "_panel_",
        panel
      )
    ) %>%
    dplyr::pull(name)
  
  names(plots) <- plot_names
  
  return(plots)
  
}


# ------------------------------------------------------------------------------
# Make expression - Overall
# ------------------------------------------------------------------------------
make_all_EXPRESSION_panels <- function(
    dds,
    de_results,
    comparisons,
    n = 10,
    panel_size = 6,
    sample_metadata_cols = "genotype",
    show_boxplot = TRUE,
    paired = FALSE,
    paired_id = NULL,
    colors = NULL
) {
  
  purrr::imap(
    comparisons,
    function(comparison, comparison_name) {
      
      # ---------------------------------
      # 1. Extract DEGs to plot
      # ---------------------------------
      degs <- select_top_degs(
        de_results[[comparison_name]],
        n = n
      )
      
      # ---------------------------------
      # 2. Create panels
      # ---------------------------------
      degs <- split_degs_into_panels(
        degs,
        panel_size = panel_size
      )
      
      # ---------------------------------
      # 3. Prepare expression data
      # ---------------------------------
      expression_data <- prepare_expression_data(
        dds = dds,
        genes = degs$ENSEMBL_ID,
        sample_metadata_cols = sample_metadata_cols
      )
      
      # ---------------------------------
      # 4. Filter conditions of interest
      # ---------------------------------
      expression_data <- filter_expression_comparison(
        expression_data,
        comparison = comparison
      )
      
      # ---------------------------------
      # 5. Generate plots
      # ---------------------------------
      make_EXPRESSION_panels(
        expression_data = expression_data,
        degs = degs,
        comparison = comparison,
        show_boxplot = show_boxplot,
        paired = paired,
        paired_id = paired_id,
        colors = colors
      )
    }
  )
}

