
# ------------------------------------------------------------------------------
# MA PLOT
# ------------------------------------------------------------------------------

make_MA_plot <- function(
    data,
    title = NULL,
    y_limit = 3
) {
  
  
  # Reformat DESeq2 results to create a MA-plot
  data_to_plot <- data %>%
    dplyr::mutate(
      
      # Identify values outside the plotting range
      out_of_bounds = abs(log2FoldChange_shrink) > y_limit,
      
      # Cap extreme values at the plotting limits
      y_plot = pmax(
        pmin(log2FoldChange_shrink, y_limit),
        -y_limit
      )
    )
  
  
  # MA-plot  
  ggplot(
    data_to_plot,
    aes(
      x = log2(baseMean),
      y = y_plot,
      shape = out_of_bounds,
      color = DE_category
    )
  ) +
    geom_point(
      size = 3,
      alpha = 0.6
    ) +
    geom_hline(
      yintercept = 0,
      linewidth = 0.5,
      color = "black"
    ) +
    labs(
      title = title,
      x = "Log2 mean expression",
      y = "Log2 fold change"
    ) +
    scale_color_manual(
      values = c(
        "Up" = "#B31B21",
        "Down" = "#1465AC",
        "NS" = "darkgray"
      )
    ) +
    scale_shape_manual(
      values = c(
        `FALSE` = 16,
        `TRUE` = 17
      )
    ) +
    coord_cartesian(
      ylim = c(-y_limit, y_limit)
    ) +
    theme_bw(base_size = 18) +
    theme(
      legend.position = "none"
    )
}

# ------------------------------------------------------------------------------
# LFC distribution
# ------------------------------------------------------------------------------
make_LFC_plot <- function(
    data,
    title = NULL
) {
  
  ggplot(
    data, 
    aes(x = log2FoldChange_shrink)
  ) +
    
    # Histograma
    geom_histogram(
      bins = 40,
      color = "white",
      fill = "#4C78A8",
      linewidth = 0.4,
      alpha = 0.90
    ) +
    
    # Línea de la media
    geom_vline(
      xintercept = 0,
      color = "#D55E4C",
      linewidth = 1,
      linetype = "solid"
    ) +
    
    # Línea de la mediana
    geom_vline(
      xintercept = c(-1, -0.5, 0.5, 1),
      color = "#2F5D62",
      linewidth = 1,
      linetype = "dashed"
    ) +
    
    # Etiquetas
    labs(
      title = title,
      x = "log2FC",
      y = "Gene frequency (N)") +
    
    scale_x_continuous(
      breaks = seq(
        floor(min(data$log2FoldChange_shrink, na.rm = TRUE)),
        ceiling(max(data$log2FoldChange_shrink, na.rm = TRUE)),
        by = 1
      )
    ) +
    theme_bw(base_size = 18) +
    theme(
      legend.position = "none"
    )
}

# ------------------------------------------------------------------------------
# pvalue distribution
# ------------------------------------------------------------------------------

make_PVAL_plot <- function(
    data,
    title = NULL
) {
  
  ggplot(
    data, 
    aes(x = pvalue)
  ) +
    
    # Histograma
    geom_histogram(
      bins = 40,
      color = "white",
      fill = "#4C78A8",
      linewidth = 0.4,
      alpha = 0.90
    ) +
    
    # Etiquetas
    labs(
      title = title,
      x = "pvalue",
      y = "Gene frequency (N)") +
    
    # Tema profesional
    theme_bw(base_size = 22) +
    theme(
      legend.position = "none",
      plot.title = element_text(
        face = "bold",
        size = 18,
        hjust = 0.5
      ),
      axis.title = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank())
}


# ------------------------------------------------------------------------------
# Volcano plot
# ------------------------------------------------------------------------------
make_VOLCANO_plot <- function(
    data,
    title = NULL,
    x_limit = 6,
    y_limit = 10,
    lfc_threshold = 0.58,
    padj_threshold = 0.05,
    label_n = 10
) {
  
  # --------------------------------------------------
  # Prepare data
  # --------------------------------------------------
  
  # Reformat DESeq2 results to create a Volcano plot
  data_to_plot <- data %>%
    
    dplyr::filter(
      !is.na(padj),
      !is.na(log2FoldChange_shrink)
    ) %>%
    
    dplyr::mutate(
      
      # Volcano Y-axis
      neg_log10_padj = -log10(padj),
      
      # Identify values outside plotting range
      out_of_bounds = 
        abs(log2FoldChange_shrink) > x_limit |
        neg_log10_padj > y_limit,
      
      # Cap X-axis
      x_plot = pmax(
        pmin(log2FoldChange_shrink, x_limit),
        -x_limit
      ),
      
      # Cap Y-axis
      y_plot = pmin(
        neg_log10_padj,
        y_limit
      )
    )
  
  # --------------------------------------------------
  # Select genes to label
  # --------------------------------------------------
  
  labels <- data_to_plot %>%
    dplyr::filter(
      differentially_expressed == "YES",
      !is.na(padj)
    ) %>%
    dplyr::group_by(DE_category) %>%
    dplyr::slice_min(
      order_by = padj,
      n = label_n,
      with_ties = FALSE
    ) %>%
    dplyr::ungroup()
  
  
  # --------------------------------------------------
  # Volcano plot
  # --------------------------------------------------
  
  ggplot(
    data_to_plot,
    aes(
      x = x_plot,
      y = y_plot,
      color = DE_category,
      shape = out_of_bounds
    )
  ) +
    
    geom_point(
      size = 3,
      alpha = 0.6
    ) +
    
    # LFC thresholds
    geom_vline(
      xintercept = c(
        -lfc_threshold,
        lfc_threshold
      ),
      linetype = "dashed",
      linewidth = 0.5,
      color = "black"
    ) +
    
    # Adjusted p-value threshold
    geom_hline(
      yintercept = -log10(padj_threshold),
      linetype = "dashed",
      linewidth = 0.5,
      color = "black"
    ) +
    
    # Gene labels
    geom_text_repel(
      data = labels,
      aes(
        label = gene_name
      ),
      color = "black",
      size = 4,
      fontface = "bold",
      box.padding = 0.5,
      point.padding = 0.3,
      max.overlaps = Inf,
      min.segment.length = 0,
      segment.color = "black"
    ) +
    
    # Colors
    scale_color_manual(
      values = c(
        "Up" = "#B31B21",
        "Down" = "#1465AC",
        "NS" = "darkgray"
      )
    ) +
    
    # Shapes
    scale_shape_manual(
      values = c(
        `FALSE` = 16,
        `TRUE` = 17
      )
    ) +
    
    labs(
      title = title,
      x = "Log2 fold change",
      y = expression(-log[10]("adjusted p-value")),
      color = NULL,
      shape = NULL
    ) +
    
    coord_cartesian(
      xlim = c(-x_limit, x_limit),
      ylim = c(0, y_limit)
    ) +
    
    theme_bw(base_size = 22) +
    
    theme(
      legend.position = "top",
      legend.title = element_blank(),
      plot.title = element_text(
        face = "bold"
      )
    ) +
    guides(
      shape = "none",
      color = guide_legend(
        title = NULL,
        override.aes = list(shape = 16)
      )
    )
  
}   



# ------------------------------------------------------------------------------
# GSEA barplot
# ------------------------------------------------------------------------------
barplot_GSEA <- function(
    res,
    comparison,
    pathway_set,
    label_witdh = 40,
    text_size = 9,
    lineheight = 0.9,
    height_per_line = 0.35,
    min_height = 4
) {
  
  res <- res %>%
    dplyr::mutate(
      pathway_name = stringr::str_replace_all(
        pathway_name,
        "_",
        " "
      ),
      
      pathway_label = str_wrap(
        pathway_name,
        width = label_witdh
      ),
      
      n_lines = stringr::str_count(
        pathway_label,
        "\n"
      ) +1,
      
      pathway_label = forcats::fct_reorder(
        pathway_label,
        NES,
        .desc = T
      )
    )    
  
  plot_height <- max(
    min_height,
    sum(res$n_lines) * height_per_line
  )
  
  plot <- ggplot(
    res, 
    aes(
      x = pathway_label, 
      y = NES, 
      fill = NES
    )
  ) +
    
    geom_col(
      width = 0.75
    ) +
    
    coord_flip() +
    
    # GSEA colors
    scale_fill_gradient2(
      low = "#2b6cb0",
      mid = "white",
      high = "#c53030",
      midpoint = 0
    ) +
    
    theme_bw(base_size = 18) +
    
    theme(
      axis.text.y = element_text(
        size = text_size, 
        colour = "black", 
        lineheight = lineheight
      ),
      axis.text.x = element_text(
        size= 16, 
        colour = "black"
      ),
      axis.title.x = element_text(
        size=16, 
        colour = "black"
      ),
      plot.title = element_text(
        face = "bold", 
        hjust = 0.5
      ),
      legend.position = "none"
    ) +
    
    labs(
      title = paste0(comparison, ": Enriched ", pathway_set ," Pathways"),
      x = "",
      y = "Normalized Enrichment Score (NES)",
      fill = "NES"
    )
  
  attr(plot, "plot_height") <- plot_height
  
  return(plot)
}
