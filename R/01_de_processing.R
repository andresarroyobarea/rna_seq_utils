
# ------------------------------------------------------------------------------
# DESEQ2 results processing
# ------------------------------------------------------------------------------

process_DE_results <- function(
    res,
    res_shrink,
    gene_metadata,
    lfc_threshold = 0.58,
    padj_threshold = 0.05
) {
  
  # DESeq2 results
  res_df <- res %>%
    as.data.frame() %>%
    tibble::rownames_to_column("ENSEMBL_ID") %>%
    dplyr::mutate(
      differentially_expressed = dplyr::if_else(
        abs(log2FoldChange) > lfc_threshold &
          padj < padj_threshold,
        "YES",
        "NO"
      ),
      
      regulation = dplyr::case_when(
        log2FoldChange > 0 ~ "Up",
        log2FoldChange < 0 ~ "Down",
        TRUE ~ NA_character_
      ),
      
      DE_category = case_when(
        differentially_expressed == "YES" & regulation == "Up" ~ "Up",
        differentially_expressed == "YES" & regulation == "Down" ~ "Down",
        TRUE ~ "NS"
      ))
  
  # Shrunken LFC
  res_shrink_df <- res_shrink %>%
    as.data.frame() %>%
    tibble::rownames_to_column("ENSEMBL_ID") %>%
    dplyr::select(
      ENSEMBL_ID,
      log2FoldChange_shrink = log2FoldChange
    )
  
  # Gene metadata
  gene_metadata_df <- gene_metadata %>%
    tibble::rownames_to_column("ENSEMBL_ID") %>%
    dplyr::select(
      ENSEMBL_ID,
      gene_name,
      Chr
    ) %>%
    # Add ensembl id in features without gene name
    dplyr::mutate(
      gene_name = case_when(
        is.na(gene_name) ~ ENSEMBL_ID,
        TRUE ~ gene_name
      )
    )
  
  # Combine
  res_df %>%
    dplyr::left_join(
      gene_metadata_df,
      by = "ENSEMBL_ID"
    ) %>%
    dplyr::left_join(
      res_shrink_df,
      by = "ENSEMBL_ID"
    ) %>%
    dplyr::relocate(
      gene_name,
      .after = ENSEMBL_ID
    ) %>%
    dplyr::relocate(
      log2FoldChange_shrink,
      .after = log2FoldChange
    ) %>%
    dplyr::arrange(
      dplyr::desc(differentially_expressed),
      dplyr::desc(abs(log2FoldChange))
    )
}


# ------------------------------------------------------------------------------
# Select Top DEGs.
# ------------------------------------------------------------------------------

select_top_degs <- function(
    data,
    n = 10
) {
  
  data %>% 
    dplyr::filter(
      differentially_expressed == "YES"
    ) %>%
    dplyr::group_by(DE_category) %>%
    dplyr::slice_min(
      padj,
      n = n,
      with_ties = FALSE
    ) %>% 
    dplyr::ungroup() %>%
    dplyr::select(
      ENSEMBL_ID,
      DE_category,
      padj
    )
}

# ------------------------------------------------------------------------------
# Filter expression comparison
# ------------------------------------------------------------------------------

filter_expression_comparison <- function(
    data,
    comparison = c("genotype", "TP53_KO", "WT")
) {
  
  # ---------------------------------
  # 1. Extract comparison information
  # ---------------------------------
  condition_col <- comparison[[1]]
  
  group_1 <- comparison[[2]]
  group_2 <- comparison[[3]]
  
  requested_conditions <- c(
    group_1,
    group_2
  )
  
  # ---------------------------------
  # 2. Check that the column exists
  # ---------------------------------
  
  if (!condition_col %in% names(data)) {
    stop(
      sprintf(
        "Column '%s' was not found in the data.",
        condition_col
      )
    )
  }
  
  # ---------------------------------
  # 3. Check that conditions exist
  # ---------------------------------
  available_conditions <- unique(
    data[[condition_col]]
  )
  
  missing_conditions <- setdiff(
    requested_conditions,
    available_conditions
  )
  
  if (length(missing_conditions) > 0) {
    stop(
      sprintf(
        "The following condition(s) were not found in '%s: %s",
        condition_col,
        paste(missing_conditions, collapse = ", ")
      )
    )
  }
  
  # ---------------------------------
  # 4. Filter comparison
  # ---------------------------------
  
  data_filtered <- data %>%
    dplyr::filter(
      .data[[condition_col]] %in% requested_conditions
    ) %>%
    dplyr::mutate(
      "{condition_col}" := factor(
        .data[[condition_col]],
        levels = requested_conditions
      )
    )
  
  return(data_filtered)
}
