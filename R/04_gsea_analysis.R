
# ------------------------------------------------------------------------------
# Prepare GSEA ranking data
# ------------------------------------------------------------------------------

make_gsea_rankings <- function(
    de_res_list,
    OrgDb = org.Hs.eg.db,
    gene_type = "ENSEMBL",
    gene_type_col = "ENSEMBL_ID",
    rank_col = "stat"
) {
  
  lapply(de_res_list, function(res) {
    
    # --------------------------------------------------
    # 1. Extract columns
    # --------------------------------------------------
    df <- res %>%
      dplyr::select(
        GENE_TYPE = .data[[gene_type_col]], 
        RANK = .data[[rank_col]]
      ) %>% 
      dplyr::filter(
        !is.na(GENE_TYPE),
        !is.na(RANK),
        is.finite(RANK)
      )
    
    # --------------------------------------------------
    # 2. Gene mapping
    # --------------------------------------------------
    gene_map <- clusterProfiler::bitr(
      df$GENE_TYPE,
      fromType = gene_type,
      toType = "ENTREZID",
      OrgDb = OrgDb
    )
    
    colnames(gene_map)[1] <- "GENE_TYPE"
    
    # --------------------------------------------------
    # 3. Combine mapping
    # --------------------------------------------------
    df <- df %>%
      dplyr::left_join(
        gene_map,
        by = "GENE_TYPE"
      )
    
    # --------------------------------------------------
    # 4. Solve duplicated ENTREDID
    # --------------------------------------------------
    df <- df %>%
      dplyr::filter(!is.na(ENTREZID)) %>%
      dplyr::group_by(ENTREZID) %>%
      dplyr::slice_max(
        order_by = abs(RANK),
        n = 1,
        with_ties = FALSE
      ) %>%
      dplyr::ungroup()
    
    # --------------------------------------------------
    # 5. Create an ordered named numeric vector
    # --------------------------------------------------
    df <- df %>%
      dplyr::select(ENTREZID, RANK) %>%
      dplyr::arrange(desc(RANK)) %>%
      deframe()
  }
  )
}

# ------------------------------------------------------------------------------
# RUN GSEA
# ------------------------------------------------------------------------------
run_gsea <- function(
    rank, 
    pathway_set,
    min_gs_size = 15,
    max_gs_size = 500,
    pvalue_cutoff = 1,
    p_adjust_method = "BH",
    seed = TRUE
) {
  
  GSEA(
    geneList = rank,
    minGSSize = min_gs_size,
    maxGSSize = max_gs_size,
    pvalueCutoff = pvalue_cutoff,
    pAdjustMethod = p_adjust_method,
    TERM2GENE = pathway_set,
    by = "fgsea",
    seed = seed
  )
}

# ------------------------------------------------------------------------------
# PROCESS GSEA OUTPUT
# ------------------------------------------------------------------------------

process_GSEA_results <- function(
    gsea_grid,
    comparison,
    pathway_set,
    OrgDb = org.Hs.eg.db,
    nes_threshold = 1,
    padj_threshold = 0.25,
    set_gene_symbol = TRUE
) {
  
  res <- gsea_grid %>%
    dplyr::filter(
      .data$comparison == .env$comparison,
      .data$pathway_set == .env$pathway_set
    )
  
  if (nrow(res) != 1) {
    stop(
      "Expected exactly one GSEA result for: ",
      contrast, " / ", pathway_set,
      ". Found ", nrow(res), "."
    )
  }
  
  res <- res %>%
    dplyr::pull(result) %>%
    purrr::pluck(1)
  
  # Turn Key Type to GENE SYMBOL.
  if (set_gene_symbol) {
    res <- setReadable(
      x = res,
      OrgDb = OrgDb,
      keyType = "ENTREZID"
    )
  }
  
  # Process GSEA result
  res_processed <- res %>%
    as.data.frame() %>%
    dplyr::mutate(
      
      pathway_name = stringr::str_remove(
        ID,
        paste0("^", pathway_set, "_")
      ),
      
      differentially_enriched = dplyr::if_else(
        abs(NES) > nes_threshold &
          p.adjust < padj_threshold,
        "YES",
        "NO"
      ),
      
      enrichment = dplyr::case_when(
        NES > 0 ~ "Positive",
        NES < 0 ~ "Negative",
        TRUE ~ NA_character_
      ),
      
      DENR_category = case_when(
        differentially_enriched == "YES" & enrichment == "Positive" ~ "Positive",
        differentially_enriched == "YES" & enrichment == "Negative" ~ "Negative",
        TRUE ~ "NS"
      )) %>%
    dplyr::arrange(
      dplyr::desc(differentially_enriched),
      dplyr::desc(abs(NES))
    )
  
  
  if (all(res_processed$ID == res_processed$Description)) {
    res_processed <- res_processed %>% dplyr::select(-Description)
  }
  
  return(res_processed)
}

# ------------------------------------------------------------------------------
# SELECT TOP PATHWAYS TO PLOT
# ------------------------------------------------------------------------------

select_top_pathways <- function(
    res,  
    n = 15
) {
  
  top_pathways <- res %>%
    filter(differentially_enriched == "YES") %>% 
    dplyr::group_by(DENR_category) %>%
    dplyr::slice_max(
      abs(NES),
      n = n,
      with_ties = FALSE
    ) %>% 
    dplyr::ungroup() %>%
    dplyr::arrange(
      NES
    )
  
  return(top_pathways)
  
}




# ------------------------------------------------------------------------------
# Export GSEA tables
# ------------------------------------------------------------------------------
export_GSEA_results <- function(
    gsea_grid,
    comparison,
    output_dir = "."
    
) {
  
  # -------------------------
  # Filter GRID by comparison
  # -------------------------
  res <- gsea_grid %>% 
    filter(
      .data$comparison == .env$comparison
    )
  
  if (nrow(res) == 0) {
    stop(
      "No GSEA results found for comparison: ",
      comparison
    )
  }
  
  # -------------------------
  # Create workbook
  # -------------------------
  wb <- createWorkbook()
  
  # -----------------------------------------------------------
  # Add one sheet per pathway set
  # -----------------------------------------------------------
  for (path in unique(res$pathway_set)) {
    
    sheet_data <- res %>%
      dplyr::filter(
        .data$pathway_set == path
      ) %>%
      dplyr::pull(result_processed) %>%
      purrr::pluck(1) %>%
      dplyr::select(
        -pathway_name,
        -DENR_category
      )
    
    openxlsx::addWorksheet(
      wb, 
      sheetName = path
    )
    
    openxlsx::writeData(
      wb,
      sheet = path,
      x = sheet_data
    )
  }
  
  # -----------------------------------------------------------
  # Save workbook
  # -----------------------------------------------------------
  file_path <- file.path(
    output_dir,
    paste0(
      "GSEA_",
      comparison,
      "_",
      Sys.Date(),
      ".xlsx"
    )
  )
  
  saveWorkbook(
    wb,
    file = file_path,
    overwrite = TRUE
  )
  
  return(file_path)
}


