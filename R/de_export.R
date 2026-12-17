prep_de_export_df <- function(df) {
  df %>%
    dplyr::select(-dplyr::any_of(c("gene_name", "DE_category"))) %>%
    dplyr::mutate(
      dplyr::across(
        dplyr::any_of(c("baseMean", "log2FoldChange", "log2FoldChange_shrink", "lfcSE", "stat")),
        \(x) suppressWarnings(as.numeric(x))
      ),
      dplyr::across(
        dplyr::any_of(c("pvalue", "padj")),
        \(x) suppressWarnings(as.numeric(x))
      )
    ) %>%
    dplyr::relocate(dplyr::any_of("differentially_expressed"), .after = dplyr::last_col())
}
  
  
export_de_workbooks <- function(
    de_res_processed,
    out_dir,
    padj_cut = 0.05,
    lfc_cut = 1,
    styles = make_excel_styles()
) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  purrr::iwalk(de_res_processed, \(raw_df, contrast_name) {
    df <- prep_de_export_df(raw_df)
    wb <- openxlsx::createWorkbook()
    
    p_col <- intersect(c("padj", "pvalue"), names(df))[1]
    lfc_col <- intersect(c("log2FoldChange_shrink", "log2FoldChange"), names(df))[1]
    sym_col <- intersect(c("gene_symbol", "gene_id"), names(df))[1]
    
    is_hit <- if ("differentially_expressed" %in% names(df)) {
      df$differentially_expressed %in% c("YES", "Yes", "TRUE", TRUE)
    } else if (!is.na(p_col) && !is.na(lfc_col)) {
      !is.na(df[[p_col]]) & df[[p_col]] < padj_cut & abs(df[[lfc_col]]) >= lfc_cut
    } else {
      rep(FALSE, nrow(df))
    }
    
    dir_source <- if ("regulation" %in% names(df)) {
      tolower(as.character(df$regulation))
    } else if (!is.na(lfc_col)) {
      dplyr::case_when(
        !is.na(df[[lfc_col]]) & df[[lfc_col]] > 0 ~ "up",
        !is.na(df[[lfc_col]]) & df[[lfc_col]] < 0 ~ "down",
        TRUE ~ "ns"
      )
    } else {
      rep("ns", nrow(df))
    }
    
    up_idx <- which(is_hit & dir_source == "up")
    down_idx <- which(is_hit & dir_source == "down")
    
    top_up <- if (length(up_idx) > 0L && !is.na(sym_col)) {
      paste(utils::head(stats::na.omit(df[[sym_col]][up_idx]), 5), collapse = ", ")
    } else {
      ""
    }
    
    top_down <- if (length(down_idx) > 0L && !is.na(sym_col)) {
      paste(utils::head(stats::na.omit(df[[sym_col]][down_idx]), 5), collapse = ", ")
    } else {
      ""
    }
    
    # --- 1. Hoja Overview ---
    summary_tbl <- tibble::tibble(
      contrast = contrast_name,
      total_genes = nrow(df),
      significant_hits = length(up_idx) + length(down_idx),
      up_regulated = length(up_idx),
      down_regulated = length(down_idx),
      lfc_cutoff = lfc_cut,
      padj_cutoff = padj_cut,
      top_up_genes = top_up,
      top_down_genes = top_down
    )
    
    openxlsx::addWorksheet(wb = wb, sheetName = "Overview")
    openxlsx::writeData(wb = wb, sheet = "Overview", x = summary_tbl, headerStyle = styles$header)
    openxlsx::addStyle(
      wb = wb, sheet = "Overview", style = styles$base,
      rows = 2L, cols = seq_len(ncol(summary_tbl)), gridExpand = TRUE
    )
    openxlsx::addStyle(
      wb = wb, sheet = "Overview", style = styles$int,
      rows = 2L, cols = 2:5, gridExpand = TRUE
    )
    openxlsx::addStyle(
      wb = wb, sheet = "Overview", style = styles$num_dec2,
      rows = 2L, cols = 6, gridExpand = TRUE
    )
    openxlsx::addStyle(
      wb = wb, sheet = "Overview", style = styles$sci_pval,
      rows = 2L, cols = 7, gridExpand = TRUE
    )
    openxlsx::freezePane(wb = wb, sheet = "Overview", firstRow = TRUE)
    
    overview_widths <- purrr::imap_dbl(summary_tbl, \(col_vec, col_nm) {
      h_len <- nchar(col_nm, type = "width")
      v_chr <- stats::na.omit(as.character(col_vec))
      v_len <- if (length(v_chr) > 0L) max(nchar(v_chr, type = "width")) else 0
      min(max(h_len, v_len, na.rm = TRUE) + 5, 45)
    })
    openxlsx::setColWidths(
      wb = wb,
      sheet = "Overview",
      cols = seq_len(ncol(summary_tbl)),
      widths = pmax(overview_widths, 15)
    )
    openxlsx::setRowHeights(wb = wb, sheet = "Overview", rows = 1:2, heights = c(26, 22))
    
    # --- 2. Hoja única de resultados DE ---
    sheet_name <- substr(contrast_name, 1, 31)
    openxlsx::addWorksheet(wb = wb, sheetName = sheet_name)
    openxlsx::writeData(wb = wb, sheet = sheet_name, x = df, headerStyle = styles$header)
    
    n_rows <- nrow(df)
    n_cols <- ncol(df)
    
    if (n_rows > 0L && n_cols > 0L) {
      openxlsx::addStyle(
        wb = wb, sheet = sheet_name, style = styles$base,
        rows = 2:(n_rows + 1L), cols = 1:n_cols, gridExpand = TRUE
      )
      
      if (length(up_idx) > 0L) {
        openxlsx::addStyle(
          wb = wb, sheet = sheet_name, style = styles$up_row,
          rows = up_idx + 1L, cols = 1:n_cols, gridExpand = TRUE
        )
      }
      if (length(down_idx) > 0L) {
        openxlsx::addStyle(
          wb = wb, sheet = sheet_name, style = styles$down_row,
          rows = down_idx + 1L, cols = 1:n_cols, gridExpand = TRUE
        )
      }
      
      dec2_cols <- intersect(
        c("baseMean", "log2FoldChange", "log2FoldChange_shrink", "lfcSE", "stat"),
        names(df)
      )
      for (col_nm in dec2_cols) {
        j <- match(col_nm, names(df))
        openxlsx::addStyle(wb = wb, sheet = sheet_name, style = styles$num_dec2, rows = 2:(n_rows + 1L), cols = j)
      }
      
      pval_cols <- intersect(c("pvalue", "padj"), names(df))
      for (col_nm in pval_cols) {
        j <- match(col_nm, names(df))
        openxlsx::addStyle(wb = wb, sheet = sheet_name, style = styles$sci_pval, rows = 2:(n_rows + 1L), cols = j)
      }
      
      badge_cols <- intersect(c("regulation", "differentially_expressed"), names(df))
      if (length(up_idx) > 0L && length(badge_cols) > 0L) {
        for (col_nm in badge_cols) {
          j <- match(col_nm, names(df))
          openxlsx::addStyle(wb = wb, sheet = sheet_name, style = styles$up_badge, rows = up_idx + 1L, cols = j)
        }
      }
      if (length(down_idx) > 0L && length(badge_cols) > 0L) {
        for (col_nm in badge_cols) {
          j <- match(col_nm, names(df))
          openxlsx::addStyle(wb = wb, sheet = sheet_name, style = styles$down_badge, rows = down_idx + 1L, cols = j)
        }
      }
      
      col_widths <- purrr::imap_dbl(df, \(col_vec, col_nm) {
        h_len <- nchar(col_nm, type = "width")
        v_chr <- stats::na.omit(as.character(col_vec))
        v_len <- if (length(v_chr) > 0L) max(nchar(v_chr, type = "width")) else 0
        min(max(h_len, v_len, na.rm = TRUE) + 3, 35)
      })
      
      openxlsx::setColWidths(
        wb = wb,
        sheet = sheet_name,
        cols = seq_len(n_cols),
        widths = col_widths
      )
      openxlsx::setRowHeights(wb = wb, sheet = sheet_name, rows = 1, heights = 26)
      openxlsx::setRowHeights(wb = wb, sheet = sheet_name, rows = 2:(n_rows + 1L), heights = 22)
    }
    
    openxlsx::freezePane(wb = wb, sheet = sheet_name, firstRow = TRUE)
    openxlsx::addFilter(wb = wb, sheet = sheet_name, rows = 1, cols = 1:n_cols)
    
    out_file <- file.path(out_dir, paste0("DE_", contrast_name, ".xlsx"))
    openxlsx::saveWorkbook(wb = wb, file = out_file, overwrite = TRUE)
    cli::cli_alert_success("Saved formatted DE workbook for {.val {contrast_name}}: {.path {out_file}}")
  })
}