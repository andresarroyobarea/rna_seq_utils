prep_gsea_export_df <- function(df) {
  out <- df %>%
    dplyr::select(-dplyr::any_of(c("DENR_category", "pathway_name"))) %>%
    dplyr::mutate(
      dplyr::across(
        dplyr::any_of(c("NES", "enrichmentScore", "pvalue", "p.adjust", "padj", "qvalue", "qvalues")),
        \(x) suppressWarnings(as.numeric(x))
      ),
      dplyr::across(
        dplyr::any_of(c("setSize", "size", "rank")),
        \(x) suppressWarnings(as.integer(round(as.numeric(x))))
      ),
      dplyr::across(
        dplyr::any_of("core_enrichment"),
        \(x) ifelse(is.na(x), NA_character_, gsub("/", ", ", as.character(x), fixed = TRUE))
      )
    )
  
  if ("differentially_enriched" %in% names(out)) {
    out <- out %>%
      dplyr::relocate(differentially_enriched, .after = dplyr::last_col())
  }
  
  out
}



export_gsea_workbooks <- function(
    gsea_grid,
    out_dir,
    padj_cut = 0.05,
    nes_cut = 0,
    styles = make_excel_styles()
) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  sheets_by_comparison <- gsea_grid %>%
    dplyr::group_split(comparison, .keep = TRUE) %>%
    rlang::set_names(purrr::map_chr(., \(df) unique(df$comparison))) %>%
    purrr::map(\(comp_df) {
      tbl_list <- purrr::map(comp_df$result_processed, prep_gsea_export_df)
      names(tbl_list) <- substr(comp_df$pathway_set, 1, 31)
      tbl_list
    })
  
  purrr::iwalk(sheets_by_comparison, \(sheets, comp_name) {
    wb <- openxlsx::createWorkbook()
    
    # --- Hoja Overview ---
    summary_tbl <- purrr::imap_dfr(sheets, \(df, sheet_name) {
      p_col <- intersect(c("padj", "p.adjust", "qvalue", "qvalues"), names(df))[1]
      has_p <- !is.na(p_col)
      
      is_hit <- if (has_p) {
        !is.na(df[[p_col]]) & df[[p_col]] < padj_cut &
          (if ("NES" %in% names(df)) abs(df$NES) >= nes_cut else TRUE)
      } else {
        rep(FALSE, nrow(df))
      }
      
      if ("differentially_enriched" %in% names(df)) {
        flag_hit <- df$differentially_enriched %in% c(TRUE, "TRUE", "Yes", "YES", "Hit", "HIT")
        if (any(!is.na(flag_hit))) {
          is_hit <- is_hit | (!is.na(flag_hit) & flag_hit)
        }
      }
      
      dir_vec <- if ("NES" %in% names(df)) {
        dplyr::case_when(
          is_hit & !is.na(df$NES) & df$NES > 0 ~ "UP",
          is_hit & !is.na(df$NES) & df$NES < 0 ~ "DOWN",
          TRUE ~ "NS"
        )
      } else {
        ifelse(is_hit, "HIT", "NS")
      }
      
      tibble::tibble(
        pathway_set = sheet_name,
        total_pathways = nrow(df),
        hits_total = sum(dir_vec %in% c("UP", "DOWN", "HIT")),
        up_regulated = sum(dir_vec == "UP"),
        down_regulated = sum(dir_vec == "DOWN"),
        nes_cutoff = nes_cut,
        padj_cutoff = padj_cut
      )
    })
    
    openxlsx::addWorksheet(wb = wb, sheetName = "Overview")
    openxlsx::writeData(wb = wb, sheet = "Overview", x = summary_tbl, headerStyle = styles$header)
    openxlsx::addStyle(
      wb = wb, sheet = "Overview", style = styles$base,
      rows = seq_len(nrow(summary_tbl)) + 1L, cols = seq_len(ncol(summary_tbl)), gridExpand = TRUE
    )
    openxlsx::addStyle(
      wb = wb, sheet = "Overview", style = styles$int,
      rows = seq_len(nrow(summary_tbl)) + 1L, cols = 2:5, gridExpand = TRUE
    )
    openxlsx::addStyle(
      wb = wb, sheet = "Overview", style = styles$num_dec2,
      rows = seq_len(nrow(summary_tbl)) + 1L, cols = 6, gridExpand = TRUE
    )
    openxlsx::addStyle(
      wb = wb, sheet = "Overview", style = styles$sci_pval,
      rows = seq_len(nrow(summary_tbl)) + 1L, cols = 7, gridExpand = TRUE
    )
    openxlsx::freezePane(wb = wb, sheet = "Overview", firstRow = TRUE)
    
    overview_widths <- purrr::imap_dbl(summary_tbl, \(col_vec, col_nm) {
      header_len <- nchar(col_nm, type = "width")
      val_chars <- as.character(col_vec)
      val_chars <- val_chars[!is.na(val_chars)]
      max_val_len <- if (length(val_chars) > 0L) {
        max(nchar(val_chars, type = "width"))
      } else {
        0
      }
      min(max(header_len, max_val_len, na.rm = TRUE) + 5, 40)
    })
    openxlsx::setColWidths(
      wb = wb,
      sheet = "Overview",
      cols = seq_len(ncol(summary_tbl)),
      widths = pmax(overview_widths, 15)
    )
    openxlsx::setRowHeights(wb = wb, sheet = "Overview", rows = 1, heights = 26)
    openxlsx::setRowHeights(wb = wb, sheet = "Overview", rows = seq_len(nrow(summary_tbl)) + 1L, heights = 22)
    
    # --- Hojas por pathway_set ---
    purrr::iwalk(sheets, \(df, sheet_name) {
      openxlsx::addWorksheet(wb = wb, sheetName = sheet_name)
      openxlsx::writeData(wb = wb, sheet = sheet_name, x = df, headerStyle = styles$header)
      
      n_rows <- nrow(df)
      n_cols <- ncol(df)
      
      if (n_rows > 0L && n_cols > 0L) {
        openxlsx::addStyle(
          wb = wb, sheet = sheet_name, style = styles$base,
          rows = 2:(n_rows + 1L), cols = 1:n_cols, gridExpand = TRUE
        )
        
        p_col <- intersect(c("padj", "p.adjust", "qvalue", "qvalues"), names(df))[1]
        hit_mask <- if (!is.na(p_col)) {
          !is.na(df[[p_col]]) & df[[p_col]] < padj_cut &
            (if ("NES" %in% names(df)) abs(df$NES) >= nes_cut else TRUE)
        } else {
          rep(FALSE, n_rows)
        }
        
        if ("differentially_enriched" %in% names(df)) {
          flag_hit <- df$differentially_enriched %in% c(TRUE, "TRUE", "Yes", "YES", "Hit", "HIT")
          if (any(!is.na(flag_hit))) {
            hit_mask <- hit_mask | (!is.na(flag_hit) & flag_hit)
          }
        }
        
        up_idx <- if ("NES" %in% names(df)) which(hit_mask & !is.na(df$NES) & df$NES > 0) else integer(0)
        down_idx <- if ("NES" %in% names(df)) which(hit_mask & !is.na(df$NES) & df$NES < 0) else integer(0)
        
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
        
        dec2_cols <- intersect(c("NES", "enrichmentScore"), names(df))
        for (col_nm in dec2_cols) {
          j <- match(col_nm, names(df))
          openxlsx::addStyle(wb = wb, sheet = sheet_name, style = styles$num_dec2, rows = 2:(n_rows + 1L), cols = j)
        }
        
        pval_cols <- intersect(c("pvalue", "p.adjust", "padj", "qvalue", "qvalues"), names(df))
        for (col_nm in pval_cols) {
          j <- match(col_nm, names(df))
          openxlsx::addStyle(wb = wb, sheet = sheet_name, style = styles$sci_pval, rows = 2:(n_rows + 1L), cols = j)
        }
        
        int_cols <- intersect(c("setSize", "size", "rank"), names(df))
        for (col_nm in int_cols) {
          j <- match(col_nm, names(df))
          openxlsx::addStyle(wb = wb, sheet = sheet_name, style = styles$int, rows = 2:(n_rows + 1L), cols = j)
        }
        
        badge_cols <- intersect(c("enrichment", "differentially_enriched"), names(df))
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
        
        core_col_j <- match("core_enrichment", names(df))
        if (!is.na(core_col_j)) {
          openxlsx::addStyle(
            wb = wb, sheet = sheet_name, style = styles$core_genes,
            rows = 2:(n_rows + 1L), cols = core_col_j
          )
        }
        
        col_widths <- purrr::imap_dbl(df, \(col_vec, col_nm) {
          if (identical(col_nm, "core_enrichment")) {
            return(45)
          }
          header_len <- nchar(col_nm, type = "width")
          val_chars <- as.character(col_vec)
          val_chars <- val_chars[!is.na(val_chars)]
          max_val_len <- if (length(val_chars) > 0L) {
            max(nchar(val_chars, type = "width"))
          } else {
            0
          }
          min(max(header_len, max_val_len, na.rm = TRUE) + 3, 45)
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
    })
    
    out_file <- file.path(out_dir, paste0("GSEA_", comp_name, ".xlsx"))
    openxlsx::saveWorkbook(wb = wb, file = out_file, overwrite = TRUE)
    cli::cli_alert_success("Saved formatted workbook for {.val {comp_name}}: {.path {out_file}}")
  })
}