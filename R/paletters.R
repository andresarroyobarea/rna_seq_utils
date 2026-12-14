# Helper to extract paletters
get_cfg_palette <- function(cfg, col_name, levels = NULL) {
  if (is.null(col_name) || is.null(cfg$plots$palettes)) {
    return(NULL)
  }
  
  pal_raw <- cfg$plots$palettes[[col_name]]
  if (is.null(pal_raw) || length(pal_raw) == 0L) {
    return(NULL)
  }
  
  pal <- unlist(pal_raw, use.names = TRUE)
  
  if (!is.null(levels)) {
    missing_lvls <- setdiff(as.character(levels), names(pal))
    if (length(missing_lvls) > 0L) {
      cli::cli_warn(
        "Palette for {.val {col_name}} is missing levels {.val {missing_lvls}}; falling back to defaults."
      )
      return(NULL)
    }
    pal <- pal[as.character(levels)]
  }
  
  pal
}

# Helper genérico para resolver paletas desde cfg o generar una por defecto
resolve_discrete_palette <- function(cfg, col_name, levels_vec) {
  if (is.null(levels_vec) || length(levels_vec) == 0L) return(NULL)
  levels_vec <- unique(as.character(levels_vec))
  
  pal <- NULL
  if (!is.null(col_name) && nzchar(col_name) && exists("get_cfg_palette", mode = "function")) {
    pal <- tryCatch(
      get_cfg_palette(cfg, col_name = col_name, levels = levels_vec),
      error = function(e) NULL
    )
  }
  
  if (!is.null(pal)) {
    if (!is.null(names(pal))) {
      matched <- pal[intersect(names(pal), levels_vec)]
      missing_lvls <- setdiff(levels_vec, names(matched))
      if (length(missing_lvls) > 0L) {
        extra <- grDevices::hcl.colors(length(missing_lvls), palette = "Dynamic")
        names(extra) <- missing_lvls
        matched <- c(matched, extra)
      }
      return(matched[levels_vec])
    } else if (length(pal) >= length(levels_vec)) {
      out <- pal[seq_along(levels_vec)]
      names(out) <- levels_vec
      return(out)
    }
  }
  
  n_lvls <- length(levels_vec)
  out <- if (n_lvls <= 8L) {
    RColorBrewer::brewer.pal(max(3L, n_lvls), "Set2")[seq_len(n_lvls)]
  } else {
    grDevices::hcl.colors(n_lvls, palette = "Dynamic")
  }
  names(out) <- levels_vec
  out
}


default_biotype_levels <- function() {
  c(
    # Señal principal
    "Protein coding",
    "lncRNA",
    "Small ncRNA",
    # Repertorio inmune
    "T-cell receptor V",
    "T-cell receptor J",
    "T-cell receptor D",
    "T-cell receptor C",
    "IG / TR genes",
    # Artefactos y mitocondrial
    "Pseudogene",
    "Mt-tRNA",
    "Mt-rRNA",
    "rRNA (nuclear)",
    # Resto
    "Other"
  )
}

default_biotype_palette <- function() {
  c(
    # 1. Señal principal
    "Protein coding"    = "#0073C2FF",
    "lncRNA"            = "#6BAED6FF",
    "Small ncRNA"       = "#8C6BB1FF",
    # 2. Repertorio inmune
    "T-cell receptor V" = "#1B7837FF",
    "T-cell receptor J" = "#2B8CBEFF",
    "T-cell receptor D" = "#41AB5DFF",
    "T-cell receptor C" = "#78C679FF",
    "IG / TR genes"     = "#253494FF",
    # 3. Artefactos y Mitocondrial
    "Pseudogene"        = "#8C510AFF",
    "Mt-tRNA"           = "#E6AB02FF",
    "Mt-rRNA"           = "#D95F02FF",
    "rRNA (nuclear)"    = "#E41A1CFF",
    # 4. Resto
    "Other"             = "#737373FF"
  )
}
