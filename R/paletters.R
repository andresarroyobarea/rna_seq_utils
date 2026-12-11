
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
