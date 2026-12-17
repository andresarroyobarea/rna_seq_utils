  
make_excel_styles <- function(font_family = "Calibri") {
  base_style <- openxlsx::createStyle(
    fontName = font_family,
    fontSize = 10,
    valign = "center"
  )
  
  header_style <- openxlsx::createStyle(
    fontName = font_family,
    fontSize = 10,
    textDecoration = "bold",
    fontColour = "#FFFFFF",
    fgFill = "#1F2937",
    halign = "center",
    valign = "center",
    border = "bottom",
    borderStyle = "medium",
    borderColour = "#111827",
    wrapText = TRUE
  )
  
  up_row_style <- openxlsx::createStyle(
    fontName = font_family,
    fontSize = 10,
    fgFill = "#FEF2F2",
    valign = "center"
  )
  
  up_badge_style <- openxlsx::createStyle(
    fontName = font_family,
    fontSize = 10,
    textDecoration = "bold",
    fontColour = "#991B1B",
    fgFill = "#FEE2E2",
    halign = "center",
    valign = "center"
  )
  
  down_row_style <- openxlsx::createStyle(
    fontName = font_family,
    fontSize = 10,
    fgFill = "#EFF6FF",
    valign = "center"
  )
  
  down_badge_style <- openxlsx::createStyle(
    fontName = font_family,
    fontSize = 10,
    textDecoration = "bold",
    fontColour = "#1E40AF",
    fgFill = "#DBEAFE",
    halign = "center",
    valign = "center"
  )
  
  num_dec2_style <- openxlsx::createStyle(
    fontName = font_family,
    fontSize = 10,
    numFmt = "0.00",
    halign = "right",
    valign = "center"
  )
  
  sci_pval_style <- openxlsx::createStyle(
    fontName = font_family,
    fontSize = 10,
    numFmt = "0.00E+00",
    halign = "right",
    valign = "center"
  )
  
  int_style <- openxlsx::createStyle(
    fontName = font_family,
    fontSize = 10,
    numFmt = "#,##0",
    halign = "right",
    valign = "center"
  )
  
  core_genes_style <- openxlsx::createStyle(
    fontName = font_family,
    fontSize = 9,
    valign = "center",
    wrapText = FALSE
  )
  
  list(
    base = base_style,
    header = header_style,
    up_row = up_row_style,
    up_badge = up_badge_style,
    down_row = down_row_style,
    down_badge = down_badge_style,
    num_dec2 = num_dec2_style,
    sci_pval = sci_pval_style,
    int = int_style,
    core_genes = core_genes_style
  )
}