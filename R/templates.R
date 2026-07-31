.vp_template_specs <- function() {
  list(
    nc_direct = list(
      display = "NC direct",
      family = "direct_label",
      status = "stable",
      purpose = "Show both effect direction and significance while keeping labels close to selected genes.",
      palette_id = "berry_navy",
      palette_role = "high_contrast_direction",
      palette_note = "A cool navy and berry pair for direct coloured labels.",
      platform_safe = TRUE,
      palette = c(Down = "#3B6FB6", NS = "#C8CDD5", Up = "#C43C68"),
      point_style = "bubble",
      label_style = "direct",
      point_size = 1.15,
      point_alpha = 0.62,
      label_size = 2.95,
      description = "Significance-sized points with colored direct labels",
      encoding = "x=log2 fold change; y=-log10(p); colour=direction; point area=significance",
      unsuitable = "Avoid when point area could be misread as a third biological measurement."
    ),
    classic_straight = list(
      display = "Classic straight",
      family = "leader_label",
      status = "stable",
      purpose = "Provide a neutral default when gene identity matters more than colored label text.",
      palette_id = "sky_coral",
      palette_role = "balanced_general",
      palette_note = "A bright but restrained sky and coral default.",
      platform_safe = TRUE,
      palette = c(Down = "#2F91C7", NS = "#CCD2D8", Up = "#E66B50"),
      point_style = "fixed",
      label_style = "straight",
      point_size = 1.05,
      point_alpha = 0.62,
      label_size = 2.85,
      description = "Fixed points with dark labels and straight leaders",
      encoding = "x=log2 fold change; y=-log10(p); colour=direction; leaders=gene identity",
      unsuitable = "Use fewer labels or numbered_key when straight leaders cross repeatedly."
    ),
    npg_halo = list(
      display = "NPG halo",
      family = "halo_label",
      status = "stable",
      purpose = "Keep colored gene names readable over a dense point cloud without opaque label boxes.",
      palette_id = "npg_bright",
      palette_role = "journal_bright",
      palette_note = "An NPG-inspired cyan and vermilion pair for halo text.",
      platform_safe = TRUE,
      palette = c(Down = "#4DBBD5", NS = "#C5CBD0", Up = "#E64B35"),
      label_palette = c(Down = "#087B95", NS = "#475467", Up = "#B83A28"),
      point_style = "soft_fill",
      label_style = "halo",
      point_size = 1.25,
      point_alpha = 0.68,
      label_size = 2.9,
      description = "NPG-inspired filled points with true text halos",
      encoding = "x=log2 fold change; y=-log10(p); fill=direction; halo text=gene identity",
      unsuitable = "Avoid on non-white backgrounds unless the halo colour is adapted."
    ),
    nejm_curve = list(
      display = "NEJM curve",
      family = "leader_label",
      status = "stable",
      purpose = "Separate nearby gene names with restrained curved leaders and a muted journal palette.",
      palette_id = "nejm_muted",
      palette_role = "journal_muted",
      palette_note = "A deep clinical blue and brick pair with a warm neutral cloud.",
      platform_safe = TRUE,
      palette = c(Down = "#0072B5", NS = "#C7C2BD", Up = "#BC3C29"),
      point_style = "fixed",
      label_style = "curve",
      point_size = 1.05,
      point_alpha = 0.58,
      label_size = 2.85,
      description = "Muted journal colors with curved soft leaders",
      encoding = "x=log2 fold change; y=-log10(p); colour=direction; curved leaders=gene identity",
      unsuitable = "Avoid when many leaders must cross the centre of the volcano."
    ),
    jama_box = list(
      display = "JAMA box",
      family = "boxed_label",
      status = "stable",
      purpose = "Emphasize a small set of named findings with softly tinted callout labels.",
      palette_id = "jama_print",
      palette_role = "print_muted",
      palette_note = "Low-chroma slate teal and burgundy designed for boxed callouts.",
      platform_safe = TRUE,
      palette = c(Down = "#5A7D87", NS = "#C9C5BF", Up = "#B24A4A"),
      label_fill = c(Down = "#E4F0F2", NS = "#F0EFEC", Up = "#F5E7E5"),
      point_style = "fixed",
      label_style = "box",
      point_size = 1.05,
      point_alpha = 0.6,
      label_size = 2.75,
      description = "Soft signal boxes with one dark label color",
      encoding = "x=log2 fold change; y=-log10(p); colour=direction; tinted box=selected finding",
      unsuitable = "Use only for a short priority list; boxes dominate when labels are numerous."
    ),
    okabe_safe = list(
      display = "Okabe-Ito safe",
      family = "redundant_encoding",
      status = "stable",
      purpose = "Reinforce opposing directions with both colour and shape for color-vision accessibility.",
      palette_id = "okabe_ito",
      palette_role = "colourblind_redundant",
      palette_note = "Okabe-Ito blue and vermilion reinforced by point shape.",
      platform_safe = TRUE,
      palette = c(Down = "#0072B2", NS = "#B8B8B8", Up = "#D55E00"),
      point_style = "shape",
      label_style = "straight",
      point_size = 1.15,
      point_alpha = 0.7,
      label_size = 2.85,
      description = "Okabe-Ito colors reinforced by point shapes",
      encoding = "x=log2 fold change; y=-log10(p); colour+shape=direction; leaders=gene identity",
      unsuitable = "Avoid when output size is too small for triangle orientation to remain legible."
    ),
    top_flag = list(
      display = "Top flag",
      family = "flag_label",
      status = "stable",
      purpose = "Lift selected gene names above diamond marks with short non-crossing stems.",
      palette_id = "violet_amber",
      palette_role = "decorative_focus",
      palette_note = "A violet and amber pair reserved for the flag-style template.",
      platform_safe = TRUE,
      palette = c(Down = "#6A51A3", NS = "#D1CADC", Up = "#E19A2D"),
      label_palette = c(Down = "#6A51A3", NS = "#625B70", Up = "#9A6100"),
      point_style = "diamond",
      label_style = "top_flag",
      point_size = 1.08,
      point_alpha = 0.64,
      label_size = 2.65,
      description = "Diamond signals with locally raised flag labels",
      encoding = "x=log2 fold change; y=-log10(p); diamond colour=direction; vertical flag=gene identity",
      unsuitable = "Use numbered_key when more than roughly ten selected genes need labels."
    ),
    numbered_key = list(
      display = "Numbered key",
      family = "indexed_label",
      status = "stable",
      purpose = "Identify many selected genes using separated numeric callouts and a compact key.",
      palette_id = "teal_rust",
      palette_role = "indexed_highlight",
      palette_note = "A dark teal and rust pair that remains legible around numbered markers.",
      platform_safe = TRUE,
      palette = c(Down = "#15848D", NS = "#D4D8DC", Up = "#C76B29"),
      point_style = "open",
      label_style = "numbered",
      point_size = 1.02,
      point_alpha = 0.6,
      label_size = 2.45,
      description = "Separated numbered callouts with a dedicated gene key below",
      encoding = "x=log2 fold change; y=-log10(p); colour=direction; short leader links number to point and key",
      unsuitable = "Avoid when the figure caption region is unavailable or gene order must not imply rank."
    ),
    threshold_quartet = list(
      display = "Threshold quartet",
      family = "threshold_evidence",
      status = "stable",
      purpose = "Separate genes that pass neither, only the fold-change, only the p-value, or both thresholds.",
      palette_id = "tol_evidence",
      palette_role = "threshold_evidence",
      palette_note = "Four low-confusion colours ordered from neither to both thresholds.",
      platform_safe = TRUE,
      palette = c(
        "Neither" = "#CFD3D7",
        "FC only" = "#D5A43B",
        "P only" = "#3D98A6",
        "Both" = "#7253A3"
      ),
      point_style = "threshold4",
      label_style = "gate",
      point_size = 1.02,
      point_alpha = 0.66,
      label_size = 2.8,
      description = "Four threshold-evidence classes with square selected hits",
      encoding = "x=log2 fold change; y=-log10(p); colour=which thresholds pass; square=selected gene",
      unsuitable = "Use a direction template when the main question is simply which genes are up or down."
    ),
    priority_star = list(
      display = "Priority star",
      family = "priority_highlight",
      status = "stable",
      purpose = "Make a short user-selected or automatically ranked priority set visible above the differential-expression cloud.",
      palette_id = "slate_gold",
      palette_role = "priority_highlight",
      palette_note = "A quiet slate and gold pair that leaves visual priority to selected stars.",
      platform_safe = TRUE,
      palette = c(Down = "#3C6E8F", NS = "#D2D5D8", Up = "#D59A3A"),
      point_style = "priority",
      label_style = "priority",
      point_size = 1,
      point_alpha = 0.58,
      label_size = 2.8,
      description = "Muted direction colours with star-shaped selected genes",
      encoding = "x=log2 fold change; y=-log10(p); colour=direction; star=selected priority gene",
      unsuitable = "Use numbered_key when more than roughly eight priority genes must be identified."
    )
  )
}

#' List available volcanoplus templates
#'
#' @return A data frame with stable template IDs, families, purposes, and visual
#'   characteristics.
#' @export
vp_templates <- function() {
  specs <- .vp_template_specs()
  data.frame(
    template = names(specs),
    display = vapply(specs, `[[`, character(1), "display"),
    family = vapply(specs, `[[`, character(1), "family"),
    status = vapply(specs, `[[`, character(1), "status"),
    palette_id = vapply(specs, `[[`, character(1), "palette_id"),
    palette_role = vapply(specs, `[[`, character(1), "palette_role"),
    point_style = vapply(specs, `[[`, character(1), "point_style"),
    label_style = vapply(specs, `[[`, character(1), "label_style"),
    purpose = vapply(specs, `[[`, character(1), "purpose"),
    description = vapply(specs, `[[`, character(1), "description"),
    encoding = vapply(specs, `[[`, character(1), "encoding"),
    unsuitable = vapply(specs, `[[`, character(1), "unsuitable"),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}

#' List template palettes
#'
#' @return A data frame with one row per template and regulation class,
#'   including palette purpose, relative luminance, and platform-safety
#'   metadata.
#' @export
vp_palettes <- function() {
  specs <- .vp_template_specs()
  rows <- lapply(names(specs), function(template_id) {
    spec <- specs[[template_id]]
    palette <- spec$palette
    data.frame(
      template = template_id,
      palette_id = spec$palette_id,
      palette_role = spec$palette_role,
      palette_note = spec$palette_note,
      class = names(palette),
      colour = unname(palette),
      relative_luminance = .vp_relative_luminance(unname(palette)),
      platform_safe = spec$platform_safe,
      stringsAsFactors = FALSE
    )
  })
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

.vp_relative_luminance <- function(colour) {
  rgb <- t(grDevices::col2rgb(colour)) / 255
  linear <- ifelse(
    rgb <= 0.04045,
    rgb / 12.92,
    ((rgb + 0.055) / 1.055)^2.4
  )
  drop(linear %*% c(0.2126, 0.7152, 0.0722))
}
