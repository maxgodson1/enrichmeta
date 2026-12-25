#' Draw a Dot Plot for KEGG Enrichment Results
#'
#' Creates a dot plot to visualize KEGG enrichment results. Point position and
#' size both represent metabolite count; color represents adjusted p-value.
#'
#' @param results A data frame of KEGG enrichment results as returned by
#'   `enrichkegg()`. Must contain columns: `Description`, `Count`, `p.adjust`.
#'   A column named `GeneNumber` is accepted as a fallback for `Count`.
#' @param top Number of top pathways to display (default = 25).
#' @param title Plot title (default = "Enriched Metabolic Pathways").
#' @param low_color Color for the least significant p.adjust values
#'   (default = "#f1aea7").
#' @param high_color Color for the most significant p.adjust values
#'   (default = "#9d9ecd").
#' @param point_size_range Range of point sizes mapped to `Count`
#'   (default = c(3, 8)).
#' @param point_alpha Point transparency (default = 0.8).
#' @param base_size Base font size (default = 12).
#' @param wrap_width Characters per line for wrapping descriptions
#'   (default = 40; set to `NULL` or `0` to disable wrapping).
#' @param color_limits Range of p.adjust values for the color scale
#'   (default = c(0, 0.15)). Values outside this range are squished to the
#'   boundary colors rather than turned to `NA`; set to `NULL` to use the
#'   data range.
#' @param legend_position Legend position ("none", "left", "right", "bottom",
#'   "top"; default = "right").
#' @param show_grid Show horizontal grid lines? (default = TRUE).
#' @param x_expansion Multiplicative expansion for x-axis (default = c(0, 0.15)).
#' @param padding_right Additional right padding for points (default = 0.3).
#'
#' @return A ggplot2 object.
#'
#' @details
#' This function creates a dot plot where:
#' \itemize{
#'   \item Point position (x-axis) represents metabolite count
#'   \item Point size also represents metabolite count
#'   \item Point color indicates adjusted p-value
#'   \item Pathways are ordered by adjusted p-value
#' }
#'
#' @examples
#' \dontrun{
#' plotenrichdot(enrich_results)
#'
#' plotenrichdot(
#'   results = enrich_results,
#'   top = 15,
#'   title = "Top Metabolic Pathways",
#'   low_color = "#f1aea7",
#'   high_color = "#9d9ecd",
#'   point_size_range = c(4, 10),
#'   base_size = 14
#' )
#' }
#'
#' @importFrom ggplot2 ggplot aes geom_point labs theme_bw scale_color_gradient
#' @importFrom ggplot2 scale_size_continuous scale_x_continuous theme
#' @importFrom ggplot2 element_text element_blank element_rect element_line margin
#' @importFrom ggplot2 expansion unit
#' @importFrom stringr str_wrap
#' @importFrom scales squish
#' @export

plotenrichdot <- function(results,
                          top = 25,
                          title = "Enriched Metabolic Pathways",
                          low_color = "#f1aea7",
                          high_color = "#9d9ecd",
                          point_size_range = c(3, 8),
                          point_alpha = 0.8,
                          base_size = 12,
                          wrap_width = 40,
                          color_limits = c(0, 0.15),
                          legend_position = "right",
                          show_grid = TRUE,
                          x_expansion = c(0, 0.15),
                          padding_right = 0.3) {

  # ---- 列检查：Count 优先，GeneNumber 兜底 --------------------------------
  if (!"Count" %in% colnames(results) && "GeneNumber" %in% colnames(results)) {
    results$Count <- results$GeneNumber
  }
  required_cols <- c("Description", "Count", "p.adjust")
  missing <- setdiff(required_cols, colnames(results))
  if (length(missing) > 0) {
    stop("results is missing required column(s): ",
         paste(missing, collapse = ", "))
  }

  # ---- 按校正 p 值升序，取 top -------------------------------------------
  results <- results[order(results$p.adjust), , drop = FALSE]
  if (nrow(results) > top) results <- results[1:top, , drop = FALSE]

  # ---- 换行 & factor（最显著排在最上方）----------------------------------
  if (!is.null(wrap_width) && wrap_width > 0) {
    results$Description <- stringr::str_wrap(
      as.character(results$Description), width = wrap_width
    )
  }
  results$Description <- factor(results$Description,
                                levels = rev(unique(results$Description)))

  # ---- 颜色范围 -----------------------------------------------------------
  if (is.null(color_limits)) {
    color_limits <- range(results$p.adjust, na.rm = TRUE)
    if (diff(color_limits) == 0) {
      color_limits <- c(color_limits[1], color_limits[1] + 0.01)
    }
  }

  # ---- x 轴范围 -----------------------------------------------------------
  max_x_value <- max(results$Count, na.rm = TRUE)
  x_max_limit <- max_x_value + padding_right

  # ---- 绘图 ---------------------------------------------------------------
  p <- ggplot2::ggplot(
    results,
    ggplot2::aes(x = Count, y = Description, color = p.adjust, size = Count)
  ) +
    ggplot2::geom_point(alpha = point_alpha) +
    ggplot2::scale_color_gradient(
      name   = "p.adjust",
      low    = low_color,
      high   = high_color,
      limits = color_limits,
      breaks = seq(color_limits[1], color_limits[2], length.out = 4),
      labels = function(x) sprintf("%.2f", x),
      oob    = scales::squish
    ) +
    ggplot2::scale_size_continuous(
      name  = "Metabolite Number",
      range = point_size_range
    ) +
    ggplot2::labs(
      title = title,
      x     = "Metabolite Number",
      y     = NULL
    ) +
    ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(
        size = base_size - 2, color = "black",
        margin = ggplot2::margin(r = 10)
      ),
      axis.text.x = ggplot2::element_text(size = base_size - 2, color = "black"),
      axis.title.x = ggplot2::element_text(
        size = base_size, face = "bold",
        margin = ggplot2::margin(t = 10)
      ),
      plot.title = ggplot2::element_text(
        size = base_size + 4, face = "bold", hjust = 0.5,
        margin = ggplot2::margin(b = 15)
      ),
      legend.position = legend_position,
      legend.title = ggplot2::element_text(size = base_size - 2, face = "bold"),
      legend.text  = ggplot2::element_text(size = base_size - 3),
      panel.grid.minor = ggplot2::element_blank(),
      plot.background  = ggplot2::element_rect(fill = "white", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA)
    ) +
    ggplot2::scale_x_continuous(
      expand = ggplot2::expansion(mult = x_expansion),
      limits = c(0, x_max_limit)
    )

  # ---- 水平网格线开关 -----------------------------------------------------
  if (isTRUE(show_grid)) {
    p <- p + ggplot2::theme(
      panel.grid.major.y = ggplot2::element_line(color = "grey90")
    )
  } else {
    p <- p + ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank()
    )
  }

  return(p)
}
