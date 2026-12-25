#' Draw a Bar Plot for KEGG Enrichment Results
#'
#' Creates a horizontal bar plot to visualize KEGG enrichment results. Bars
#' represent metabolite counts and are colored by adjusted p-value.
#'
#' @param results A data frame of KEGG enrichment results as returned by
#'   `enrichkegg()`. Must contain columns: `Description`, `Count`, `p.adjust`.
#'   A column named `GeneNumber` is accepted as a fallback for `Count`.
#' @param top Number of top enriched pathways to display (default = 25).
#' @param title Plot title (default = "The Most Enriched KEGG Terms").
#' @param low_color Color for the least significant p.adjust values
#'   (default = "#f1aea7").
#' @param high_color Color for the most significant p.adjust values
#'   (default = "#9d9ecd").
#' @param bar_width Width of the bars (default = 0.8).
#' @param base_size Base font size for the plot (default = 12).
#' @param wrap_width Characters per line for wrapping pathway descriptions
#'   (default = 40; set to `NULL` or `0` to disable wrapping).
#' @param show_ratio Logical, whether to display the metabolite count on each
#'   bar (default = TRUE).
#' @param color_limits Range of p.adjust values for the color scale
#'   (default = c(0, 0.15)). Values outside this range are squished to the
#'   boundary colors rather than turned to `NA`; set to `NULL` to use the
#'   data range.
#' @param legend_position Position of the legend ("none", "left", "right",
#'   "bottom", "top", or two-element numeric vector; default = "right").
#'
#' @return A ggplot2 object representing the enrichment bar plot.
#'
#' @details
#' This function creates a horizontal bar plot where:
#' \itemize{
#'   \item Each bar represents a KEGG pathway
#'   \item Bar length corresponds to the number of metabolites in the pathway
#'   \item Bar color indicates the adjusted p-value
#'   \item Pathways are ordered by adjusted p-value (most significant at the top)
#' }
#'
#' @examples
#' \dontrun{
#' # Directly pass the output of enrichkegg()
#' plotenrichbar(enrich_results)
#'
#' # Customized plot
#' plotenrichbar(
#'   results = enrich_results,
#'   top = 15,
#'   title = "Top Enriched KEGG Pathways",
#'   low_color = "#f1aea7",
#'   high_color = "#9d9ecd",
#'   bar_width = 0.7,
#'   base_size = 14,
#'   wrap_width = 30,
#'   show_ratio = FALSE,
#'   color_limits = c(0, 0.1),
#'   legend_position = "bottom"
#' )
#' }
#'
#' @importFrom ggplot2 ggplot aes geom_bar geom_text labs theme_bw
#' @importFrom ggplot2 scale_fill_gradient scale_x_continuous
#' @importFrom ggplot2 theme element_text element_blank element_rect margin
#' @importFrom ggplot2 expansion
#' @importFrom stringr str_wrap
#' @importFrom scales squish
#' @export

plotenrichbar <- function(results,
                          top = 25,
                          title = "The Most Enriched KEGG Terms",
                          low_color = "#f1aea7",
                          high_color = "#9d9ecd",
                          bar_width = 0.8,
                          base_size = 12,
                          wrap_width = 40,
                          show_ratio = TRUE,
                          color_limits = c(0, 0.15),
                          legend_position = "right") {

  # ---- 列名兼容：Count 优先，GeneNumber 兜底 ------------------------------
  if (!"Count" %in% colnames(results) && "GeneNumber" %in% colnames(results)) {
    results$Count <- results$GeneNumber
  }
  required_cols <- c("Description", "Count", "p.adjust")
  missing <- setdiff(required_cols, colnames(results))
  if (length(missing) > 0) {
    stop("results is missing required column(s): ",
         paste(missing, collapse = ", "))
  }

  # ---- 取 top 并按显著性排序 ----------------------------------------------
  top_results <- head(results[order(results$p.adjust), , drop = FALSE], top)
  top_results <- top_results[order(top_results$p.adjust, decreasing = TRUE), ,
                             drop = FALSE]

  # ---- 换行 & factor -------------------------------------------------------
  if (!is.null(wrap_width) && wrap_width > 0) {
    top_results$Description <- stringr::str_wrap(
      as.character(top_results$Description), width = wrap_width
    )
  }
  top_results$Description <- factor(top_results$Description,
                                    levels = top_results$Description)

  # ---- 颜色范围 ------------------------------------------------------------
  if (is.null(color_limits)) {
    color_limits <- range(top_results$p.adjust, na.rm = TRUE)
    if (diff(color_limits) == 0) {
      color_limits <- c(color_limits[1], color_limits[1] + 0.01)
    }
  }

  # ---- 绘图（横条图：x = Count, y = Description）--------------------------
  p <- ggplot2::ggplot(
    top_results,
    ggplot2::aes(x = Count, y = Description, fill = p.adjust)
  ) +
    ggplot2::geom_bar(stat = "identity", width = bar_width) +
    ggplot2::scale_fill_gradient(
      name   = "p.adjust",
      low    = low_color,
      high   = high_color,
      limits = color_limits,
      breaks = seq(color_limits[1], color_limits[2], length.out = 4),
      labels = function(x) sprintf("%.2f", x),
      oob    = scales::squish
    ) +
    ggplot2::labs(
      title = title,
      x     = "Metabolite Number",
      y     = ""
    ) +
    ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(
        size = base_size - 2, color = "black",
        margin = ggplot2::margin(r = 10)
      ),
      axis.text.x = ggplot2::element_text(size = base_size - 2, color = "black"),
      axis.title.x = ggplot2::element_text(size = base_size, face = "bold"),
      axis.title.y = ggplot2::element_text(size = base_size, face = "bold"),
      plot.title = ggplot2::element_text(
        size = base_size + 4, face = "bold", hjust = 0.5,
        margin = ggplot2::margin(b = 15)
      ),
      legend.position = legend_position,
      legend.title = ggplot2::element_text(size = base_size - 2, face = "bold"),
      legend.text  = ggplot2::element_text(size = base_size - 3),
      panel.grid.minor   = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      plot.background  = ggplot2::element_rect(fill = "white", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA)
    ) +
    ggplot2::scale_x_continuous(
      expand = ggplot2::expansion(mult = c(0, 0.12))
    )

  # ---- 数字标签：show_ratio = TRUE 时显示 Count ---------------------------
  if (isTRUE(show_ratio)) {
    p <- p + ggplot2::geom_text(
      ggplot2::aes(label = Count),
      hjust = -0.2,
      size  = base_size / 4,
      color = "black"
    )
  }

  return(p)
}
