# Draw the supplementary figure from saved coordinates and summaries on Windows.
if (!requireNamespace("R.utils", quietly=TRUE) || packageVersion("R.utils") < "2.13.0") {
  stop("Please install R.utils >= 2.13.0 for the compressed coordinate file")
}
if (!requireNamespace("scales", quietly=TRUE)) stop("Please install scales")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(data.table)
  library(jsonlite)
  library(grid)
  library(gtable)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript plot_cells.R <project_root> <output_dir>")
}
project_root <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
output_dir <- normalizePath(args[[2]], winslash = "/", mustWork = FALSE)

dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
d <- file.path(project_root,"data")
figure_pt_to_mm <- function(x) as.numeric(x)*25.4/72
.figure_baseline_text_grob <- function(label,x,baseline,just_x,gp) {
  g <- grid::textGrob(label,x=x,y=grid::unit(0,"mm"),just=c(just_x,"bottom"),gp=gp)
  grid::editGrob(g,y=baseline-grid::grobDescent(g))
}
grDevices::windowsFonts(Arial=grDevices::windowsFont("Arial"))
grDevices::png(tempfile(fileext=".png"),width=180,height=195,units="mm",res=300,type="windows",family="Arial",bg="white")
umap <- fread(file.path(d, "umap.csv.gz"))
display_map <- fread(file.path(d, "FigureS1_celltype_display_mapping.csv"))
cell_counts <- fread(file.path(d, "FigureS1_umap_cell_counts.csv"))
label_positions <- fread(file.path(d, "FigureS1_umap_label_positions.csv"))
abundance <- fread(file.path(d, "FigureS1_eligible_participant_abundance.csv"))
de_summary <- fread(file.path(d, "FigureS1_celltype_global_fdr_summary.csv"))

if (nrow(umap) != 39238L) stop("Expected 39,238 accepted UMAP rows")
if (uniqueN(display_map$cell_type) != 17L) stop("Expected 17 display-mapped cell types")
if (uniqueN(abundance$cell_type) != 8L) stop("Expected eight eligible categories")
if (nrow(de_summary) != 8L) stop("Expected eight eligible-category DE summaries")
minimum_global_fdr <- min(de_summary$minimum_global_FDR, na.rm = TRUE)
if (abs(minimum_global_fdr - 0.308834036196974) > 1e-12) stop("Unexpected global FDR minimum")
if (any(de_summary$minimum_global_FDR < 0.05, na.rm = TRUE)) stop("Unexpected global FDR below 0.05")
if (sum(de_summary$tested_genes) != 65624L) stop("Expected 65,624 global tests")

umap[, cell_type := marker_assigned_label]
umap <- merge(umap, display_map, by = "cell_type", all.x = TRUE, sort = FALSE)
if (anyNA(umap$display_label)) stop("Incomplete UMAP display mapping")
abundance[, group_label := factor(group_label, levels = c("Healer", "Nonhealer"))]
de_summary[, display_label := factor(
  display_label,
  levels = display_label[order(minimum_global_FDR, decreasing = TRUE)]
)]

set.seed(20260826L)
palette_values <- setNames(
  scales::hue_pal(l = 58, c = 80)(nrow(display_map)), display_map$cell_type
)
theme_article_body <- theme_classic(base_family = "Arial", base_size = 7.5) +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    axis.line = element_line(linewidth = 0.55),
    axis.ticks = element_line(linewidth = 0.55),
    axis.title = element_text(size = 7.5),
    axis.text = element_text(size = 6.8, color = "#27323C"),
    strip.background = element_rect(fill = "#F1F3F4", color = "#8793A0", linewidth = 0.55),
    strip.text = element_text(
      size = 6.2, face = "bold", color = "#27323C", lineheight = 0.95,
      margin = margin(1.2, 1.0, 1.2, 1.0, unit = "pt")
    ),
    legend.position = "none",
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    plot.tag = element_blank(),
    plot.margin = margin(1.5, 7, 5, 5, unit = "pt")
  )

umap[, draw_order := frank(
  -cell_counts$N[match(cell_type, cell_counts$cell_type)], ties.method = "first"
)]
setorder(umap, draw_order)
pA_body <- ggplot(umap, aes(UMAP_1, UMAP_2, color = cell_type)) +
  geom_point(size = 0.19, alpha = 0.60, stroke = 0) +
  geom_label_repel(fill="white",linewidth=0.51,label.padding=unit(0.08,"lines"),
    data = label_positions,
    aes(x = UMAP_1, y = UMAP_2, label = display_label),
    inherit.aes = FALSE, size = 2.25, family = "Arial", color = "#27323C",
    seed = 20260826L, box.padding = 0.25, point.padding = 0.15,
    min.segment.length = 0, segment.color = "#7A8590", segment.size = 0.55,
    max.overlaps = Inf
  ) +
  scale_color_manual(values = palette_values) +
  coord_equal() +
  labs(x = "UMAP 1", y = "UMAP 2") +
  theme_article_body

facet_labels <- setNames(display_map$display_label, display_map$cell_type)
pB_body <- ggplot(abundance, aes(group_label, participant_cell_fraction, color = group_label)) +
  geom_boxplot(width = 0.56, outlier.shape = NA, linewidth = 0.55) +
  geom_jitter(width = 0.10, height = 0, size = 1.25, stroke = 0, alpha = 0.9) +
  facet_wrap(~cell_type, ncol = 4, scales = "free_y", labeller = as_labeller(facet_labels)) +
  scale_color_manual(values = c("Healer" = "#4B7EAF", "Nonhealer" = "#D88931")) +
  labs(x = NULL, y = "Participant cell fraction") +
  theme_article_body +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, size = 6.3),
    panel.spacing.x = unit(2.3, "mm"),
    panel.spacing.y = unit(2.0, "mm")
  )

pC_body <- ggplot(de_summary, aes(minimum_global_FDR, display_label)) +
  geom_vline(xintercept = 0.05, linetype = "dashed", linewidth = 0.55, color = "#7D858D") +
  geom_point(shape = 21, size = 3.0, fill = "#5A9B55", color = "#3F7440", stroke = 0.85) +
  scale_x_log10(
    limits = c(0.03, 1), breaks = c(0.05, 0.1, 0.3, 1.0),
    labels = c("0.05", "0.10", "0.30", "1.00")
  ) +
  labs(x = "Minimum global BH FDR", y = NULL) +
  theme_article_body +
  theme(plot.margin = margin(1.5, 10, 8, 10, unit = "pt"))

add_panel_header <- function(plot, tag, title, subtitle, figure_id, panel_id) {
  g <- ggplotGrob(plot)
  panel_rows <- g$layout[grepl("^panel", g$layout$name), , drop = FALSE]
  if (!nrow(panel_rows)) stop("No scientific panel found for ", panel_id)
  panel_l <- min(panel_rows$l)
  panel_r <- max(panel_rows$r)
  if (panel_l <= 1L) stop("No left gutter available for panel tag in ", panel_id)

  header_height_mm <- 11.0
  baseline_from_top_mm <- 3.5
  first_baseline <- unit(header_height_mm - baseline_from_top_mm, "mm")
  title_step <- unit(figure_pt_to_mm(8.5 * 1.12), "mm")
  subtitle_baseline <- first_baseline - title_step - unit(1.1, "mm")
  g <- gtable_add_rows(g, heights = unit(header_height_mm, "mm"), pos = 0)

  header_x <- sum(g$widths[seq_len(panel_l - 1L)])
  title_grob <- .figure_baseline_text_grob(
    title, x = header_x, baseline = first_baseline, just_x = "left",
    gp = gpar(fontfamily = "Arial", fontsize = 8.5, fontface = "bold")
  )
  title_descent_compensation <- grobDescent(title_grob)
  tag_grob <- .figure_baseline_text_grob(
    tolower(tag), x = header_x - unit(2.0, "mm"),
    baseline = first_baseline - title_descent_compensation, just_x = "right",
    gp = gpar(fontfamily = "Arial", fontsize = 8.5, fontface = "bold")
  )
  subtitle_grob <- .figure_baseline_text_grob(
    subtitle, x = header_x, baseline = subtitle_baseline, just_x = "left",
    gp = gpar(fontfamily = "Arial", fontsize = 7.0, fontface = "plain", col = "#66727E")
  )
  shared_header_grob <- grobTree(tag_grob, title_grob, subtitle_grob)
  g <- gtable_add_grob(
    g, shared_header_grob, t = 1, l = 1, r = ncol(g), clip = "off",
    name = paste0("panel-header-", panel_id)
  )
  g
}
gA <- add_panel_header(
  pA_body, "A", "Cell types by marker expression",
  "39,238 retained singlets", "FigureS1", "A"
)
gB <- add_panel_header(
  pB_body, "B", "Participant-level cell-type fractions",
  "Eight categories including unresolved cells", "FigureS1", "B"
)
gC <- add_panel_header(
  pC_body, "C", "Global FDR minima",
  "65,624 tests, minimum 0.309", "FigureS1", "C"
)
bottom_row <- (wrap_elements(full = gB) | wrap_elements(full = gC)) +
  plot_layout(widths = c(1.38, 0.82))
figure <- wrap_elements(full = gA) / bottom_row +
  plot_layout(heights = c(1.18, 1.0))


invisible(dev.off())
png_path <- file.path(output_dir, "FigureS1_600dpi.png")
pdf_path <- file.path(output_dir, "FigureS1.pdf")
ggplot2::ggsave(
  png_path, figure, device = ragg::agg_png, width = 180, height = 195, units = "mm", dpi = 600,
  bg = "white", limitsize = FALSE
)
ggplot2::ggsave(
  pdf_path, figure, device = grDevices::cairo_pdf,
  width = 180, height = 195, units = "mm", bg = "white", limitsize = FALSE
)



