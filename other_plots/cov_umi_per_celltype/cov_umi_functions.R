celltype_label <- function(x) {
  map <- c(
    "B cell" = "B cell",
    "CD4 T cell" = "CD4 T cell",
    "CD8 T cell" = "CD8 T cell",
    "natural killer cell" = "NK cell",
    "classical monocyte" = "Classical monocyte",
    "non-classical monocyte" = "Non-classical monocyte",
    "conventional dendritic cell" = "Conventional DC",
    "plasmablast" = "Plasmablast",
    "platelet" = "Platelet",
    "neutrophil" = "Neutrophil"
  )
  out <- unname(map[x])
  out[is.na(out)] <- x[is.na(out)]
  out
}

cell_depth_table <- function(path, dataset, celltype_col = "cell_type") {
  meta <- readRDS(path)@meta.data
  out <- data.frame(
    dataset = dataset,
    celltype = celltype_label(as.character(meta[[celltype_col]])),
    umis = meta$nCount_RNA,
    genes = meta$nFeature_RNA,
    stringsAsFactors = FALSE
  )
  invisible(gc(verbose = FALSE))
  out
}

depth_summary <- function(cells) {
  s <- stats::aggregate(cbind(umis, genes) ~ dataset + celltype, cells, stats::median)
  s$n_cells <- as.integer(table(paste(cells$dataset, cells$celltype))[paste(s$dataset, s$celltype)])
  s$umis_relative <- stats::ave(s$umis, s$dataset, FUN = function(v) v / stats::median(v))
  s[order(s$dataset, s$umis), ]
}

plot_depth_panel <- function(cells, summary, value, ylab, order_by, colours, base_size = 10) {
  ref <- summary[summary$dataset == order_by, ]
  levels <- ref$celltype[order(ref$umis)]
  cells$celltype <- factor(cells$celltype, levels = levels)
  cells$dataset <- factor(cells$dataset, levels = names(colours))
  medians <- stats::aggregate(stats::as.formula(paste(value, "~ dataset")), summary, stats::median)
  medians$dataset <- factor(medians$dataset, levels = names(colours))
  dodge <- ggplot2::position_dodge(width = 0.8)
  ggplot2::ggplot(cells, ggplot2::aes(x = celltype, y = .data[[value]], fill = dataset)) +
    ggplot2::geom_hline(data = medians, ggplot2::aes(yintercept = .data[[value]], colour = dataset),
                        linetype = 2, linewidth = 0.4, show.legend = FALSE) +
    ggplot2::geom_violin(colour = NA, alpha = 0.6, scale = "width", width = 0.75, position = dodge) +
    ggplot2::geom_boxplot(ggplot2::aes(group = interaction(dataset, celltype)), width = 0.14, outlier.shape = NA,
                          colour = "grey15", linewidth = 0.3, fill = "white", position = dodge) +
    ggplot2::scale_fill_manual(values = colours, name = NULL) +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_y_log10(labels = scales::label_comma(), breaks = scales::breaks_log(6)) +
    ggplot2::labs(x = NULL, y = ylab) +
    ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(colour = "black"),
      axis.text.x = ggplot2::element_text(angle = 40, hjust = 1),
      legend.position = "bottom"
    )
}

save_figure <- function(plot, out_dir, name, width, height, dpi = 300) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  pdf_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf
  ggplot2::ggsave(file.path(out_dir, paste0(name, ".pdf")), plot, width = width, height = height, device = pdf_device, bg = "white")
  ggplot2::ggsave(file.path(out_dir, paste0(name, ".png")), plot, width = width, height = height, dpi = dpi, bg = "white")
  ggplot2::ggsave(file.path(out_dir, paste0(name, ".tiff")), plot, width = width, height = height, dpi = dpi,
                  compression = "lzw", bg = "white")
  invisible(file.path(out_dir, paste0(name, c(".pdf", ".png", ".tiff"))))
}
