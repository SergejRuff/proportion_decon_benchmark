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
  out[is.na(out)] <- paste0(toupper(substring(x[is.na(out)], 1, 1)), substring(x[is.na(out)], 2))
  out
}

celltype_mean_expression <- function(obj, celltype_col = "cell_type", n_genes = 2000L, scale_factor = 1e4) {
  obj <- Seurat::NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = scale_factor, verbose = FALSE)
  obj <- Seurat::FindVariableFeatures(obj, selection.method = "vst", nfeatures = n_genes, verbose = FALSE)
  genes <- Seurat::VariableFeatures(obj)
  expr <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")[genes, , drop = FALSE]
  groups <- factor(obj@meta.data[[celltype_col]])
  indicator <- Matrix::sparseMatrix(i = seq_along(groups), j = as.integer(groups), x = 1,
                                    dims = c(length(groups), nlevels(groups)),
                                    dimnames = list(NULL, levels(groups)))
  means <- as.matrix(expr %*% indicator) %*% diag(1 / Matrix::colSums(indicator))
  colnames(means) <- levels(groups)
  list(means = means, n_cells = table(groups), genes = genes)
}

celltype_correlation <- function(means, method = "pearson") {
  stats::cor(means, method = method)
}

hclust_segments <- function(hc) {
  n <- length(hc$order)
  leaf_x <- integer(n)
  leaf_x[hc$order] <- seq_len(n)
  node_x <- numeric(n - 1L)
  node_h <- numeric(n - 1L)
  pos <- function(k) if (k < 0) c(leaf_x[-k], 0) else c(node_x[k], node_h[k])
  segs <- vector("list", n - 1L)
  for (k in seq_len(n - 1L)) {
    a <- pos(hc$merge[k, 1])
    b <- pos(hc$merge[k, 2])
    h <- hc$height[k]
    node_x[k] <- (a[1] + b[1]) / 2
    node_h[k] <- h
    segs[[k]] <- data.frame(x = c(a[1], b[1], a[1]), xend = c(a[1], b[1], b[1]),
                            y = c(a[2], b[2], h), yend = c(h, h, h))
  }
  do.call(rbind, segs)
}

plot_celltype_correlation <- function(cor_mat, n_cells = NULL, n_genes = NULL, base_size = 9,
                                      ramp = c("#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b")) {
  hc <- stats::hclust(stats::as.dist(1 - cor_mat), method = "average")
  ord <- hc$order
  types <- colnames(cor_mat)[ord]
  n <- length(types)
  labels <- celltype_label(types)
  if (!is.null(n_cells)) {
    labels <- sprintf("%s (n = %s)", labels, formatC(as.integer(n_cells[types]), big.mark = ",", format = "d"))
  }

  grid <- expand.grid(i = seq_len(n), j = seq_len(n))
  grid$r <- cor_mat[cbind(ord[n + 1L - grid$j], ord[grid$i])]
  lo <- floor(min(cor_mat) * 10) / 10
  grid$ink <- ifelse((grid$r - lo) / (1 - lo) > 0.55, "white", "#1f1f1f")

  p_heat <- ggplot2::ggplot(grid, ggplot2::aes(x = i, y = j, fill = r)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", r), colour = ink), size = base_size / ggplot2::.pt * 0.95) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_gradientn(colours = ramp, limits = c(lo, 1), breaks = scales::breaks_pretty(5),
                                  name = "Pearson r",
                                  guide = ggplot2::guide_colourbar(barwidth = grid::unit(0.45, "cm"),
                                                                   barheight = grid::unit(4.5, "cm"),
                                                                   ticks.colour = "white", frame.colour = NA)) +
    ggplot2::scale_x_continuous(breaks = seq_len(n), labels = celltype_label(types), expand = c(0, 0),
                                limits = c(0.5, n + 0.5)) +
    ggplot2::scale_y_continuous(breaks = seq_len(n), labels = rev(labels), expand = c(0, 0),
                                limits = c(0.5, n + 0.5), position = "right") +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(colour = "#1f1f1f"),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
      axis.text.y.right = ggplot2::element_text(hjust = 0, margin = ggplot2::margin(l = 4)),
      legend.title = ggplot2::element_text(size = base_size),
      legend.text = ggplot2::element_text(size = base_size - 1),
      plot.margin = ggplot2::margin(2, 4, 4, 4)
    )

  seg <- hclust_segments(hc)
  p_dend <- ggplot2::ggplot(seg) +
    ggplot2::geom_segment(ggplot2::aes(x = x, xend = xend, y = y, yend = yend), linewidth = 0.4,
                          colour = "#4a4a4a", lineend = "round") +
    ggplot2::scale_x_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::theme_void(base_size = base_size) +
    ggplot2::theme(plot.margin = ggplot2::margin(4, 4, 0, 4))

  p_dend / p_heat +
    patchwork::plot_layout(heights = c(0.16, 1), guides = "collect")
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
