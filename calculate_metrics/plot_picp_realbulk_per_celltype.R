#!/usr/bin/env Rscript
# Per-cell-type PICP for GSE193141 and expanded SDY67, including Unknown.
# Run from the repository root. Uses the same inputs, Monte Carlo seed,
# interval definitions and zero handling as calc_picp_realbulk.R.

# Load the shared scoring helpers without running or replacing the main figures.
source_lines <- readLines("calculate_metrics/calc_picp_realbulk.R")
run_start <- match("# Run all datasets", source_lines)
stopifnot(!is.na(run_start))
eval(parse(text = source_lines[seq_len(run_start - 1L)]))

cell_labels <- c(Bcells = "B cells", CD4Tcells = "CD4+ T cells",
                 CD8Tcells = "CD8+ T cells", Monocytes = "Monocytes",
                 NK = "NK cells", Unknown = "Unknown")
dataset_titles <- c(GSE193141 = "GSE193141", sdy67 = "SDY67 (expanded)")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

for (ds in names(dataset_titles)) {
  message("[PICP per cell type] ", ds)
  gt <- read_truth(ds)
  fit <- read_quasar_fit(ds)
  md <- read_mead(ds)
  rs <- read_rnasieve(ds)
  q_mean <- as.matrix(fit$cell_proportions)
  a <- align_all(gt, list(q_mean, md$mean, md$sd, rs$mean, rs$sd))
  stopifnot(setequal(a$rows, rownames(q_mean)),
            setequal(a$cols, colnames(q_mean)))
  rows <- rownames(q_mean)
  cols <- colnames(q_mean)
  sb <- function(m) m[rows, cols, drop = FALSE]

  res <- quasar_picp_curve(
    quasar = fit, gt = sb(gt),
    methods = list(MEAD = list(mean = sb(md$mean), sd = sb(md$sd)),
                   "RNA-Sieve" = list(mean = sb(rs$mean), sd = sb(rs$sd))),
    cell_type = "each", interval = "pi", levels = LEVELS,
    width = FALSE, return_data = TRUE, progress = FALSE, na_quiet = TRUE)
  dat <- res$curve
  dat$method <- factor(dat$method, levels = METHOD_ORDER)
  dat$cell_type <- factor(dat$cell_type, levels = names(cell_labels),
                          labels = unname(cell_labels))
  stopifnot(nrow(dat) == 3L * 6L * length(LEVELS),
            !anyNA(dat$method), !anyNA(dat$cell_type))
  stem <- file.path(OUT_DIR, paste0("picp_realbulk_", tolower(ds), "_per_celltype"))
  utils::write.csv(dat, paste0(stem, "_curves.csv"), row.names = FALSE)

  p <- ggplot(dat, aes(level, picp, colour = method)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                colour = "grey50", linewidth = 0.45) +
    geom_line(linewidth = 0.75) +
    scale_colour_manual(values = METHOD_COLS, drop = FALSE) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, .2),
                       labels = scales::percent, expand = expansion(mult = .015)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .2),
                       labels = scales::percent, expand = expansion(mult = .015)) +
    facet_wrap(~cell_type, ncol = 3, drop = FALSE) +
    labs(title = unname(dataset_titles[ds]), x = "Nominal coverage",
         y = "Observed coverage (PICP)", colour = NULL) +
    theme_bw(base_size = 11) +
    theme(aspect.ratio = 1, panel.grid.minor = element_blank(),
          panel.spacing.x = grid::unit(1.3, "lines"),
          panel.grid.major = element_line(colour = "grey92", linewidth = .3),
          axis.text = element_text(colour = "black"),
          strip.background = element_rect(fill = "grey94", colour = NA),
          strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold", hjust = .5),
          legend.position = "bottom", legend.key.width = grid::unit(1.7, "lines"))

  ggsave(paste0(stem, ".pdf"), p, device = grDevices::cairo_pdf,
         width = 9, height = 6.8, bg = "white")
  ggsave(paste0(stem, ".png"), p, width = 9, height = 6.8,
         dpi = 300, bg = "white")
  ggsave(paste0(stem, ".tiff"), p, width = 9, height = 6.8,
         dpi = 300, compression = "lzw", bg = "white")
  message("[Saved] ", stem, ".{pdf,png,tiff}")
  rm(fit, res)
  invisible(gc())
}
