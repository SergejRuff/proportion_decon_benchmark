#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

METHOD_COLOURS <- c(
  "QUASAR" = "#332288", "BayesPrism" = "#4477AA", "DISSECT" = "#66CCEE", "MuSiC" = "#228833",
  "OmicsTweezer" = "#CCBB44", "Scaden" = "#EE6677", "TAPE (overall)" = "#AA3377",
  "TAPE (per sample)" = "#D081A8", "MEAD" = "#44AA99", "RNA-Sieve" = "#882255"
)

METHOD_INFO <- data.frame(
  method_id = c("quasar", "bayesprism", "music", "mead", "rnasieve",
                "dissect_python", "omicstweezer_python", "scaden_python", "tape_overall_python"),
  method = c("QUASAR", "BayesPrism", "MuSiC", "MEAD", "RNA-Sieve",
             "DISSECT", "OmicsTweezer", "Scaden", "TAPE (overall)"),
  deep_learning = c(TRUE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE),
  stringsAsFactors = FALSE
)

read_runs <- function(results_dir, include) {
  d <- utils::read.csv(file.path(results_dir, "all_measurements.csv"), stringsAsFactors = FALSE)
  d <- d[d$ok %in% TRUE & d$method_id %in% include, , drop = FALSE]
  d <- merge(d, METHOD_INFO, by = "method_id")
  d$label <- d$method
  d$n <- ifelse(d$series == "training_size", d$train_n, d$test_n)
  d$runtime_s <- as.numeric(d$runtime_s)
  d$peak_ram_gib <- as.numeric(d$peak_ram_mib) / 1024
  d
}

size_summary <- function(runs, phase, value) {
  x <- runs[runs$phase == phase & is.finite(runs[[value]]), , drop = FALSE]
  x |>
    dplyr::group_by(method, label, deep_learning, series, n) |>
    dplyr::summarise(median = stats::median(.data[[value]]), min = min(.data[[value]]), max = max(.data[[value]]),
                     n_repeats = dplyr::n(), .groups = "drop")
}

per_sample_cost <- function(runs, min_sizes = 3L) {
  x <- runs[runs$phase == "whole_run", , drop = FALSE]
  metrics <- c(runtime = "runtime_s", ram = "peak_ram_mib")
  fits <- list()
  for (m in names(metrics)) {
    v <- metrics[[m]]
    for (key in split(x, list(x$label, x$series, x$rep), drop = TRUE)) {
      key <- key[is.finite(key[[v]]), , drop = FALSE]
      if (length(unique(key$n)) < min_sizes) next
      slope <- unname(stats::coef(stats::lm(key[[v]] ~ key$n))[2])
      fits[[length(fits) + 1L]] <- data.frame(method = key$method[1],
                                              label = key$label[1], series = key$series[1], rep = key$rep[1],
                                              metric = m, slope = slope, n_sizes = length(unique(key$n)))
    }
  }
  fits <- do.call(rbind, fits)
  fits$slope <- ifelse(fits$metric == "runtime", fits$slope * 1000, fits$slope)
  fits |>
    dplyr::group_by(method, label, series, metric) |>
    dplyr::summarise(mean = mean(slope), min = min(slope), max = max(slope), n_repeats = dplyr::n(),
                     n_sizes = stats::median(n_sizes), .groups = "drop")
}

theme_runtime <- function(base_size) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(colour = "black"),
      strip.background = ggplot2::element_rect(fill = "grey92", colour = NA),
      strip.text = ggplot2::element_text(face = "bold"),
      legend.position = "bottom",
      legend.box = "vertical",
      legend.title = ggplot2::element_blank()
    )
}

# Log-axis ticks at 1-2-5 x 10^k; narrow ranges (< 2 decades) get 1-1.5-2-3-5-7 x 10^k.
log_ticks <- function(limits) {
  limits <- range(limits[is.finite(limits) & limits > 0])
  span <- log10(limits[2]) - log10(limits[1])
  mantissa <- if (span < 2) c(1, 1.5, 2, 3, 5, 7) else c(1, 2, 5)
  ticks <- as.vector(outer(mantissa, 10^(floor(log10(limits[1])):ceiling(log10(limits[2])))))
  ticks[ticks >= limits[1] * 0.999 & ticks <= limits[2] * 1.001]
}

# Plain numbers with thousands separators and no padded decimals (0.005, 1.5, 10,000).
plain_number <- function(x) {
  vapply(x, function(v) if (is.na(v)) NA_character_ else
    format(signif(v, 3), big.mark = ",", scientific = FALSE, drop0trailing = TRUE, trim = TRUE), character(1))
}

# x_scale = "log" (default; sizes span 10-20,000, so a linear axis squeezes the small sizes into the first few
# percent of the panel) or "linear".
curve_panel <- function(df, xlab, ylab, base_size, methods, x_scale = "log") {
  x_axis <- if (identical(x_scale, "linear")) {
    ggplot2::scale_x_continuous(breaks = scales::breaks_extended(n = 6), labels = plain_number)
  } else {
    ggplot2::scale_x_log10(breaks = log_ticks, labels = plain_number)
  }
  ggplot2::ggplot(df, ggplot2::aes(x = n, y = median, colour = method, fill = method, group = label)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = min, ymax = max), alpha = 0.15, colour = NA) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::geom_point(size = 1.2) +
    ggplot2::scale_colour_manual(values = METHOD_COLOURS[methods], limits = methods, drop = FALSE) +
    ggplot2::scale_fill_manual(values = METHOD_COLOURS[methods], limits = methods, drop = FALSE, guide = "none") +
    x_axis +
    ggplot2::scale_y_log10(breaks = log_ticks, labels = plain_number) +
    ggplot2::labs(x = if (identical(x_scale, "linear")) xlab else paste0(xlab, " (log scale)"),
                  y = sub("\\)$", ", log scale)", ylab)) +
    theme_runtime(base_size)
}

cost_panel <- function(df, xlab, base_size, sigma, breaks) {
  df$label <- factor(df$label, levels = rev(sort(unique(df$label))))
  ggplot2::ggplot(df, ggplot2::aes(x = mean, y = label, colour = method)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = min, xmax = max), width = 0.3, orientation = "y", linewidth = 0.5) +
    ggplot2::geom_point(size = 2) +
    ggplot2::scale_colour_manual(values = METHOD_COLOURS, guide = "none") +
    ggplot2::scale_x_continuous(transform = scales::pseudo_log_trans(sigma = sigma, base = 10), breaks = breaks,
                                labels = scales::label_comma(drop0trailing = TRUE)) +
    ggplot2::facet_wrap(~series_lab, nrow = 1, scales = "free_x") +
    ggplot2::labs(x = sub("\\)$", ", pseudo-log scale)", xlab), y = NULL) +
    theme_runtime(base_size)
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

plot_runtime_ram <- function(results_dir, out_dir = dirname(results_dir), name = "runtime_ram_summary",
                             include = METHOD_INFO$method_id, base_size = 10,
                             width = 11, height = 15) {
  runs <- read_runs(results_dir, include)

  methods <- intersect(names(METHOD_COLOURS), unique(runs$method))
  total_time <- size_summary(runs, "whole_run", "runtime_s")
  total_ram <- size_summary(runs, "whole_run", "peak_ram_gib")
  train_time <- size_summary(runs[runs$deep_learning & runs$series == "training_size", ], "train", "runtime_s")
  infer_time <- size_summary(runs[runs$deep_learning & runs$series == "test_size", ], "inference", "runtime_s")

  p_time_test <- curve_panel(total_time[total_time$series == "test_size", ], "Test samples", "Total runtime (s)", base_size, methods)
  p_time_train <- curve_panel(total_time[total_time$series == "training_size", ], "Training samples", "Total runtime (s)", base_size, methods)
  p_ram_test <- curve_panel(total_ram[total_ram$series == "test_size", ], "Test samples", "Peak RAM (GiB)", base_size, methods)
  p_ram_train <- curve_panel(total_ram[total_ram$series == "training_size", ], "Training samples", "Peak RAM (GiB)", base_size, methods)
  p_train <- curve_panel(train_time, "Training samples", "Training time (s)", base_size, methods)
  p_infer <- curve_panel(infer_time, "Test samples", "Inference time (s)", base_size, methods)

  cost <- per_sample_cost(runs)
  cost$series_lab <- factor(ifelse(cost$series == "test_size", "Per test sample", "Per training sample"),
                            levels = c("Per test sample", "Per training sample"))
  p_cost_time <- cost_panel(cost[cost$metric == "runtime", ], "Added runtime per sample (ms)", base_size,
                            sigma = 1, breaks = c(-10, 0, 1, 10, 100, 1000, 10000))
  p_cost_ram <- cost_panel(cost[cost$metric == "ram", ], "Added peak RAM per sample (MiB)", base_size,
                           sigma = 0.1, breaks = c(0, 0.1, 0.3, 1, 3, 10))

  no_legend <- ggplot2::guides(colour = "none")
  fig <- (p_time_test | (p_time_train + no_legend)) / ((p_ram_test + no_legend) | (p_ram_train + no_legend)) /
    ((p_infer + no_legend) | (p_train + no_legend)) /
    p_cost_time / p_cost_ram +
    patchwork::plot_layout(guides = "collect", heights = c(1, 1, 1, 0.8, 0.8)) +
    patchwork::plot_annotation(tag_levels = "A") &
    ggplot2::theme(legend.position = "bottom", plot.tag = ggplot2::element_text(face = "bold", size = base_size + 2))

  save_figure(fig, out_dir, name, width, height)
  utils::write.csv(cost, file.path(out_dir, paste0(name, "_per_sample_cost.csv")), row.names = FALSE)
  utils::write.csv(rbind(cbind(metric = "total_runtime_s", total_time), cbind(metric = "peak_ram_gib", total_ram),
                         cbind(metric = "train_runtime_s", train_time), cbind(metric = "inference_runtime_s", infer_time)),
                   file.path(out_dir, paste0(name, "_by_size.csv")), row.names = FALSE)
  invisible(list(plot = fig, per_sample_cost = cost, total_time = total_time, total_ram = total_ram,
                 train_time = train_time, inference_time = infer_time))
}

# Folder containing this script, whether run with Rscript, source() or line by line in RStudio.
this_script_dir <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg)) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  for (i in rev(seq_len(sys.nframe()))) {
    ofile <- sys.frame(i)$ofile
    if (!is.null(ofile)) return(dirname(normalizePath(ofile)))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    path <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(path)) return(dirname(normalizePath(path)))
  }
  getwd()
}

# Default: the "results" folder next to this script. Outputs are written to the script's folder.
args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args)) args[1] else file.path(this_script_dir(), "results")
if (!file.exists(file.path(results_dir, "all_measurements.csv")))
  stop("all_measurements.csv not found in ", normalizePath(results_dir, mustWork = FALSE),
       " - pass the results folder as the first argument.")
res <- plot_runtime_ram(results_dir)
print(as.data.frame(res$per_sample_cost), digits = 3, row.names = FALSE)
