
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
PROJECT_ROOT <- if (length(script_arg)) {
  dirname(dirname(normalizePath(sub("^--file=", "", script_arg[1]))))
} else if (dir.exists("methods_r")) {
  normalizePath(".")
} else if (dir.exists("../methods_r")) {
  normalizePath("..")
} else stop("Run from the project root or calculate_metrics directory.")

PRED_ROOT <- file.path(PROJECT_ROOT, "methods_r/output/cov_seed/python")
GT_DIR <- Sys.getenv("UNCERTAINTY_GT_DIR", unset = paste0(
  "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/",
  "analysis/data_derived/covid_immune_atlas/pseudo_bulk_all"))
OUT_DIR <- file.path(PROJECT_ROOT, "calculate_metrics/output")
OUT_NAME <- "uncertainty_plot"
EXPECTED_SEEDS <- 10L
FIG_W <- 14
FIG_H <- 7
FIG_DPI <- 300
METHOD_NAMES <- c(
  dissect = "DISSECT", omicstweezer = "OmicsTweezer", scaden = "Scaden",
  tape_overall = "TAPE (overall)", tape_persample = "TAPE (per sample)"
)
METHOD_COLS <- c(
  "DISSECT" = "#66CCEE", "OmicsTweezer" = "#CCBB44", "Scaden" = "#EE6677",
  "TAPE (overall)" = "#AA3377", "TAPE (per sample)" = "#D081A8"
)
RARE_THRESHOLDS <- c(0.05, 0.01, 0.001)
RARE_LABELS <- c("5%", "1%", "0.1%")

read_prediction <- function(path, truth) {
  sep <- if (grepl("\\.csv$", path)) "," else "\t"
  m <- as.matrix(read.table(path, header = TRUE, sep = sep, row.names = 1,
                            check.names = FALSE, comment.char = ""))
  storage.mode(m) <- "double"
  if (setequal(rownames(m), colnames(truth)) &&
      setequal(colnames(m), rownames(truth))) m <- t(m)
  if (!setequal(rownames(m), rownames(truth)) ||
      !setequal(colnames(m), colnames(truth))) {
    stop("Prediction and truth dimnames differ: ", path)
  }
  m <- m[rownames(truth), colnames(truth), drop = FALSE]
  if (any(!is.finite(m)) || any(m < 0)) stop("Invalid prediction values: ", path)
  m
}

index_method <- function(method) {
  root <- file.path(PRED_ROOT, method)
  if (!dir.exists(root)) stop("Missing method directory: ", root)
  seeds <- list.dirs(root, full.names = TRUE, recursive = FALSE)
  seeds <- seeds[grepl("^seed_[0-9]+$", basename(seeds))]
  if (length(seeds) != EXPECTED_SEEDS) {
    stop(method, ": expected ", EXPECTED_SEEDS, " seed directories; found ", length(seeds))
  }
  entries <- lapply(seeds, function(sd) {
    files <- list.files(sd, pattern = "^pseudobulk_run_[0-9]+.*\\.(tsv|txt|csv)$",
                        full.names = TRUE)
    data.frame(method = rep(method, length(files)), seed = rep(basename(sd), length(files)),
               run = as.integer(sub("^pseudobulk_run_([0-9]+).*", "\\1", basename(files))),
               path = files)
  })
  idx <- bind_rows(entries)
  if (anyDuplicated(idx[c("seed", "run")])) stop("Duplicate predictions for ", method)
  idx
}

idx <- bind_rows(lapply(names(METHOD_NAMES), index_method))
coverage <- idx %>% count(method, run, name = "n_seeds")
complete_runs <- function(coverage, methods, expected_seeds) {
  complete <- coverage %>% filter(method %in% methods, n_seeds == expected_seeds) %>%
    count(run, name = "n_methods") %>% filter(n_methods == length(methods))
  sort(complete$run)
}
RUNS <- complete_runs(coverage, names(METHOD_NAMES), EXPECTED_SEEDS)
if (!length(RUNS)) stop("No datasets complete for every method and seed.")
excluded_runs <- setdiff(sort(unique(idx$run)), RUNS)
message("Datasets retained: ", paste(RUNS, collapse = ", "),
        "; excluded for incomplete coverage: ", paste(excluded_runs, collapse = ", "))

truths <- setNames(lapply(RUNS, function(run) {
  f <- file.path(GT_DIR, paste0("pseudobulk_run_", run, ".rds"))
  g <- as.matrix(readRDS(f)$ground_truth_proportions)
  storage.mode(g) <- "double"
  if (!length(g) || is.null(rownames(g)) || is.null(colnames(g)) ||
      anyDuplicated(rownames(g)) || anyDuplicated(colnames(g)) ||
      any(!is.finite(g)) || any(g < 0) || any(g > 1)) stop("Invalid truth: ", f)
  g
}), RUNS)

unit_list <- list()
for (method in names(METHOD_NAMES)) {
  message("Reading ", METHOD_NAMES[[method]], " (", EXPECTED_SEEDS, " seeds per dataset)")
  for (run in RUNS) {
    G <- truths[[as.character(run)]]
    paths <- idx$path[idx$method == method & idx$run == run]
    stopifnot(length(paths) == EXPECTED_SEEDS)
    predictions <- vapply(paths, function(p) as.vector(read_prediction(p, G)), numeric(length(G)))
    lo <- do.call(pmin, as.data.frame(predictions))
    hi <- do.call(pmax, as.data.frame(predictions))
    unit_list[[length(unit_list) + 1L]] <- data.frame(
      method = METHOD_NAMES[[method]], run = run,
      sample = rep(rownames(G), ncol(G)), celltype = rep(colnames(G), each = nrow(G)),
      truth = as.vector(G), pred_min = lo, pred_max = hi,
      pred_mean = rowMeans(predictions), delta_p = hi - lo,
      n_seeds = ncol(predictions)
    )
  }
}
units <- bind_rows(unit_list) %>% mutate(method = factor(method, levels = names(METHOD_COLS)))
rm(unit_list, predictions)
stopifnot(all(units$delta_p >= 0), all(units$n_seeds == EXPECTED_SEEDS))

# Percentiles describe the distribution across sample x cell-type units, after
# calculating each unit's range across seeds. They are not confidence bounds.
profile <- units %>% group_by(method, run) %>% summarise(
  n_units = n(), median_range = median(delta_p), mean_range = mean(delta_p),
  q10 = quantile(delta_p, .1), q25 = quantile(delta_p, .25),
  q75 = quantile(delta_p, .75), q90 = quantile(delta_p, .9),
  max_range = max(delta_p), .groups = "drop"
)
# The reference levels are illustrative abundance scales, NOT filters on truth.
# Every observed sample x cell-type range contributes at every reference level.
# For example, delta_p >= 0.01 means the seed-induced swing is at least as large
# as the entire abundance of a hypothetical 1% population. It does not establish
# the error or variability of a population actually present at that abundance.
rare_by_run <- bind_rows(lapply(seq_along(RARE_THRESHOLDS), function(i) {
  units %>% group_by(method, run) %>% summarise(
    n_units = n(), reference_abundance = RARE_THRESHOLDS[i],
    threshold = RARE_LABELS[i],
    n_exceeds = sum(delta_p >= RARE_THRESHOLDS[i]),
    percent_exceeds = 100 * mean(delta_p >= RARE_THRESHOLDS[i]),
    .groups = "drop"
  )
})) %>% mutate(threshold = factor(threshold, levels = RARE_LABELS))
rare_summary <- rare_by_run %>% group_by(method, threshold, reference_abundance) %>%
  summarise(n_units = sum(n_units), n_exceeds = sum(n_exceeds),
            percent_exceeds = 100 * n_exceeds / n_units, .groups = "drop")
zero_summary <- units %>% group_by(method, run) %>% summarise(
  n_units = n(), n_truth_zero = sum(truth == 0), .groups = "drop"
)

base_theme <- theme_bw(base_size = 15) + theme(
  panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
  panel.grid.major.y = element_line(colour = "grey91", linewidth = .3),
  axis.text = element_text(size = 14, colour = "grey15"),
  axis.title = element_text(size = 15),
  legend.position = "bottom", legend.title = element_blank(),
  legend.text = element_text(size = 13),
  plot.margin = margin(8, 12, 8, 8)
)


profile <- profile %>% mutate(run_idx = match(run, RUNS))
box_position <- position_dodge(width = .8)
p_a <- ggplot(profile, aes(x = run_idx, fill = method,
                          group = interaction(method, run))) +
  geom_hline(yintercept = 100 * RARE_THRESHOLDS, linetype = "dashed",
             linewidth = .7, colour = "grey35") +
  geom_boxplot(aes(ymin = 100 * q10, lower = 100 * q25,
                   middle = 100 * median_range, upper = 100 * q75,
                   ymax = 100 * q90), stat = "identity",
               width = .72, staplewidth = .5, linewidth = .5,
               position = box_position, key_glyph = "rect",
               colour = "grey25", outlier.shape = NA) +
  geom_point(aes(y = 100 * mean_range), shape = 23, size = 2.0,
             fill = "white", colour = "grey15", stroke = .5,
             position = box_position, show.legend = FALSE) +
  scale_fill_manual(values = METHOD_COLS) +
  guides(fill = guide_legend(nrow = 1)) +
  scale_x_continuous(breaks = seq_along(RUNS), labels = RUNS,
                     limits = c(.5, length(RUNS) + .5),
                     expand = expansion(mult = 0)) +
  scale_y_continuous(trans = "sqrt", limits = c(0, NA),
                     breaks = function(limits) {
                       sort(unique(c(0, .1, 1, 2, seq(5, max(5, ceiling(limits[2] / 5) * 5), by = 5))))
                     },
                     labels = function(x) format(x, trim = TRUE, scientific = FALSE, drop0trailing = TRUE),
                     expand = expansion(mult = c(0, .06))) +
  labs(x = "Pseudobulk dataset",
       y = "Across-seed prediction range\n(percentage points)") +
  base_theme

figure_main <- p_a

metrics_tables <- list(
  definition = list(range = "max(prediction) - min(prediction) across seeds",
                    box = "Q25-Q75; median line; Q10-Q90 whiskers; white diamond = arithmetic mean",
                    rare_event = "range >= reference abundance; all predictions, no truth filtering",
                    thresholds = RARE_THRESHOLDS, expected_seeds = EXPECTED_SEEDS,
                    retained_runs = RUNS, excluded_runs = excluded_runs),
  coverage = coverage, delta_p_run = profile, rare_summary = rare_summary,
  rare_summary_run = rare_by_run, zero_truth_inventory = zero_summary
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
saveRDS(figure_main, file.path(OUT_DIR, paste0(OUT_NAME, ".RDS")))
saveRDS(metrics_tables, file.path(OUT_DIR, "metrics_tables.RDS"))
write.csv(profile, file.path(OUT_DIR, paste0(OUT_NAME, "_ranges.csv")), row.names = FALSE)
write.csv(rare_summary, file.path(OUT_DIR, paste0(OUT_NAME, "_rare_summary.csv")), row.names = FALSE)
write.csv(rare_by_run, file.path(OUT_DIR, paste0(OUT_NAME, "_rare_by_run.csv")), row.names = FALSE)

# Capture the same rendered layout for all formats, without an Rplots.pdf side effect.
grDevices::pdf(NULL, width = FIG_W, height = FIG_H)
grob <- tryCatch(ggplot2::ggplotGrob(figure_main), finally = grDevices::dev.off())
ggsave(file.path(OUT_DIR, paste0(OUT_NAME, ".pdf")), grob,
       width = FIG_W, height = FIG_H, device = grDevices::cairo_pdf, bg = "white")
ggsave(file.path(OUT_DIR, paste0(OUT_NAME, ".png")), grob,
       width = FIG_W, height = FIG_H, dpi = FIG_DPI, bg = "white")
ggsave(file.path(OUT_DIR, paste0(OUT_NAME, ".tif")), grob,
       width = FIG_W, height = FIG_H, dpi = FIG_DPI, compression = "lzw", bg = "white")
print(as.data.frame(rare_summary), row.names = FALSE, digits = 3)
message("Saved ", OUT_NAME, ".RDS/.pdf/.png/.tif and metrics_tables.RDS to ", OUT_DIR)
