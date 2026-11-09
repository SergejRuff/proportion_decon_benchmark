#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ragg)
})

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution"

OUT_DIR <- file.path(PROJ, "output/influence_of_ensemble")
OUT_FIG <- file.path(OUT_DIR, "figures")
OUT_TAB <- file.path(OUT_DIR, "tables")

for (d in c(OUT_DIR, OUT_FIG, OUT_TAB)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

OUT_NAME <- "ensemble_influence"

# Only ensemble methods. TAPE trains a single model and has no per-model
# output, so it cannot contribute to an ensemble-vs-single comparison.
SOURCES <- list(
  omicstweezer = list(
    label = "OmicsTweezer",
    ens_root = file.path(PROJ, "output/omics_cov_10seeds/predictions"),
    ens_glob = "_omicstweezer_proportions.tsv$",
    per_model_root = file.path(PROJ, "output/omics_cov_10seeds/per_model"),
    per_model_glob = "\\.tsv$"
  ),
  dissect = list(
    label = "DISSECT",
    ens_root = file.path(PROJ, "output/dissect_cov_10seeds/predictions"),
    ens_glob = "_dissect_fractions\\.tsv$",
    per_model_root = file.path(PROJ, "output/dissect_cov_10seeds/per_model"),
    per_model_glob = "^model_\\d+_actual_seed_\\d+\\.tsv$"
  ),
  scaden = list(
    label = "Scaden",
    ens_root = file.path(PROJ, "output/scaden_cov_10seeds/predictions"),
    ens_glob = "_scaden_predictions\\.txt$",
    per_model_root = NULL,
    per_model_glob = NULL
  )
)

MAX_CELLS_PER_METHOD <- 200000L

FIG_W <- 15
FIG_H <- 13
FIG_DPI <- 300

COL_ENS <- "#0072B2"
COL_SINGLE <- "#E69F00"
COL_REF <- "#000000"
COL_GRID <- "#E4E4E4"
COL_EDGE <- "#404040"
COL_SEP <- "#555555"
COL_PT <- "#f24d71"

CEX_AX <- 1.00
CEX_LAB <- 1.10
CEX_XLAB <- 0.90
CEX_TAG <- 1.30

set.seed(1)

timestamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")
log_msg <- function(fmt, ...) message("[", timestamp(), "] ", sprintf(fmt, ...))


read_props <- function(path) {
  dt <- data.table::fread(path, sep = "\t", header = TRUE, showProgress = FALSE)
  ids <- as.character(dt[[1]])
  dt[, 1 := NULL]
  m <- as.matrix(dt)
  storage.mode(m) <- "double"
  rownames(m) <- ids
  m
}

seed_dirs <- function(root) {
  if (is.null(root) || !dir.exists(root)) return(NULL)
  d <- list.files(root, pattern = "^seed_", full.names = TRUE)
  d <- d[file.info(d)$isdir]
  if (length(d) == 0L) return(NULL)
  data.frame(
    seed = suppressWarnings(as.integer(sub("^seed_", "", basename(d)))),
    path = d,
    stringsAsFactors = FALSE
  )
}


index_ensemble <- function(src) {
  sd <- seed_dirs(src$ens_root)
  if (is.null(sd)) return(NULL)

  rows <- do.call(rbind, lapply(seq_len(nrow(sd)), function(i) {
    f <- list.files(sd$path[i], pattern = src$ens_glob, full.names = TRUE)
    if (length(f) == 0L) return(NULL)
    data.frame(
      seed = sd$seed[i],
      dataset = sub(src$ens_glob, "", basename(f)),
      path = f,
      stringsAsFactors = FALSE
    )
  }))

  if (is.null(rows) || nrow(rows) == 0L) return(NULL)
  rows
}


index_per_model <- function(src) {
  sd <- seed_dirs(src$per_model_root)
  if (is.null(sd)) return(NULL)

  rows <- do.call(rbind, lapply(seq_len(nrow(sd)), function(i) {
    ds_dirs <- list.files(sd$path[i], full.names = TRUE)
    ds_dirs <- ds_dirs[file.info(ds_dirs)$isdir]
    if (length(ds_dirs) == 0L) return(NULL)

    do.call(rbind, lapply(ds_dirs, function(dd) {
      f <- list.files(dd, pattern = src$per_model_glob, full.names = TRUE)
      if (length(f) == 0L) return(NULL)
      f <- sort(f)
      data.frame(
        seed = sd$seed[i],
        dataset = basename(dd),
        member = seq_along(f),
        member_name = sub("\\.tsv$", "", basename(f)),
        path = f,
        stringsAsFactors = FALSE
      )
    }))
  }))

  if (is.null(rows) || nrow(rows) == 0L) return(NULL)
  rows
}


stack_across_seeds <- function(paths, seeds) {
  ord <- order(seeds)
  paths <- paths[ord]
  seeds <- seeds[ord]

  ref <- read_props(paths[1])
  rn <- rownames(ref)
  cn <- colnames(ref)

  out <- matrix(NA_real_, nrow = length(ref), ncol = length(paths))
  out[, 1] <- as.vector(ref)

  for (s in seq_along(paths)[-1]) {
    m <- read_props(paths[s])
    if (!all(rn %in% rownames(m)) || !all(cn %in% colnames(m))) return(NULL)
    out[, s] <- as.vector(m[rn, cn, drop = FALSE])
  }

  attr(out, "n_samples") <- length(rn)
  attr(out, "celltypes") <- rep(cn, each = length(rn))
  out
}


stack_across_members <- function(paths) {
  ref <- read_props(paths[1])
  rn <- rownames(ref)
  cn <- colnames(ref)

  out <- matrix(NA_real_, nrow = length(ref), ncol = length(paths))
  out[, 1] <- as.vector(ref)

  for (m in seq_along(paths)[-1]) {
    mm <- read_props(paths[m])
    if (!all(rn %in% rownames(mm)) || !all(cn %in% colnames(mm))) return(NULL)
    out[, m] <- as.vector(mm[rn, cn, drop = FALSE])
  }

  attr(out, "celltypes") <- rep(cn, each = length(rn))
  out
}

row_range <- function(M) {
  if (ncol(M) < 2L) return(rep(NA_real_, nrow(M)))
  if (requireNamespace("matrixStats", quietly = TRUE)) {
    matrixStats::rowMaxs(M, na.rm = TRUE) - matrixStats::rowMins(M, na.rm = TRUE)
  } else {
    apply(M, 1, function(x) diff(range(x, na.rm = TRUE)))
  }
}

subsample_idx <- function(n, cap) {
  if (n <= cap) seq_len(n) else sort(sample.int(n, cap))
}

# ---------------------------------------------------------------------------
# Discover what is available
# ---------------------------------------------------------------------------

log_msg("Scanning method output")

available <- list()

for (key in names(SOURCES)) {
  src <- SOURCES[[key]]

  ens_idx <- index_ensemble(src)
  pm_idx <- index_per_model(src)

  n_ens <- if (is.null(ens_idx)) 0L else nrow(ens_idx)
  n_pm <- if (is.null(pm_idx)) 0L else nrow(pm_idx)
  n_seeds <- if (is.null(ens_idx)) 0L else length(unique(ens_idx$seed))

  log_msg("%-16s ensemble files: %4d | per-model files: %5d | seeds: %2d",
          src$label, n_ens, n_pm, n_seeds)

  if (n_ens == 0L) {
    log_msg("  skipping %s: no ensemble predictions found", src$label)
    next
  }

  if (n_seeds < 2L) {
    log_msg("  skipping %s: fewer than two seeds", src$label)
    next
  }

  k <- if (is.null(pm_idx)) NA_integer_ else length(unique(pm_idx$member))

  if (!is.null(pm_idx)) {
    per_ds <- tapply(pm_idx$member, list(pm_idx$seed, pm_idx$dataset), length)
    if (length(unique(as.vector(per_ds[!is.na(per_ds)]))) > 1L) {
      log_msg("  WARNING: %s has an inconsistent member count across runs",
              src$label)
    }
    log_msg("  %s member files: %s", src$label,
            paste(sort(unique(pm_idx$member_name))[seq_len(min(8L, k))],
                  collapse = ", "))
  }

  available[[key]] <- list(
    label = src$label,
    ens = ens_idx,
    per_model = pm_idx,
    k = k,
    has_per_model = !is.null(pm_idx)
  )

  log_msg("  %s: k = %s, %d dataset(s)", src$label,
          ifelse(is.na(k), "unknown (no per-model output)", k),
          length(unique(ens_idx$dataset)))
}

if (length(available) == 0L) {
  stop("No method has usable multi-seed output.")
}

log_msg("Methods included: %s", paste(names(available), collapse = ", "))


log_msg("Test 1: seed-induced range, ensemble vs single member")

t1_list <- list()

for (key in names(available)) {
  src <- available[[key]]

  datasets <- sort(unique(src$ens$dataset))

  for (ds in datasets) {
    e <- src$ens[src$ens$dataset == ds, , drop = FALSE]
    if (nrow(e) < 2L) next

    ens_mat <- stack_across_seeds(e$path, e$seed)
    if (is.null(ens_mat)) {
      log_msg("  %s / %s: ensemble seeds not aligned, skipping", src$label, ds)
      next
    }

    r_ens <- row_range(ens_mat)
    cts <- attr(ens_mat, "celltypes")
    rm(ens_mat)

    r_single <- rep(NA_real_, length(r_ens))

    if (src$has_per_model) {
      p <- src$per_model[src$per_model$dataset == ds &
                         src$per_model$member == 1L, , drop = FALSE]
      if (nrow(p) >= 2L) {
        single_mat <- stack_across_seeds(p$path, p$seed)
        if (!is.null(single_mat) && nrow(single_mat) == length(r_ens)) {
          r_single <- row_range(single_mat)
        }
        rm(single_mat)
      }
    }

    keep <- subsample_idx(length(r_ens),
                          as.integer(MAX_CELLS_PER_METHOD / length(datasets)))

    t1_list[[length(t1_list) + 1L]] <- data.frame(
      method = src$label,
      k = src$k,
      dataset = ds,
      celltype = cts[keep],
      range_ens = r_ens[keep],
      range_single = r_single[keep],
      stringsAsFactors = FALSE
    )

    gc(verbose = FALSE)
  }

  log_msg("  %s done", src$label)
}

t1 <- do.call(rbind, t1_list)
rm(t1_list); gc(verbose = FALSE)


log_msg("Test 2: within-seed member spread vs across-seed ensemble spread")

t2_list <- list()

for (key in names(available)) {
  src <- available[[key]]

  if (!src$has_per_model || is.na(src$k) || src$k < 2L) {
    log_msg("  %s: no per-model output, skipping Test 2", src$label)
    next
  }

  datasets <- sort(unique(src$ens$dataset))

  for (ds in datasets) {
    e <- src$ens[src$ens$dataset == ds, , drop = FALSE]
    if (nrow(e) < 2L) next

    ens_mat <- stack_across_seeds(e$path, e$seed)
    if (is.null(ens_mat)) next

    r_across <- row_range(ens_mat)
    cts <- attr(ens_mat, "celltypes")
    rm(ens_mat)

    seeds_here <- sort(unique(src$per_model$seed[src$per_model$dataset == ds]))

    within_acc <- matrix(NA_real_, nrow = length(r_across),
                         ncol = length(seeds_here))

    for (i in seq_along(seeds_here)) {
      p <- src$per_model[src$per_model$dataset == ds &
                         src$per_model$seed == seeds_here[i], , drop = FALSE]
      p <- p[order(p$member), , drop = FALSE]
      if (nrow(p) < 2L) next

      mm <- stack_across_members(p$path)
      if (is.null(mm) || nrow(mm) != length(r_across)) next

      within_acc[, i] <- row_range(mm)
      rm(mm)
    }

    r_within <- rowMeans(within_acc, na.rm = TRUE)
    rm(within_acc)

    keep <- subsample_idx(length(r_across),
                          as.integer(MAX_CELLS_PER_METHOD / length(datasets)))

    t2_list[[length(t2_list) + 1L]] <- data.frame(
      method = src$label,
      k = src$k,
      dataset = ds,
      celltype = cts[keep],
      within_seed = r_within[keep],
      across_seed = r_across[keep],
      stringsAsFactors = FALSE
    )

    gc(verbose = FALSE)
  }

  log_msg("  %s done", src$label)
}

t2 <- if (length(t2_list)) do.call(rbind, t2_list) else NULL
rm(t2_list); gc(verbose = FALSE)


summ <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(c(n = 0, mean = NA, median = NA, q25 = NA, q75 = NA))
  c(n = length(x), mean = mean(x), median = median(x),
    q25 = unname(quantile(x, .25)), q75 = unname(quantile(x, .75)))
}

t1_summary <- do.call(rbind, lapply(split(t1, t1$method), function(d) {
  se <- summ(d$range_ens)
  ss <- summ(d$range_single)
  ratio <- if (is.finite(ss["median"]) && is.finite(se["median"]) &&
               se["median"] > 0) ss["median"] / se["median"] else NA_real_
  data.frame(
    method = d$method[1],
    k = d$k[1],
    n = se["n"],
    median_range_ensemble = se["median"],
    median_range_single = ss["median"],
    observed_reduction = ratio,
    predicted_sqrt_k = sqrt(d$k[1]),
    row.names = NULL, stringsAsFactors = FALSE
  )
}))

t2_summary <- if (!is.null(t2)) {
  do.call(rbind, lapply(split(t2, t2$method), function(d) {
    w <- summ(d$within_seed)
    a <- summ(d$across_seed)
    data.frame(
      method = d$method[1],
      k = d$k[1],
      n = w["n"],
      median_within_seed = w["median"],
      median_across_seed = a["median"],
      ratio_within_over_across =
        if (is.finite(a["median"]) && a["median"] > 0)
          w["median"] / a["median"] else NA_real_,
      row.names = NULL, stringsAsFactors = FALSE
    )
  }))
} else NULL

t1_by_ct <- do.call(rbind, lapply(
  split(t1, list(t1$method, t1$celltype), drop = TRUE),
  function(d) data.frame(
    method = d$method[1], celltype = d$celltype[1],
    median_range_ensemble = median(d$range_ens, na.rm = TRUE),
    median_range_single = median(d$range_single, na.rm = TRUE),
    row.names = NULL, stringsAsFactors = FALSE
  )))

cat("\n", strrep("=", 78), "\nTEST 1: SEED-INDUCED RANGE\n",
    strrep("=", 78), "\n", sep = "")
print(t1_summary, row.names = FALSE, digits = 4)

if (!is.null(t2_summary)) {
  cat("\n", strrep("=", 78), "\nTEST 2: WITHIN-SEED vs ACROSS-SEED SPREAD\n",
      strrep("=", 78), "\n", sep = "")
  print(t2_summary, row.names = FALSE, digits = 4)
}

write.csv(t1_summary, file.path(OUT_TAB, paste0(OUT_NAME, "_test1_summary.csv")),
          row.names = FALSE)
write.csv(t1_by_ct, file.path(OUT_TAB, paste0(OUT_NAME, "_test1_by_celltype.csv")),
          row.names = FALSE)
write.csv(t1, file.path(OUT_TAB, paste0(OUT_NAME, "_test1_cellwise.csv")),
          row.names = FALSE)

if (!is.null(t2_summary)) {
  write.csv(t2_summary,
            file.path(OUT_TAB, paste0(OUT_NAME, "_test2_summary.csv")),
            row.names = FALSE)
  write.csv(t2, file.path(OUT_TAB, paste0(OUT_NAME, "_test2_cellwise.csv")),
            row.names = FALSE)
}

log_msg("Tables written to %s", OUT_TAB)


meths <- unname(vapply(available, function(s) s$label, character(1)))
meths <- meths[meths %in% unique(t1$method)]

tag <- function(i) {
  mtext(LETTERS[i], side = 3, adj = 0, line = 0.6, font = 2, cex = CEX_TAG)
}

rot_labels <- function(at, labels, cex) {
  usr <- par("usr")
  text(x = at, y = usr[3] - 0.05 * diff(usr[3:4]),
       labels = labels, srt = 45, adj = 1, xpd = TRUE, cex = cex)
}

styled_box <- function(values, groups, fills, ylab, ref = NULL,
                       boxwex = 0.62, vsep = NULL, labels = NULL,
                       label_at = NULL) {
  keep <- is.finite(values)
  values <- values[keep]
  groups <- droplevels(as.factor(groups[keep]))

  if (!length(values)) { plot.new(); return(invisible(NULL)) }

  bs <- boxplot(values ~ groups, plot = FALSE)
  ylim <- range(bs$stats, na.rm = TRUE)
  if (!all(is.finite(ylim)) || diff(ylim) == 0) ylim <- ylim + c(-0.01, 0.01)
  ylim <- ylim + c(-1, 1) * 0.06 * diff(ylim)
  nb <- ncol(bs$stats)

  plot(NA, xlim = c(0.4, nb + 0.6), ylim = ylim,
       axes = FALSE, xlab = "", ylab = ylab, cex.lab = CEX_LAB)

  at <- pretty(ylim, 6)
  abline(h = at, col = COL_GRID, lwd = 1.1)

  boxplot(values ~ groups, add = TRUE, axes = FALSE,
          col = fills, border = "white", medcol = "white", medlwd = 2.4,
          whiskcol = fills, whisklty = 1, whisklwd = 1.5,
          staplecol = fills, staplelwd = 1.5, staplewex = 0.45,
          boxwex = boxwex, outline = FALSE)

  if (!is.null(ref)) abline(h = ref, col = COL_REF, lwd = 2, lty = 2)
  if (!is.null(vsep)) abline(v = vsep, col = COL_SEP, lwd = 1.8, lty = 2)

  axis(2, at = at, las = 1, cex.axis = CEX_AX,
       col = NA, col.ticks = COL_EDGE, tcl = -0.3)
  box(col = COL_EDGE)

  rot_labels(if (is.null(label_at)) seq_len(nb) else label_at,
             if (is.null(labels)) bs$names else labels, CEX_XLAB)

  invisible(bs)
}

draw_figure <- function() {

  layout_matrix <- if (!is.null(t2)) {
    rbind(c(1, 1, 2, 2),
          c(3, 3, 4, 4),
          c(5, 5, 0, 0))
  } else {
    rbind(c(1, 1, 2, 2),
          c(3, 3, 4, 4))
  }

  layout(layout_matrix)
  par(mgp = c(2.9, 0.8, 0))

  panel <- 1L

  # --- A: ensemble vs single, per method --------------------------------
  par(mar = c(8.5, 5.0, 3.0, 0.8))

  dl <- rbind(
    data.frame(method = t1$method, kind = "ensemble", v = t1$range_ens),
    data.frame(method = t1$method, kind = "single", v = t1$range_single)
  )
  dl <- dl[is.finite(dl$v), ]
  dl$method <- factor(dl$method, levels = meths)
  dl$kind <- factor(dl$kind, levels = c("ensemble", "single"))
  dl <- dl[!is.na(dl$method), ]

  grp <- droplevels(interaction(dl$kind, dl$method, drop = TRUE, sep = "|"))
  present <- levels(grp)

  fills <- ifelse(grepl("^ensemble", present), COL_ENS, COL_SINGLE)

  bl <- paste0(sub("^[^|]+\\|", "", present), "\n",
               ifelse(grepl("^ensemble", present), "ensemble", "single"))

  styled_box(dl$v, grp, fills = fills,
             ylab = "seed-induced range of one prediction",
             boxwex = 0.68, labels = bl)

  legend("topright", c("ensemble mean", "single member"),
         fill = c(COL_ENS, COL_SINGLE), border = NA, bty = "n", cex = 0.9)

  tag(panel); panel <- panel + 1L

  # --- B: observed vs predicted variance reduction ----------------------
  par(mar = c(6.5, 5.0, 3.0, 0.8))

  d <- t1_summary[is.finite(t1_summary$observed_reduction), ]

  if (nrow(d)) {
    d <- d[order(d$method), ]
    at <- seq_len(nrow(d))

    ylim <- range(c(1, d$observed_reduction, d$predicted_sqrt_k),
                  finite = TRUE, na.rm = TRUE)
    ylim <- ylim + c(-1, 1) * 0.15 * diff(ylim)

    plot(NA, xlim = c(0.4, nrow(d) + 0.6), ylim = ylim, axes = FALSE,
         xlab = "", ylab = "variance reduction factor", cex.lab = CEX_LAB)
    abline(h = pretty(ylim, 6), col = COL_GRID, lwd = 1.1)

    # 1 = ensembling gives no reduction at all
    abline(h = 1, col = COL_REF, lwd = 2, lty = 3)

    segments(at, d$observed_reduction, at, d$predicted_sqrt_k,
             col = COL_EDGE, lwd = 1.2)
    points(at, d$predicted_sqrt_k, pch = 24, bg = COL_ENS, cex = 1.6)
    points(at, d$observed_reduction, pch = 21, bg = COL_PT, cex = 1.8)

    axis(2, at = pretty(ylim, 6), las = 1, cex.axis = CEX_AX,
         col = NA, col.ticks = COL_EDGE, tcl = -0.3)
    box(col = COL_EDGE)

    rot_labels(at, sprintf("%s (k = %d)", d$method, d$k), CEX_XLAB)

    legend("topleft",
           c(expression(paste("predicted  ", sqrt(k))),
             "observed (single / ensemble)",
             "no reduction"),
           pch = c(24, 21, NA), pt.bg = c(COL_ENS, COL_PT, NA),
           lty = c(NA, NA, 3), lwd = c(NA, NA, 2), col = c(1, 1, COL_REF),
           bty = "n", cex = 0.85)
  } else {
    plot.new()
    text(0.5, 0.5, "no per-model output available", cex = 1.1)
  }

  tag(panel); panel <- panel + 1L

  # --- C: ECDF of seed-induced range ------------------------------------
  par(mar = c(5.0, 5.0, 3.0, 0.8))

  vals <- c(t1$range_ens, t1$range_single)
  vals <- vals[is.finite(vals) & vals > 0]
  xr <- range(vals, na.rm = TRUE)

  plot(NA, xlim = xr, ylim = c(0, 1), log = "x",
       xlab = "seed-induced range", ylab = "cumulative fraction of cells",
       cex.axis = CEX_AX, cex.lab = CEX_LAB)
  abline(h = seq(0, 1, 0.25), col = COL_GRID, lwd = 1.1)

  ltys <- seq_along(meths)

  for (i in seq_along(meths)) {
    m <- meths[i]

    ve <- t1$range_ens[t1$method == m]
    ve <- ve[is.finite(ve) & ve > 0]
    if (length(ve)) lines(ecdf(ve), col = COL_ENS, lty = ltys[i],
                          lwd = 2.2, do.points = FALSE)

    vs <- t1$range_single[t1$method == m]
    vs <- vs[is.finite(vs) & vs > 0]
    if (length(vs)) lines(ecdf(vs), col = COL_SINGLE, lty = ltys[i],
                          lwd = 2.2, do.points = FALSE)
  }

  legend("bottomright", legend = meths, lty = ltys, lwd = 2.2,
         col = COL_EDGE, bty = "n", cex = 0.85)
  legend("topleft", c("ensemble mean", "single member"),
         lwd = 2.2, col = c(COL_ENS, COL_SINGLE), bty = "n", cex = 0.85)

  tag(panel); panel <- panel + 1L

  # --- D: per-cell-type median, ensemble vs single ----------------------
  par(mar = c(8.5, 5.0, 3.0, 0.8))

  d <- t1_by_ct[is.finite(t1_by_ct$median_range_single), ]

  if (nrow(d)) {
    d <- d[order(d$method, d$celltype), ]
    at <- seq_len(nrow(d))

    ylim <- range(c(d$median_range_ensemble, d$median_range_single),
                  finite = TRUE)
    ylim <- ylim + c(-1, 1) * 0.08 * diff(ylim)

    plot(NA, xlim = c(0.4, nrow(d) + 0.6), ylim = ylim, axes = FALSE,
         xlab = "", ylab = "median seed-induced range", cex.lab = CEX_LAB)
    abline(h = pretty(ylim, 6), col = COL_GRID, lwd = 1.1)

    segments(at, d$median_range_ensemble, at, d$median_range_single,
             col = COL_EDGE, lwd = 1.2)
    points(at, d$median_range_ensemble, pch = 21, bg = COL_ENS, cex = 1.3)
    points(at, d$median_range_single, pch = 21, bg = COL_SINGLE, cex = 1.3)

    cnt <- as.integer(table(factor(d$method, levels = unique(d$method))))
    if (length(cnt) > 1L) {
      abline(v = head(cumsum(cnt), -1) + 0.5, col = COL_SEP, lwd = 1.8, lty = 2)
    }

    axis(2, at = pretty(ylim, 6), las = 1, cex.axis = CEX_AX,
         col = NA, col.ticks = COL_EDGE, tcl = -0.3)
    box(col = COL_EDGE)
    rot_labels(at, d$celltype, CEX_XLAB)

    legend("topright", c("ensemble mean", "single member"),
           pt.bg = c(COL_ENS, COL_SINGLE), pch = 21, bty = "n", cex = 0.9)
  } else {
    plot.new()
    text(0.5, 0.5, "no per-model output available", cex = 1.1)
  }

  tag(panel); panel <- panel + 1L

  # --- E: Test 2, within-seed vs across-seed ----------------------------
  if (!is.null(t2)) {
    par(mar = c(8.5, 5.0, 3.0, 0.8))

    dl2 <- rbind(
      data.frame(method = t2$method, kind = "within", v = t2$within_seed),
      data.frame(method = t2$method, kind = "across", v = t2$across_seed)
    )
    dl2 <- dl2[is.finite(dl2$v), ]
    dl2$kind <- factor(dl2$kind, levels = c("within", "across"))

    grp2 <- droplevels(interaction(dl2$kind, dl2$method, drop = TRUE, sep = "|"))
    present2 <- levels(grp2)
    fills2 <- ifelse(grepl("^within", present2), COL_SINGLE, COL_ENS)

    bl2 <- paste0(sub("^[^|]+\\|", "", present2), "\n",
                  ifelse(grepl("^within", present2), "within seed", "across seeds"))

    styled_box(dl2$v, grp2, fills = fills2,
               ylab = "spread of one prediction",
               boxwex = 0.68, labels = bl2)

    legend("topright", c("across members, fixed seed", "across seeds, ensemble"),
           fill = c(COL_SINGLE, COL_ENS), border = NA, bty = "n", cex = 0.85)

    tag(panel)
  }

  layout(1)
}

pdf_path <- file.path(OUT_FIG, paste0(OUT_NAME, ".pdf"))
tif_path <- file.path(OUT_FIG, paste0(OUT_NAME, ".tif"))

pdf(pdf_path, width = FIG_W, height = FIG_H, useDingbats = FALSE)
draw_figure()
dev.off()

log_msg("wrote %s (%.1f MB)", pdf_path, file.info(pdf_path)$size / 1024^2)

ragg::agg_tiff(
  filename = tif_path,
  width = FIG_W,
  height = FIG_H,
  units = "in",
  res = FIG_DPI,
  compression = "lzw",
  background = "white"
)
draw_figure()
dev.off()

if (!file.exists(tif_path) || file.info(tif_path)$size == 0) {
  stop("ragg::agg_tiff produced no output at ", tif_path)
}

log_msg("wrote %s (%.1f MB)", tif_path, file.info(tif_path)$size / 1024^2)

log_msg("Figures written to %s", OUT_FIG)
log_msg("Methods included: %s", paste(meths, collapse = ", "))
log_msg("Done.")