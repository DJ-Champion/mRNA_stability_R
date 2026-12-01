# =============================================================================
# Ultrafolders: exploratory plots of Alu content, region z and the miRNA hits
# =============================================================================
# QC / exploratory figures (PLOTTING_GUIDE.md §2: base 11, PNG only) behind
# the ultrafolder GO / miRNA discussion of 2026-11-27:
#
#   1. mRNA z by Alu class: the extreme tail is mostly inverted 3' UTR Alu pairs.
#   2. mRNA z vs 3' UTR z by Alu class: pair transcripts fold within the 3' UTR;
#      the others are low at the whole-mRNA level only.
#   3. Region z by GC(CDS) - GC(3' UTR) decile, no inverted pair: the
#      whole-mRNA shuffle mixes GC-rich and AT-rich domains (region z flat).
#   4. Inverted-pair dose and geometry vs 3' UTR z.
#   5. miRNA hits vs how Alu-like the seed site is.
#   6. miRNA hit counts by background.
#   7. Seed GC of the miRNA hits.
#
# Transcript level (one canonical transcript per gene), default UTR filters,
# rows without an mRNA z dropped. Alu classes from load_alu() (cache v22):
#   inverted pair  alu_inverted_pairs_3utr > 0
#   Alu, no pair   alu_count_3utr > 0, no inverted pair
#   no 3' UTR Alu  alu_count_3utr == 0
#
# Needs data/outputs/go_enrichment/mirna/ (g:Profiler runs and seed-site
# counts, README.txt there) for figures 5-7; they are skipped without it.
#
# Usage (from the repo root):  Rscript analysis/structure/ultrafolder_explore.R
# Writes data/outputs/go_enrichment/explore/ux_<n>_<name>.png
# =============================================================================

suppressPackageStartupMessages({
  source("R/load_all.R")
  library(ggplot2)
  library(patchwork)
})

UX_OUT       <- file.path(OUTPUT_DIR, "go_enrichment", "explore")
UX_MIRNA     <- file.path(OUTPUT_DIR, "go_enrichment", "mirna")
UX_Z         <- -5                 # ultrafolder threshold (mRNA z <=)
UX_BASE_SIZE <- 11
UX_CLASSES   <- c("no 3' UTR Alu", "Alu, no pair", "inverted pair")
UX_CLASS_COL <- setNames(c("grey55", "#E69F00", "#CC79A7"), UX_CLASSES)
UX_REGIONS   <- c("mrna", "5utr", "cds", "3utr", "utrpair")


ux_theme <- function(base_size = UX_BASE_SIZE)
  theme_bw(base_size = base_size) +
  theme(plot.title = element_text(face = "bold", hjust = 0, size = base_size + 2),
        strip.text = element_text(face = "bold", size = base_size),
        panel.grid.minor = element_blank(),
        legend.position = "bottom")

ux_save <- function(p, name, width, height) {
  path <- file.path(UX_OUT, paste0(name, ".png"))
  ggsave(path, p, width = width, height = height, units = "mm", dpi = 300)
  message("  wrote ", path)
}

# x = 0 on a log10 x axis (log10(0) = -Inf); -Inf there gives NaN.
ux_stat <- function(label, x = -Inf) annotate("text", x = x, y = Inf, label = label,
                                              hjust = -0.08, vjust = 1.6, size = UX_BASE_SIZE * 0.3)

ux_n <- function(n) formatC(n, big.mark = ",", format = "d")


#' Transcript table with the Alu class and the CDS - 3' UTR GC difference.
ux_data <- function() {
  x <- build_dataset("human")
  x <- x[!is.na(x$rnafold_zscore_mrna) & !is.na(x$alu_count_3utr), ]
  x$alu_class <- factor(ifelse(x$alu_inverted_pairs_3utr > 0, UX_CLASSES[3],
                        ifelse(x$alu_count_3utr > 0, UX_CLASSES[2], UX_CLASSES[1])),
                        levels = UX_CLASSES)
  x$gc_diff <- x$gc_content_cds - x$gc_content_3utr
  x$ultra <- x$rnafold_zscore_mrna <= UX_Z
  x
}


# --- 1. mRNA z by Alu class ---------------------------------------------------
ux_fig_z_by_class <- function(x) {
  brk <- seq(floor(min(x$rnafold_zscore_mrna)), ceiling(max(x$rnafold_zscore_mrna)) + 1, by = 1)
  x$bin <- cut(x$rnafold_zscore_mrna, brk, right = FALSE)
  mids <- head(brk, -1) + 0.5
  share <- as.data.frame(prop.table(table(x$bin, x$alu_class), 1))
  names(share) <- c("bin", "alu_class", "share")
  share$z <- mids[as.integer(share$bin)]
  share$n <- as.vector(table(x$bin))[as.integer(share$bin)]
  share <- share[share$n >= 10, ]

  tail_tab <- table(x$alu_class[x$ultra])
  lab <- sprintf("z ≤ %d: %s transcripts; %.0f%% inverted pair, %.0f%% Alu without pair",
                 UX_Z, ux_n(sum(x$ultra)), 100 * tail_tab[[3]] / sum(tail_tab),
                 100 * tail_tab[[2]] / sum(tail_tab))
  xr <- range(brk)
  a <- ggplot(x, aes(rnafold_zscore_mrna, colour = alu_class)) +
    geom_freqpoly(binwidth = 1, boundary = 0, linewidth = 0.6) +
    geom_vline(xintercept = UX_Z, colour = "grey20", linewidth = 0.3, linetype = "dashed") +
    scale_colour_manual(values = UX_CLASS_COL, guide = "none") +   # the fill legend below serves both
    scale_y_continuous(trans = "log1p", breaks = c(0, 1, 10, 100, 1000)) +
    coord_cartesian(xlim = xr) +
    ux_stat(lab) +
    labs(x = "mRNA MFE z-score", y = "Transcripts (log scale)",
         title = "MFE z-score by Alu state")
  b <- ggplot(share, aes(z, share, fill = alu_class)) +
    geom_col(width = 1, colour = NA) +
    geom_vline(xintercept = UX_Z, colour = "grey20", linewidth = 0.3, linetype = "dashed") +
    scale_fill_manual(values = UX_CLASS_COL, name = NULL) +
    scale_y_continuous(labels = scales::percent) +
    coord_cartesian(xlim = xr) +
    labs(x = "mRNA MFE z-score (1-unit bins with ≥ 10 transcripts)", y = "Share of bin")
  (a / b + plot_layout(guides = "collect")) & ux_theme()
}


# --- 2. mRNA z vs 3' UTR z ------------------------------------------------------
ux_fig_mrna_vs_utr <- function(x) {
  d <- x[!is.na(x$rnafold_zscore_3utr), ]
  st <- do.call(rbind, lapply(split(d, d$alu_class), function(s) data.frame(
    alu_class = s$alu_class[1],
    label = sprintf("n = %s\nmRNA z ≤ %d: %s\n  of which 3' UTR z ≤ %d: %.0f%%", ux_n(nrow(s)), UX_Z,
                    ux_n(sum(s$ultra)), UX_Z,
                    100 * mean(s$rnafold_zscore_3utr[s$ultra] <= UX_Z)))))
  ggplot(d, aes(rnafold_zscore_mrna, rnafold_zscore_3utr)) +
    geom_hex(bins = 60) +
    geom_abline(colour = "grey40", linetype = "dashed", linewidth = 0.4) +
    geom_hline(yintercept = UX_Z, colour = "grey20", linewidth = 0.3) +
    geom_vline(xintercept = UX_Z, colour = "grey20", linewidth = 0.3) +
    geom_text(data = st, aes(x = -Inf, y = Inf, label = label), hjust = -0.05, vjust = 1.2,
              size = UX_BASE_SIZE * 0.27, lineheight = 0.9) +
    facet_wrap(~alu_class) +
    scale_fill_viridis_c(trans = "log10", name = "Count") +
    labs(x = "mRNA MFE z-score (whole mRNA shuffled)", y = "3' UTR MFE z-score (3' UTR shuffled)",
         title = "mRNA vs 3' UTR MFE z-score") +
    ux_theme()
}


# --- 3. Region z by CDS - 3' UTR GC difference decile ----------------------
ux_fig_gc_diff <- function(x) {
  d <- x[x$alu_class != UX_CLASSES[3] & !is.na(x$gc_diff), ]
  d$decile <- cut(d$gc_diff, stats::quantile(d$gc_diff, 0:10 / 10),
                  include.lowest = TRUE, labels = 1:10)
  long <- do.call(rbind, lapply(UX_REGIONS, function(r) {
    v <- d[[paste0("rnafold_zscore_", r)]]
    do.call(rbind, lapply(split(seq_len(nrow(d)), d$decile), function(i) {
      q <- stats::quantile(v[i], c(0.25, 0.5, 0.75), na.rm = TRUE)
      data.frame(region = r, decile = as.integer(d$decile[i[1]]),
                 q25 = q[[1]], med = q[[2]], q75 = q[[3]])
    }))
  }))
  long$region <- factor(long$region, UX_REGIONS)
  rho <- vapply(UX_REGIONS, function(r) stats::cor(d[[paste0("rnafold_zscore_", r)]], d$gc_diff,
                                                    method = "spearman", use = "complete"), numeric(1))
  rlab <- sprintf("%s (ρ = %.2f)", REGION_DISPLAYS[UX_REGIONS], rho)
  cut_lab <- tapply(d$gc_diff, d$decile, function(v) sprintf("%.2f", stats::median(v)))
  a <- ggplot(long, aes(decile, med, colour = region, shape = region)) +
    geom_hline(yintercept = 0, colour = "grey20", linewidth = 0.3) +
    geom_linerange(aes(ymin = q25, ymax = q75), position = position_dodge(0.6), linewidth = 0.4) +
    geom_point(position = position_dodge(0.6), size = 1.8) +
    geom_line(aes(group = region), position = position_dodge(0.6), linewidth = 0.3) +
    scale_colour_manual(values = REGION_COLOURS[UX_REGIONS], labels = rlab, name = NULL) +
    scale_shape_manual(values = REGION_SHAPES[UX_REGIONS], labels = rlab, name = NULL) +
    scale_x_continuous(breaks = 1:10, labels = paste0(1:10, "\n", cut_lab)) +
    guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
    labs(x = "Decile of GC(CDS) − GC(3' UTR)  (decile median below)",
         y = "MFE z-score (median, IQR)",
         title = "MFE z-score by CDS–3' UTR GC difference",
         subtitle = sprintf("%s transcripts without an inverted 3' UTR Alu pair; ρ = Spearman correlation",
                            ux_n(nrow(d))))
  sh <- aggregate(ultra ~ decile, d, mean)
  b <- ggplot(sh, aes(as.integer(decile), ultra)) +
    geom_col(fill = REGION_COLOURS[["mrna"]], width = 0.7) +
    scale_x_continuous(breaks = 1:10) +
    scale_y_continuous(labels = scales::percent) +
    labs(x = "GC-difference decile", y = sprintf("mRNA z ≤ %d", UX_Z))
  (a / b + plot_layout(heights = c(3, 1.2))) & ux_theme()
}


# --- 4. Inverted-pair dose and geometry ------------------------------------------
ux_fig_pairs <- function(x) {
  d <- x[!is.na(x$rnafold_zscore_3utr), ]
  d$pairs <- cut(d$alu_inverted_pairs_3utr, c(-Inf, 0, 1, 2, 5, 10, 30, Inf),
                 labels = c("0", "1", "2", "3–5", "6–10", "11–30", ">30"))
  nlab <- as.data.frame(table(d$pairs)); names(nlab) <- c("pairs", "n")
  a <- ggplot(d, aes(pairs, rnafold_zscore_3utr)) +
    geom_hline(yintercept = 0, colour = "grey20", linewidth = 0.3) +
    geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3, fill = UX_CLASS_COL[[3]], alpha = 0.5) +
    geom_text(data = nlab, aes(y = Inf, label = paste0("n=", ux_n(n))), vjust = 1.5,
              size = UX_BASE_SIZE * 0.25) +
    labs(x = "Inverted Alu pairs in the 3' UTR", y = "3' UTR MFE z-score",
         title = "3' UTR MFE z-score and inverted Alu pairs")
  p <- d[d$alu_inverted_pairs_3utr > 0 & !is.na(d$alu_pair_gap_3utr), ]
  rho <- stats::cor(p$alu_pair_gap_3utr, p$rnafold_zscore_3utr, method = "spearman")
  b <- ggplot(p, aes(alu_pair_gap_3utr + 1, rnafold_zscore_3utr)) +
    geom_point(alpha = 0.3, size = 0.8, shape = 16, colour = UX_CLASS_COL[[3]]) +
    geom_smooth(method = "loess", span = 0.75, se = FALSE, colour = "steelblue", linewidth = 0.6) +
    scale_x_log10(labels = scales::label_comma()) +
    ux_stat(sprintf("Spearman ρ = %.2f\nn = %s", rho, ux_n(nrow(p))), x = 0) +
    labs(x = "Smallest gap between pair members (nt + 1, log)", y = "3' UTR MFE z-score")
  rho2 <- stats::cor(d$alu_frac_3utr, d$rnafold_zscore_3utr, method = "spearman", use = "complete")
  c <- ggplot(d[d$alu_count_3utr > 0, ], aes(alu_frac_3utr, rnafold_zscore_3utr, colour = alu_class)) +
    geom_point(alpha = 0.3, size = 0.8, shape = 16) +
    scale_colour_manual(values = UX_CLASS_COL, name = NULL) +
    annotate("text", x = Inf, y = -Inf, hjust = 1.05, vjust = -0.5, size = UX_BASE_SIZE * 0.3,
             label = sprintf("Spearman ρ = %.2f (all 3' UTRs)\nshown: %s with any 3' UTR Alu", rho2,
                             ux_n(sum(d$alu_count_3utr > 0)))) +
    labs(x = "Fraction of the 3' UTR that is Alu", y = "3' UTR MFE z-score")
  (a / (b | c)) & ux_theme()
}


# --- 5 to 7. miRNA hits ----------------------------------------------------------
ux_mirna <- function() {
  f <- file.path(UX_MIRNA, c("mirna_hits_vs_alu_seed.tsv", "seed_sites.tsv"))
  if (!all(file.exists(f))) return(NULL)
  w  <- utils::read.delim(f[1])
  sd <- utils::read.delim(f[2])
  key <- tolower(sd$mirna); key0 <- sub("-[35]p$", "", key)
  gc <- nchar(gsub("[AU]", "", sd$seed)) / 7
  w$seed_gc <- vapply(w$term_name, function(t) {
    i <- which(key == t); if (!length(i)) i <- which(key0 == t); mean(gc[i]) }, numeric(1))
  w$status <- factor(ifelse(!w$significant.B_tested_bg %in% TRUE, "not significant",
                     ifelse(w$significant.C_nonrep_tested %in% TRUE, "survives pair removal",
                            "lost on pair removal")),
                     levels = c("not significant", "lost on pair removal", "survives pair removal"))
  w
}

UX_STATUS_COL   <- c(`not significant` = "grey70", `lost on pair removal` = "#CC79A7",
                     `survives pair removal` = "#0072B2")
UX_STATUS_SHAPE <- c(`not significant` = 16, `lost on pair removal` = 17, `survives pair removal` = 15)

ux_fig_mirna_alu <- function(w) {
  w$mlp <- -log10(pmax(w$p_value.B_tested_bg, 1e-300))
  tab <- table(w$status, w$alu_derived)
  lab <- sprintf("Alu-matching seeds (site in ≥ 10%% of 3' UTR Alus):\n  %d of %d hits; %d survive pair removal",
                 sum(w$alu_derived & w$status != "not significant"),
                 sum(w$status != "not significant"),
                 sum(w$alu_derived & w$status == "survives pair removal"))
  top <- w[w$status != "not significant", ]
  top <- top[order(-top$mlp), ][1:10, ]
  ggplot(w, aes(prev, mlp, colour = status, shape = status)) +
    geom_vline(xintercept = 0.10, colour = "grey40", linetype = "dashed", linewidth = 0.4) +
    geom_point(data = w[w$status == "not significant", ], alpha = 0.4, size = 0.8) +
    geom_point(data = w[w$status != "not significant", ], alpha = 0.7, size = 1.2) +
    ggrepel::geom_text_repel(data = top, aes(label = term_name), size = UX_BASE_SIZE * 0.25,
                             colour = "grey20", min.segment.length = 0, seed = 42, max.overlaps = 20) +
    scale_x_continuous(labels = scales::percent) +
    scale_colour_manual(values = UX_STATUS_COL, name = NULL) +
    scale_shape_manual(values = UX_STATUS_SHAPE, name = NULL) +
    ux_stat(lab) +
    labs(x = "3' UTR Alu elements containing the miRNA's 7mer-m8 site",
         y = "−log10 p (g:Profiler, tested-gene background)",
         title = "miRNA enrichment vs seed sites in Alu",
         subtitle = sprintf("%s miRNAs (g:Profiler, miRTarBase); ultrafolders = mRNA z ≤ %d",
                            ux_n(nrow(w)), UX_Z)) +
    ux_theme()
}

# Background x gene set grid: g:Profiler run name per cell.
UX_BG_GRID <- data.frame(
  background = rep(c("g:Profiler default", "Our tested genes", "Normal folders (|z| ≤ 2)"), each = 3),
  genes = rep(c("All genes", "Inverted-pair genes removed", "All 3' UTR Alu genes removed"), 3),
  run = c("A_default_bg", "G_nonrep_default", "H_nonalu3_default",
          "B_tested_bg", "C_nonrep_tested", "F_nonalu3_tested",
          "D_mid_bg", "E_nonrep_mid_bg", "I_nonalu3_mid_bg"))
UX_GENES_COL <- c(`All genes` = "#CC79A7", `Inverted-pair genes removed` = "#0072B2",
                  `All 3' UTR Alu genes removed` = "#56B4E9")

ux_fig_mirna_backgrounds <- function(g) {
  bars <- UX_BG_GRID
  bars$n <- vapply(bars$run, function(r) sum(g$significant[g$run == r & g$source == "MIRNA"]), integer(1))
  bars$background <- factor(bars$background, levels = rev(unique(bars$background)))
  bars$genes <- factor(bars$genes, levels = names(UX_GENES_COL))
  dodge <- position_dodge(width = 0.8, reverse = TRUE)
  ggplot(bars, aes(n, background, fill = genes, group = genes)) +
    geom_col(width = 0.75, position = dodge) +
    geom_text(aes(label = ux_n(n)), position = dodge, hjust = -0.15, size = UX_BASE_SIZE * 0.27) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
    scale_fill_manual(values = UX_GENES_COL, name = NULL) +
    guides(fill = guide_legend(nrow = 1)) +
    labs(x = "Significant miRNA terms (g:SCS < 0.05)", y = "Background",
         title = "miRNA terms by background") +
    ux_theme() + theme(panel.grid.major.y = element_blank(),
                       plot.margin = margin(5.5, 14, 5.5, 5.5))   # room for the last x tick label
}

ux_fig_mirna_seed_gc <- function(w) {
  levels(w$status) <- sub(" pair", "\npair", levels(w$status))
  names(UX_STATUS_COL) <- levels(w$status)
  ggplot(w, aes(status, seed_gc, fill = status)) +
    geom_violin(scale = "width", colour = NA, alpha = 0.6) +
    geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white") +
    scale_fill_manual(values = UX_STATUS_COL, guide = "none") +
    scale_y_continuous(labels = scales::percent) +
    labs(x = NULL, y = "Seed GC content (miRNA nt 2–8)", title = "Seed GC of miRNA terms") +
    ux_theme()
}


if (sys.nframe() == 0 || identical(environment(), globalenv())) {
  grDevices::pdf(NULL)   # nothing may write Rplots.pdf
  dir.create(UX_OUT, recursive = TRUE, showWarnings = FALSE)
  x <- ux_data()
  message("Transcripts: ", nrow(x), "; mRNA z <= ", UX_Z, ": ", sum(x$ultra))
  ux_save(ux_fig_z_by_class(x),  "ux_1_z_by_alu_class",       180, 170)
  ux_save(ux_fig_mrna_vs_utr(x), "ux_2_mrna_vs_3utr_z",       240, 110)
  ux_save(ux_fig_gc_diff(x), "ux_3_region_z_gc_diff", 200, 170)
  ux_save(suppressMessages(ux_fig_pairs(x)), "ux_4_inverted_pairs", 200, 180)
  w <- ux_mirna()
  if (is.null(w)) {
    message("No miRNA tables in ", UX_MIRNA, "; figures 5-7 skipped")
  } else {
    ux_save(ux_fig_mirna_alu(w),         "ux_5_mirna_vs_alu_seed",  200, 150)
    g <- utils::read.delim(file.path(UX_MIRNA, "gost_all_runs.tsv"))
    ux_save(ux_fig_mirna_backgrounds(g), "ux_6_mirna_backgrounds", 190, 120)
    ux_save(ux_fig_mirna_seed_gc(w),     "ux_7_mirna_seed_gc",      110, 100)
  }
}
