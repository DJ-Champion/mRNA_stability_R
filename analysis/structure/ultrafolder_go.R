# =============================================================================
# GO enrichment of ultrafolders: confound checks, ORA and GSEA
# =============================================================================
# Ultrafolders are transcripts whose spliced-mRNA MFE z-score (default
# rnafold_zscore_mrna) is at or below a threshold (default -5). A g:Profiler
# ORA of the human z < -5 set returned no GO terms and hundreds of
# Alu-associated miRNA hits, which points at repeats (inverted Alu pairs in
# the 3' UTR) and 3' UTR length rather than function. So this script:
#
#   1. Confound diagnostics. Fisher's exact test for each repeat column
#      (ultrafolder vs the rest), Wilcoxon rank-sum for each length column.
#   2. ORA (enrichGO) of the ultrafolders against the TESTED genes only, never
#      the whole OrgDb, for BP, MF and CC.
#   3. GSEA (gseGO) on the full z-score ranking, no threshold.
#
# Both 2 and 3 run on two strata: `all`, and `non_repeat` (genes flagged by
# the FIRST --repeat_col removed from the query AND the universe, so the
# background matches the tested population). Length is not controlled in
# either stratum; the diagnostics say how large that bias is.
#
# SIGN CONVENTION. The GSEA ranking is the z-score sorted decreasing, so the
# ultrafolders sit at the bottom: NES < 0 means the term is shifted towards
# the ultrafolder (low-z) tail, NES > 0 towards the poorly folded tail.
#
# REPEATS. The Alu columns come with build_dataset() (load_alu(), cache v22).
# A repeat column counts as "has the repeat" when > 0:
#   alu_inverted_pairs_3utr  oppositely oriented Alu pairs in the 3' UTR
#                            (orientation only: it does not say they pair)
#   alu_count_3utr           Alus in the 3' UTR
#   alu_count_mrna           exonic Alus, any region
#
# One gene, one row: IDs are version-stripped (ENSEMBL / REFSEQ) and isoforms
# collapse to the one with the lowest z, which keeps its repeat and length
# values.
#
# Zero hits are a result, not an error: every table is written (header-only
# when empty), and simplify() and the plots are skipped when there is nothing
# to simplify or draw. *_all.tsv tables hold every tested term, significant or
# not, so the near misses can be read when nothing passes.
#
# Species: human by default (the project is human-only, see ANALYSIS_SPECIES).
# With --input, mouse or bovine tables work too through GO_ORGDB; their
# OrgDb package must be installed. No cross-species consensus is built.
#
# Usage (from the repo root):
#   Rscript analysis/structure/ultrafolder_go.R
#   Rscript analysis/structure/ultrafolder_go.R --threshold=-5,-3,-2 --poor
#   Rscript analysis/structure/ultrafolder_go.R --input=my_table.tsv \
#       --id_col=ensembl_gene_id --zscore_col=mfe_zscore \
#       --repeat_col=alu_overlap --utr3_col=utr3_length
# Negative thresholds need the `=` form: getopt reads a bare `-5` as a flag.
#
# Writes under --outdir (default data/outputs/go_enrichment/):
#   tables/<species>_<stratum>_confound_diagnostics.tsv
#   tables/<species>_<stratum>_<set>_<ont>_ORA_{all,raw,simplified}.tsv
#   tables/<species>_<stratum>_<ont>_GSEA_{all,raw,simplified}.tsv
#   tables/<species>_term_counts.tsv
#   rds/    the enrichResult / gseaResult objects (every tested term)
#   plots/  dotplots, enrichment maps, ridgeplots (PDF + PNG)
#   logs/   go_enrichment_<timestamp>.log, with sessionInfo()
# <set> is zle<threshold> for ultrafolders, zge<|threshold|> for --poor.
# =============================================================================

if (!exists("build_dataset")) source("R/load_all.R")

suppressPackageStartupMessages({
  library(optparse)
  library(ggplot2)
  library(clusterProfiler)
  library(enrichplot)
})

GO_ORGDB      <- c(human = "org.Hs.eg.db", mouse = "org.Mm.eg.db",
                   bovine = "org.Bt.eg.db")
GO_ONTOLOGIES <- c("BP", "MF", "CC")
GO_P_CUTOFF   <- 0.05             # BH-adjusted p, ORA and GSEA
GO_Q_CUTOFF   <- 0.10             # q-value, ORA only
GO_GSEA_SIZE  <- c(15L, 500L)     # gseGO minGSSize, maxGSSize
GO_MIN_QUERY  <- 10L              # fewer query genes: ORA skipped (2 genes can
                                  # "hit" dozens of small terms at BH p < 0.05)
GO_SEED       <- 42L
GO_TIE_EPS    <- 1e-9             # tie-breaking offset in the GSEA ranking
# Doubles, not integers: ridgeplot() tests inherits(showCategory, "numeric"),
# which 15L fails, and it then silently falls back to the first 10 terms.
GO_SHOW       <- 15               # terms in a dotplot / ridgeplot
GO_EMAP_SHOW  <- 30               # terms in an enrichment map
GO_BASE_SIZE  <- 11               # exploratory figures (PLOTTING_GUIDE.md §2)
GO_LABEL_WRAP <- 50L              # characters per line in term labels
GO_ROW_MM     <- 11               # figure height per term, mm (multi-line labels)

# Header for a table with no result object at all (enrichGO returned NULL).
GO_ORA_COLS  <- c("ID", "Description", "GeneRatio", "BgRatio", "RichFactor",
                  "FoldEnrichment", "zScore", "pvalue", "p.adjust", "qvalue",
                  "geneID", "Count")
GO_GSEA_COLS <- c("ID", "Description", "setSize", "enrichmentScore", "NES",
                  "pvalue", "p.adjust", "qvalue", "rank", "leading_edge",
                  "core_enrichment")


# --- CLI ---------------------------------------------------------------------

go_option_list <- function() list(
  make_option(c("-i", "--input"), default = "",
              help = paste("CSV/TSV file, or a directory of <species>.csv/.tsv.",
                           "Empty (default): build_dataset(<species>).")),
  make_option(c("-o", "--outdir"), default = file.path(OUTPUT_DIR, "go_enrichment"),
              help = "Output directory [default %default]"),
  make_option(c("-s", "--species"), default = "human",
              help = paste0("One of ", paste(names(GO_ORGDB), collapse = ", "),
                            ", or all [default %default]")),
  make_option(c("-z", "--zscore_col"), default = "rnafold_zscore_mrna",
              help = "MFE z-score column [default %default]"),
  make_option(c("-g", "--id_col"), default = "gene_id",
              help = "Gene identifier column [default %default]"),
  make_option(c("-k", "--keytype"), default = "ENSEMBL",
              help = "OrgDb keytype: ENSEMBL, SYMBOL, ENTREZID or REFSEQ [default %default]"),
  make_option(c("-t", "--threshold"), default = "-5",
              help = "Ultrafolder z threshold(s), z <= t; comma-separated [default %default]"),
  make_option("--repeat_col", default = "alu_inverted_pairs_3utr,alu_count_3utr,alu_count_mrna",
              help = paste("Repeat column(s), logical or count; the FIRST defines",
                           "the non_repeat stratum [default %default]")),
  make_option("--utr3_col", default = "length_3utr,length_mrna",
              help = "Length column(s) for the length-bias test [default %default]"),
  make_option("--stratify_repeats", type = "logical", default = NA,
              help = "Also run the non_repeat stratum [default: TRUE if a repeat column exists]"),
  make_option("--simplify_cutoff", type = "double", default = 0.7,
              help = "simplify() semantic similarity cutoff [default %default]"),
  make_option("--poor", action = "store_true", default = FALSE,
              help = "Also run ORA on poor folders, z >= |threshold|"),
  make_option("--no_gsea", action = "store_true", default = FALSE,
              help = "Skip GSEA"),
  make_option("--no_plots", action = "store_true", default = FALSE,
              help = "Skip figures")
)

go_split <- function(x) {
  x <- trimws(strsplit(x, ",", fixed = TRUE)[[1]])
  x[nzchar(x)]
}


# --- Logging -----------------------------------------------------------------

.go_env <- new.env()

go_log_open <- function(dir) {
  .go_env$file <- file.path(dir, sprintf("go_enrichment_%s.log",
                                         format(Sys.time(), "%Y%m%d_%H%M%S")))
  file.create(.go_env$file)
  .go_env$file
}

go_log <- function(...) {
  msg <- paste0(...)
  message(msg)
  if (!is.null(.go_env$file)) cat(msg, "\n", file = .go_env$file, append = TRUE, sep = "")
}


# --- Input -------------------------------------------------------------------

#' The input table for one species: build_dataset(species) when `input` is
#' empty, else a CSV/TSV file, or the <species>.csv/.tsv in a directory.
go_read_input <- function(input, species) {
  if (!nzchar(input)) {
    if (!species %in% names(SPECIES_CONFIG))
      stop("No --input and '", species, "' is not in SPECIES_CONFIG", call. = FALSE)
    return(as.data.frame(build_dataset(species)))
  }
  path <- input
  if (dir.exists(input)) {
    path <- list.files(input, pattern = paste0("^", species, "\\.(csv|tsv|txt)$"),
                       full.names = TRUE)
    if (length(path) != 1L)
      stop("Expected one ", species, ".csv/.tsv/.txt in ", input, call. = FALSE)
  }
  if (!file.exists(path)) stop("Input not found: ", path, call. = FALSE)
  sep <- if (grepl("\\.csv$", path, ignore.case = TRUE)) "," else "\t"
  utils::read.delim(path, sep = sep, stringsAsFactors = FALSE, check.names = FALSE)
}


#' One row per gene: `gene` (version-stripped for ENSEMBL / REFSEQ), `z`, and
#' the `carry` columns of the lowest-z isoform. Stops if `id_col` or `z_col`
#' is missing or `z_col` is not numeric.
go_prepare <- function(df, id_col, z_col, keytype, carry = character()) {
  for (col in c(id_col, z_col))
    if (!col %in% names(df)) stop("Column not in input: ", col, call. = FALSE)
  if (!is.numeric(df[[z_col]]))
    stop("--zscore_col '", z_col, "' is not numeric", call. = FALSE)
  ids  <- as.character(df[[id_col]])
  keep <- !is.na(ids) & nzchar(ids) & !is.na(df[[z_col]])
  d <- data.frame(gene = ids[keep], z = df[[z_col]][keep],
                  df[keep, carry, drop = FALSE], check.names = FALSE)
  if (keytype %in% c("ENSEMBL", "REFSEQ")) d$gene <- sub("\\.[0-9]+$", "", d$gene)
  d <- d[order(d$gene, d$z), ]
  dup <- duplicated(d$gene)
  list(data = d[!dup, ], n_input = nrow(df), n_dropped = sum(!keep),
       n_collapsed = sum(dup))
}


#' OrgDb object for a species, or a clear error if its package is missing.
go_orgdb <- function(species) {
  pkg <- GO_ORGDB[[species]]
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(pkg, " is not installed: BiocManager::install(\"", pkg, "\")", call. = FALSE)
  getExportedValue(pkg, pkg)
}


# --- Confound diagnostics ----------------------------------------------------

#' Ultrafolders (z <= threshold) vs the rest of `d`: Fisher's exact test per
#' repeat column (proportion with the repeat, odds ratio, 95% CI) and Wilcoxon
#' rank-sum per length column (median, IQR, ratio of medians). One row per
#' test; NA rows are left out of that test only.
go_confounds <- function(d, threshold, repeat_cols, length_cols) {
  ultra <- d$z <= threshold
  one <- function(variable, test, u, b, effect, ci, p, ...)
    data.frame(threshold = threshold, variable = variable, test = test,
               n_ultra = length(u), n_background = length(b), ...,
               effect = effect, ci_low = ci[1], ci_high = ci[2], p_value = p)
  rows <- lapply(repeat_cols, function(col) {
    ok <- !is.na(d[[col]])
    has <- d[[col]][ok] > 0
    u <- has[ultra[ok]]; b <- has[!ultra[ok]]
    if (length(unique(has)) < 2 || !length(u) || !length(b)) return(NULL)
    ft <- stats::fisher.test(table(factor(ultra[ok], c(TRUE, FALSE)),
                                   factor(has, c(TRUE, FALSE))))
    one(col, "fisher_odds_ratio", u, b, ft$estimate, ft$conf.int, ft$p.value,
        ultra_value = mean(u), background_value = mean(b),
        ultra_q25 = NA_real_, ultra_q75 = NA_real_,
        background_q25 = NA_real_, background_q75 = NA_real_)
  })
  rows <- c(rows, lapply(length_cols, function(col) {
    ok <- !is.na(d[[col]])
    u <- d[[col]][ok & ultra]; b <- d[[col]][ok & !ultra]
    if (!length(u) || !length(b)) return(NULL)
    wt <- stats::wilcox.test(u, b)
    qu <- stats::quantile(u, c(0.25, 0.5, 0.75)); qb <- stats::quantile(b, c(0.25, 0.5, 0.75))
    one(col, "wilcoxon_median_ratio", u, b, qu[[2]] / qb[[2]], c(NA, NA), wt$p.value,
        ultra_value = qu[[2]], background_value = qb[[2]],
        ultra_q25 = qu[[1]], ultra_q75 = qu[[3]],
        background_q25 = qb[[1]], background_q75 = qb[[3]])
  }))
  out <- do.call(rbind, rows)
  if (is.null(out)) return(NULL)
  rownames(out) <- NULL
  out
}

go_log_confounds <- function(tab) {
  for (i in seq_len(nrow(tab))) with(tab[i, ], go_log(sprintf(
    if (test == "fisher_odds_ratio")
      "  z <= %g  %-24s %5.1f%% vs %5.1f%%  OR %.1f (95%% CI %.1f-%.1f), p %s"
    else "  z <= %g  %-24s median %.0f vs %.0f  ratio %.2f%s%s, p %s",
    threshold, variable,
    if (test == "fisher_odds_ratio") 100 * ultra_value else ultra_value,
    if (test == "fisher_odds_ratio") 100 * background_value else background_value,
    effect, if (test == "fisher_odds_ratio") ci_low else "",
    if (test == "fisher_odds_ratio") ci_high else "",
    # Below double precision the tests return exactly 0.
    if (p_value == 0) "< 1e-300" else sprintf("= %.2g", p_value))))
}


# --- Enrichment --------------------------------------------------------------

go_n <- function(res) if (is.null(res)) 0L else nrow(as.data.frame(res))

#' GeneRatio / BgRatio, from the "k/n" strings.
go_fold_enrichment <- function(tab) {
  ratio <- function(x) vapply(strsplit(x, "/", fixed = TRUE),
                              function(p) as.numeric(p[1]) / as.numeric(p[2]), 0)
  ratio(tab$GeneRatio) / ratio(tab$BgRatio)
}

#' enrichGO over every tested term (cutoffs 1; go_significant() applies the
#' real ones), with FoldEnrichment set from the ratios. NULL if no gene maps or
#' there are fewer than GO_MIN_QUERY genes.
go_ora <- function(genes, universe, orgdb, keytype, ont) {
  if (length(genes) < GO_MIN_QUERY) return(NULL)
  res <- tryCatch(
    enrichGO(gene = genes, universe = universe, OrgDb = orgdb, keyType = keytype,
             ont = ont, pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
             readable = TRUE),
    error = function(e) { go_log("    enrichGO ", ont, " failed: ", conditionMessage(e)); NULL }) |>
    suppressMessages()   # AnnotationDbi's "'select()' returned 1:many", per call
  if (!is.null(res) && nrow(res@result))
    res@result$FoldEnrichment <- go_fold_enrichment(res@result)
  res
}

#' gseGO over every tested term on the decreasing z ranking (see header).
go_gsea <- function(ranks, orgdb, keytype, ont) {
  set.seed(GO_SEED)
  res <- tryCatch(
    gseGO(geneList = ranks, OrgDb = orgdb, keyType = keytype, ont = ont,
          minGSSize = GO_GSEA_SIZE[1], maxGSSize = GO_GSEA_SIZE[2],
          pAdjustMethod = "BH", pvalueCutoff = 1, eps = 0, seed = TRUE,
          verbose = FALSE),
    error = function(e) { go_log("    gseGO ", ont, " failed: ", conditionMessage(e)); NULL })
  if (!is.null(res) && keytype != "SYMBOL") res <- setReadable(res, orgdb, keytype)
  res
}

#' Named z vector, strictly decreasing. Exact ties are broken by gene id: each
#' tied value after the first is lowered by GO_TIE_EPS times its place in the
#' tie, far below the z resolution, so no other order changes.
go_rank_vector <- function(d) {
  d <- d[order(-d$z, d$gene), ]
  v <- d$z - (stats::ave(d$z, d$z, FUN = seq_along) - 1) * GO_TIE_EPS
  sort(stats::setNames(v, d$gene), decreasing = TRUE)
}

#' Keep the significant terms: BH p < GO_P_CUTOFF, and for ORA q < GO_Q_CUTOFF.
go_significant <- function(res, q = TRUE) {
  if (is.null(res)) return(NULL)
  r <- res@result
  keep <- !is.na(r$p.adjust) & r$p.adjust < GO_P_CUTOFF
  if (q && "qvalue" %in% names(r)) keep <- keep & (is.na(r$qvalue) | r$qvalue < GO_Q_CUTOFF)
  res@result <- r[keep, , drop = FALSE]
  res
}

#' simplify() when there is something to merge (>= 2 terms); else `res` as is.
go_simplify <- function(res, cutoff) {
  if (go_n(res) < 2) return(res)
  tryCatch(clusterProfiler::simplify(res, cutoff = cutoff, by = "p.adjust",
                                     select_fun = min),
           error = function(e) { go_log("    simplify failed: ", conditionMessage(e)); res })
}

go_write <- function(res, path, empty_cols) {
  tab <- if (is.null(res)) {
    as.data.frame(stats::setNames(rep(list(character()), length(empty_cols)), empty_cols))
  } else as.data.frame(res)
  utils::write.table(tab, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}


# --- Figures -----------------------------------------------------------------

go_theme <- function(base_size = GO_BASE_SIZE)
  theme_bw(base_size = base_size) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = base_size + 2, hjust = 0),
        plot.title.position = "plot",
        strip.text = element_text(face = "bold", size = base_size))

go_save <- function(p, base, width, height) {
  ggsave(paste0(base, ".pdf"), p, width = width, height = height, units = "mm",
         device = grDevices::cairo_pdf)
  ggsave(paste0(base, ".png"), p, width = width, height = height, units = "mm",
         dpi = 300)
}

#' Dotplot (>= 1 term), enrichment map (>= 2) and, for GSEA, a ridgeplot (>= 1)
#' of the simplified result. A failed plot is logged and skipped.
go_plots <- function(res, base, title, subtitle, gsea = FALSE) {
  n <- go_n(res)
  if (n < 1) return(invisible())
  try_plot <- function(what, expr) tryCatch(expr, error = function(e)
    go_log("    ", what, " skipped: ", conditionMessage(e)))
  h <- max(100, 40 + GO_ROW_MM * min(n, GO_SHOW))   # floor keeps two legends whole
  try_plot("dotplot", {
    p <- if (gsea) {
      dotplot(res, x = "NES", showCategory = GO_SHOW, orderBy = "NES",
              label_format = GO_LABEL_WRAP) +
        geom_vline(xintercept = 0, colour = "grey20", linewidth = 0.3) +
        labs(x = "NES (< 0: ultrafolder tail)")
    } else {
      dotplot(res, x = "FoldEnrichment", showCategory = GO_SHOW,
              orderBy = "FoldEnrichment", label_format = GO_LABEL_WRAP) +
        labs(x = "Fold enrichment")
    }
    go_save(p + labs(title = title, subtitle = subtitle, y = NULL) + go_theme(),
            paste0(base, "_dotplot"), 180, h)
  })
  if (n >= 2) try_plot("emapplot", {
    # Node labels run past the outermost nodes: widen the scales so they fit.
    p <- emapplot(pairwise_termsim(res), showCategory = GO_EMAP_SHOW,
                  node_label_size = GO_BASE_SIZE * 0.3, label_format = 30) +
      scale_x_continuous(expand = expansion(mult = 0.3)) +
      scale_y_continuous(expand = expansion(mult = 0.1)) +
      labs(title = title, subtitle = subtitle) +
      theme(plot.title = element_text(face = "bold", size = GO_BASE_SIZE + 2, hjust = 0),
            plot.title.position = "plot",
            plot.margin = margin(5, 5, 5, 15, "mm"))
    go_save(p, paste0(base, "_emapplot"), 180, 160)
  })
  if (gsea) try_plot("ridgeplot", {
    p <- ridgeplot(res, showCategory = GO_SHOW, label_format = GO_LABEL_WRAP) +
      geom_vline(xintercept = 0, colour = "grey20", linewidth = 0.3) +
      labs(title = title, subtitle = subtitle,
           x = "MFE z-score of core-enrichment genes", y = NULL) + go_theme()
    go_save(p, paste0(base, "_ridgeplot"), 180, h)
  })
  invisible()
}


# --- Driver ------------------------------------------------------------------

#' Strata of the gene table: `all`, plus `non_repeat` (rows where `repeat_col`
#' is FALSE / 0; NA dropped) when `stratify`.
go_strata <- function(d, repeat_col, stratify) {
  out <- list(all = d)
  if (stratify) out$non_repeat <- d[!is.na(d[[repeat_col]]) & !(d[[repeat_col]] > 0), ]
  out
}

#' Run diagnostics, ORA and GSEA for one species; write every table, object
#' and figure; return the term counts.
go_run_species <- function(species, opt, dirs) {
  go_log("\n=== ", species, " ===")
  orgdb   <- go_orgdb(species)
  thresholds <- as.numeric(go_split(opt$threshold))
  if (anyNA(thresholds)) stop("--threshold must be numbers: ", opt$threshold, call. = FALSE)

  df <- go_read_input(opt$input, species)
  pick <- function(cols, what) {
    miss <- setdiff(cols, names(df))
    if (length(miss)) go_log(what, " column(s) not in input, skipped: ",
                             paste(miss, collapse = ", "))
    intersect(cols, names(df))
  }
  repeat_cols <- pick(go_split(opt$repeat_col), "Repeat")
  length_cols <- pick(go_split(opt$utr3_col), "Length")
  stratify <- if (is.na(opt$stratify_repeats)) length(repeat_cols) > 0 else opt$stratify_repeats
  if (stratify && !length(repeat_cols))
    stop("--stratify_repeats needs a --repeat_col in the input", call. = FALSE)

  prep <- go_prepare(df, opt$id_col, opt$zscore_col, opt$keytype,
                     carry = c(repeat_cols, length_cols))
  d <- prep$data
  n_unmapped <- sum(!d$gene %in% AnnotationDbi::keys(orgdb, keytype = opt$keytype))
  go_log("Input rows: ", prep$n_input, "; dropped (NA ", opt$id_col, " or ",
         opt$zscore_col, "): ", prep$n_dropped, "; isoforms collapsed: ",
         prep$n_collapsed, "; genes: ", nrow(d))
  go_log("IDs not in ", GO_ORGDB[[species]], " (", opt$keytype, "): ", n_unmapped)
  if (stratify) go_log("non_repeat stratum: genes with ", repeat_cols[1],
                       " removed from query and universe")

  strata <- go_strata(d, repeat_cols[1], stratify)
  counts <- list()
  for (stratum in names(strata)) {
    s <- strata[[stratum]]
    universe <- unique(s$gene)
    stem <- paste(species, stratum, sep = "_")
    go_log("\n--- ", stem, ": universe ", length(universe), " genes ---")

    diag <- do.call(rbind, lapply(thresholds, go_confounds, d = s,
                                  repeat_cols = repeat_cols, length_cols = length_cols))
    if (!is.null(diag)) {
      go_log("Confound diagnostics (ultrafolders vs rest):")
      go_log_confounds(diag)
      utils::write.table(diag, file.path(dirs$tables, paste0(stem, "_confound_diagnostics.tsv")),
                         sep = "\t", quote = FALSE, row.names = FALSE)
    }

    sets <- lapply(thresholds, function(t) list(
      tag = paste0("zle", t), genes = s$gene[s$z <= t],
      label = sprintf("z ≤ %g", t)))
    if (opt$poor) sets <- c(sets, lapply(thresholds, function(t) list(
      tag = paste0("zge", abs(t)), genes = s$gene[s$z >= abs(t)],
      label = sprintf("z ≥ %g", abs(t)))))

    for (set in sets) {
      go_log("ORA ", set$tag, ": ", length(set$genes), " genes",
             if (length(set$genes) < GO_MIN_QUERY)
               paste0(" (< ", GO_MIN_QUERY, ": skipped, tables header-only)"))
      for (ont in GO_ONTOLOGIES) {
        base <- paste(stem, set$tag, ont, "ORA", sep = "_")
        res <- go_ora(set$genes, universe, orgdb, opt$keytype, ont)
        sig <- go_significant(res)
        simp <- go_simplify(sig, opt$simplify_cutoff)
        go_write(res,  file.path(dirs$tables, paste0(base, "_all.tsv")), GO_ORA_COLS)
        go_write(sig,  file.path(dirs$tables, paste0(base, "_raw.tsv")), GO_ORA_COLS)
        go_write(simp, file.path(dirs$tables, paste0(base, "_simplified.tsv")), GO_ORA_COLS)
        if (!is.null(res)) saveRDS(res, file.path(dirs$rds, paste0(base, ".rds")))
        go_log(sprintf("  %s: %d tested, %d significant, %d after simplify%s", ont,
                       go_n(res), go_n(sig), go_n(simp),
                       if (go_n(sig)) "" else " (no significant terms)"))
        counts[[length(counts) + 1]] <- data.frame(
          species, stratum, analysis = "ORA", set = set$tag, ont,
          n_query = length(set$genes), n_universe = length(universe),
          n_tested = go_n(res), n_significant = go_n(sig), n_simplified = go_n(simp))
        if (!opt$no_plots)
          go_plots(simp, file.path(dirs$plots, base),
                   paste0("GO ", ont, " ORA: ", set$label, " (", stratum, ")"),
                   sprintf("%s genes vs %s tested; BH p < %g, q < %g; simplified at %g",
                           format(length(set$genes), big.mark = ","),
                           format(length(universe), big.mark = ","),
                           GO_P_CUTOFF, GO_Q_CUTOFF, opt$simplify_cutoff))
      }
    }

    if (opt$no_gsea) next
    ranks <- go_rank_vector(s)
    go_log("GSEA: ", length(ranks), " genes ranked by ", opt$zscore_col,
           " (decreasing); NES < 0 = enriched in the ultrafolder (low-z) tail")
    for (ont in GO_ONTOLOGIES) {
      base <- paste(stem, ont, "GSEA", sep = "_")
      res <- go_gsea(ranks, orgdb, opt$keytype, ont)
      sig <- go_significant(res, q = FALSE)
      simp <- go_simplify(sig, opt$simplify_cutoff)
      go_write(res,  file.path(dirs$tables, paste0(base, "_all.tsv")), GO_GSEA_COLS)
      go_write(sig,  file.path(dirs$tables, paste0(base, "_raw.tsv")), GO_GSEA_COLS)
      go_write(simp, file.path(dirs$tables, paste0(base, "_simplified.tsv")), GO_GSEA_COLS)
      if (!is.null(res)) saveRDS(res, file.path(dirs$rds, paste0(base, ".rds")))
      nes <- if (go_n(simp)) as.data.frame(simp)$NES else numeric()
      go_log(sprintf("  %s: %d tested, %d significant, %d after simplify (%d NES < 0, %d NES > 0)",
                     ont, go_n(res), go_n(sig), go_n(simp), sum(nes < 0), sum(nes > 0)))
      counts[[length(counts) + 1]] <- data.frame(
        species, stratum, analysis = "GSEA", set = "ranked", ont,
        n_query = length(ranks), n_universe = length(universe),
        n_tested = go_n(res), n_significant = go_n(sig), n_simplified = go_n(simp))
      if (!opt$no_plots)
        go_plots(simp, file.path(dirs$plots, base),
                 paste0("GO ", ont, " GSEA on MFE z-score (", stratum, ")"),
                 sprintf("%s genes ranked; BH p < %g; simplified at %g",
                         format(length(ranks), big.mark = ","), GO_P_CUTOFF,
                         opt$simplify_cutoff),
                 gsea = TRUE)
    }
  }
  counts <- do.call(rbind, counts)
  utils::write.table(counts, file.path(dirs$tables, paste0(species, "_term_counts.tsv")),
                     sep = "\t", quote = FALSE, row.names = FALSE)
  counts
}


if (sys.nframe() == 0 || identical(environment(), globalenv())) {
  # enrichplot draws on the current device while building plots; under Rscript
  # that is pdf("Rplots.pdf"), the tracked file in the repo root. A null
  # device absorbs it. ggsave() opens its own devices.
  grDevices::pdf(NULL)
  opt <- parse_args(OptionParser(option_list = go_option_list()))
  opt$keytype <- toupper(opt$keytype)
  if (!opt$keytype %in% c("ENSEMBL", "SYMBOL", "ENTREZID", "REFSEQ"))
    stop("--keytype must be ENSEMBL, SYMBOL, ENTREZID or REFSEQ", call. = FALSE)
  species <- if (opt$species == "all") {
    if (nzchar(opt$input) && !dir.exists(opt$input))
      stop("--species all needs --input to be a directory (or empty)", call. = FALSE)
    if (nzchar(opt$input)) names(GO_ORGDB)[vapply(names(GO_ORGDB), function(s)
      length(list.files(opt$input, paste0("^", s, "\\.(csv|tsv|txt)$"))) == 1L, NA)]
    else intersect(ANALYSIS_SPECIES, names(GO_ORGDB))
  } else opt$species
  bad <- setdiff(species, names(GO_ORGDB))
  if (length(bad) || !length(species))
    stop("--species must be one of ", paste(names(GO_ORGDB), collapse = ", "),
         " or all", call. = FALSE)

  dirs <- sapply(c("tables", "rds", "plots", "logs"), function(x) file.path(opt$outdir, x),
                 simplify = FALSE)
  for (x in dirs) dir.create(x, recursive = TRUE, showWarnings = FALSE)
  log_file <- go_log_open(dirs$logs)
  go_log("GO enrichment of ultrafolders, ", format(Sys.time()))
  go_log("Options: ", paste(names(opt), vapply(opt, function(x) paste(x, collapse = ","), ""),
                            sep = "=", collapse = "; "))
  for (sp in species) go_run_species(sp, opt, dirs)
  cat("\n", paste(utils::capture.output(utils::sessionInfo()), collapse = "\n"), "\n",
      file = log_file, append = TRUE, sep = "")
  message("\nOutputs in ", opt$outdir, "; log ", log_file)
}
