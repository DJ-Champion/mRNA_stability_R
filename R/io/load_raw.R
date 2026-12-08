# =============================================================================
# Raw data loaders
# =============================================================================
# One function per source file. Every loader:
#   * takes a species argument
#   * returns a tibble with canonical column names (lowercase, snake_case)
#   * returns NULL if the source file is missing (pipeline tolerates this)
#   * normalises the `region` vocabulary to lowercase
#   * ensures the region token (real or pseudo) is the LAST token of any
#     region-bearing column — see the v3 migration notes below.
#
# Region-level loaders return LONG-form data (one row per transcript × region).
# The pipeline pivots to wide form in `pipeline/assemble.R`.
#
#   load_junctions_wide : n_<region>_junctions   -> junctions_count_<region>
#                         <anchor>_dist_<pos>_eej -> eej_dist_<pos>_<anchor>
#   load_architecture   : intron_mean / *_exon_* -> *_mrna
#   load_uorfs          : n_uorfs / has_uorf ...  -> uorf_*_mrna
#   load_nmd_fragility  : single model, *_metric -> nmd_<metric>_mrna
#
# If a loader here doesn't match the shape of your raw file, update the loader
# rather than the pipeline — loaders are the stable boundary.
# =============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
})


# --- Helpers -----------------------------------------------------------------

normalise_region <- function(df) {
  if ("region" %in% names(df)) {
    df$region <- tolower(df$region)
  } else if ("Sequence_Type" %in% names(df)) {
    df <- dplyr::rename(df, region = Sequence_Type)
    df$region <- tolower(df$region)
  }
  
  if ("region" %in% names(df)) {
    # Apply alias table.
    hits <- df$region %in% names(REGION_ALIASES)
    if (any(hits)) df$region[hits] <- unname(REGION_ALIASES[df$region[hits]])
    
    # Validation safety net: anything unrecognised after aliasing is a bug
    # waiting to happen — it'll silently fail the region-suffix-last
    # invariant once it gets pivoted to wide form.
    unknown <- setdiff(unique(df$region), REGIONS)
    if (length(unknown) > 0) {
      warning("normalise_region: unknown region token(s): ",
              paste(unknown, collapse = ", "),
              " (expected one of: ", paste(REGIONS, collapse = ", "), ")")
    }
  }
  
  df
}


#' Canonicalise codon column names onto the RNA alphabet.
#'
#' Upstream emits the same codon under two spellings: the human counts file
#' says `codon_AAU`, the mouse one says `codon_AAT`. Left alone they are two
#' different column names, which breaks things in two directions — the
#' cross-species `bind_rows()` idiom yields a half-NA codon block (the species
#' share only 28 of 65 names), and any DNA-only regex silently skips every
#' human column that contains a U.
#'
#' The pipeline is RNA-canonical everywhere else — `nuc_U_ratio_*` becomes
#' `frac_u_*`, which `format_col_name()` labels "nt.U%" — so T -> U is the
#' direction of travel, not the reverse. This is the codon-alphabet analogue
#' of REGION_ALIASES: one place to reconcile upstream spelling, rather than
#' equivalent renames scattered through individual loaders.
#'
#' Deliberately scoped to the bare triplet token. A blanket t -> u over all
#' names would rewrite `aa_t` (threonine) into `aa_u` and quietly corrupt the
#' amino-acid block.
normalise_codon_alphabet <- function(df) {
  hits <- grepl("^codon_[acgt]{3}$", names(df))
  if (any(hits)) {
    token <- sub("^codon_", "", names(df)[hits])
    names(df)[hits] <- paste0("codon_", chartr("t", "u", token))
  }
  df
}


# Rename the gene_id column
rename_gene_id <- function(df) {
  if ("ensembl_gene_id" %in% names(df)) {
    df <- dplyr::rename(df, gene_id = ensembl_gene_id)
  }
  df
}

# Rename the transcript column
rename_transcript <- function(df) {
  if ("tx_id" %in% names(df)) {
    df <- dplyr::rename(df, transcript_id = tx_id)
  }
  df
}

# Standardise column names to lowercase. Useful after reading files with
# inconsistent casing.
lowercase_names <- function(df) {
  names(df) <- tolower(names(df))
  df
}

# Rename columns according to a mapping, skipping any not present in df.
# `mapping` is a named character vector in dplyr::rename form: c(new = "old").
# Columns named in the mapping but absent from df are silently ignored, which
# keeps loaders tolerant of partial / incomplete raw files.
rename_if_present <- function(df, mapping) {
  present <- mapping[mapping %in% names(df)]
  if (length(present) > 0) df <- dplyr::rename(df, !!!present)
  df
}


# Read a CSV and return NULL if it doesn't exist (with a quiet message).
# Any file-level failure surfaces as NULL so pipeline can carry on.
# Updated to handle both .csv and .tsv based on extension
read_if_exists <- function(path, ...) {
  if (!file.exists(path)) {
    message("  skip (missing): ", path)
    return(NULL)
  }

  ext <- tools::file_ext(path)
  if (ext == "tsv") {
    readr::read_tsv(path, show_col_types = FALSE, ...) |> suppressWarnings()
  } else {
    readr::read_csv(path, show_col_types = FALSE, ...) |> suppressWarnings()
  }
}

# --- Metadata loaders --------------------------------------------------------

#' Load transcript-to-gene mapping.
#' Expected columns: transcript_id, gene_id, gene_name.
load_transcripts <- function(species) {
  df <- read_if_exists(species_path(species, "transcripts.csv"))
  if (is.null(df)) return(NULL)
  df |>
    lowercase_names() |>
    dplyr::select(dplyr::any_of(c("transcript_id", "gene_id", "gene_name")))
}


#' Load half-life data.
#' Expected columns: gene_id (or gene_name), halflife.
load_halflife <- function(species) {
  df <- read_if_exists(species_path(species, "halflife.csv"))
  if (is.null(df)) return(NULL)
  df |> lowercase_names()
}


#' Load translation efficiency data.
#' Expected columns: gene_name (or gene_id), translation_efficiency.
load_translation_efficiency <- function(species) {
  df <- read_if_exists(species_path(species, "translation_efficiency.csv"))
  if (is.null(df)) return(NULL)
  df |> lowercase_names() |>
    tidyr::separate_wider_delim(
      cols = gene_id, delim = ".",
      names = c("gene_id", "gene_id_version"),
      too_many = "merge", too_few = "align_start"
    ) |> dplyr:: rename(translation_efficiency = mean_te) |>
    dplyr::select(gene_id, translation_efficiency)
}


#' Load pre-processed Saluki predictions (see scripts/preprocess_saluki.R).
#' Returns columns: gene_id, saluki_prediction.
#'
#' The key is accepted as either `gene_id` (what preprocess_saluki() writes) or
#' `ensembl_gene_id` (what the checked-in human .rds actually carries). Before
#' v11 the loader passed the file through unchanged, join_gene_level() found no
#' `gene_id`, and the whole file was silently discarded — so this normalises
#' the key and fails loudly on anything else rather than trusting the file.
load_saluki_predictions <- function(species) {
  cfg <- SPECIES_CONFIG[[species]]
  if (is.null(cfg$saluki_rds)) return(NULL)
  path <- species_path(species, cfg$saluki_rds)
  if (!file.exists(path)) {
    message("  skip (missing): ", path)
    return(NULL)
  }
  df <- readRDS(path) |> lowercase_names()
  if (!"gene_id" %in% names(df) && "ensembl_gene_id" %in% names(df)) {
    df <- dplyr::rename(df, gene_id = ensembl_gene_id)
  }
  need <- c("gene_id", "saluki_prediction")
  if (!all(need %in% names(df))) {
    stop(path, " must carry columns ", paste(need, collapse = ", "),
         "; found: ", paste(names(df), collapse = ", "), call. = FALSE)
  }
  df <- df |>
    dplyr::mutate(gene_id = sub("\\..*$", "", gene_id)) |>   # drop version
    dplyr::select(dplyr::all_of(need))
  if (anyDuplicated(df$gene_id)) {
    stop(path, ": gene_id is not unique — the gene-level join would ",
         "duplicate transcripts", call. = FALSE)
  }
  df
}


# --- Regional (long-form) loaders -------------------------------------------
# These all return long-form data keyed by (transcript_id, region).

#' Load RNAfold data (global secondary structure).
#' Columns: transcript_id, region, score, zscore, median, pval.
load_rnafold <- function(species) {
  df <- read_if_exists(species_path(species, "rnafold_results.csv"))
  if (is.null(df)) return(NULL)
  df |> lowercase_names() |> normalise_region()
}


#' Load RNALfold data (local secondary structure).
#' Columns: transcript_id, region, rnalfold_score, rnalfold_zscore, rnalfold_pval.
load_rnalfold <- function(species) {
  df <- read_if_exists(species_path(species, "rnalfold_results.csv"))
  if (is.null(df)) return(NULL)
  df |> lowercase_names() |> normalise_region()
}


#' Load RNAup data (RNA-RNA interaction).
#' Columns: transcript_id, region, rnaup_score, rnaup_zscore, rnaup_pval.
load_rnaup <- function(species) {
  df <- read_if_exists(species_path(species, "rnaup_results.csv"))
  if (is.null(df)) return(NULL)
  df |> lowercase_names() |> normalise_region()
}


#' Load RNAplfold local accessibility (from tools/rnaplfold/, collated by
#' 05_collate.sh -t rnaplfold into `combined.tsv`).
#'
#' One row per transcript. RNAplfold is run on the full spliced mRNA; each
#' column is the mean over a region of log10 P(l consecutive nt all unpaired)
#' ("mean log": mean opening energy up to a constant; closer to 0 = more
#' accessible). Every value spans orders of magnitude, hence the log scale.
#'
#' Returns a transcript-level frame keyed on `transcript_id` (versioned Ensembl
#' ID, as in the file), with the region token LAST. By default only the four
#' columns the model uses (stretch length l = 8):
#'   rnaplfold_meanlog_unpaired_u1_start   30 nt + AUG + 30 nt window
#'   rnaplfold_meanlog_unpaired_u1_5utr / _cds / _3utr   whole regions
#' `all = TRUE` also returns every other statistic in the file (plain mean, min,
#' max, median, open fraction, up/down halves, flank windows, cap-proximal
#' means, AUG, all stretch lengths), named rnaplfold_<stat>_unpaired_u<l>_<region>
#' (the plain start mean is rnaplfold_unpaired_u<l>_start). Used by the
#' screening scripts in analysis/rnaplfold/. Columns are discovered by
#' pattern: the upstream `u_values` and window sizes are configurable.
#'
#' Unreliable rows are set to NA rather than dropped, so the transcript keeps
#' every other feature: short_utrs == "true", seq_shorter_than_window == 1
#' (whole molecule in one RNAplfold window, end artefacts), or a 5' UTR shorter
#' than the 30 nt upstream flank (window clipped at the transcript start; start
#' window only, region means keep their values).
#'
#' The run parameters (-W, -L, -u) are the only provenance in the file. They
#' must be constant: the loader stops if they vary, and returns them as the
#' "rnaplfold_params" attribute (attached to the cache by build_dataset()).
#'
#' Local accessibility only (pair span capped at -L): long-range pairing is
#' invisible to it.
#' @param all Return every statistic in the file, not just the model columns.
RNAPLFOLD_COLUMNS <- c("rnaplfold_meanlog_unpaired_u1_start",
                       "rnaplfold_meanlog_unpaired_u1_5utr",
                       "rnaplfold_meanlog_unpaired_u1_cds",
                       "rnaplfold_meanlog_unpaired_u1_3utr")
RNAPLFOLD_MIN_UPSTREAM <- 30L

load_rnaplfold <- function(species, all = FALSE) {
  df <- read_if_exists(species_path(species, "rnaplfold_combined.tsv"),
                       na = c("", "NA"))
  if (is.null(df)) return(NULL)
  df <- lowercase_names(df)

  need <- c("transcript_id", "aug_unpaired", "short_utrs",
            "seq_shorter_than_window", "cds_offset",
            "rnaplfold_window", "rnaplfold_span", "rnaplfold_u_max")
  if (!all(need %in% names(df))) {
    stop("rnaplfold file is missing column(s): ",
         paste(setdiff(need, names(df)), collapse = ", "), call. = FALSE)
  }
  if (anyDuplicated(df$transcript_id)) {
    stop("rnaplfold: transcript_id is not unique", call. = FALSE)
  }

  params <- lapply(df[c("rnaplfold_window", "rnaplfold_span", "rnaplfold_u_max")],
                   function(x) unique(x[!is.na(x)]))
  if (any(lengths(params) != 1L)) {
    stop("rnaplfold: run parameters are not constant (", paste(
           names(params), vapply(params, paste, "", collapse = "/"),
           sep = "=", collapse = ", "),
         "); do not mix runs with different W/L", call. = FALSE)
  }
  params <- vapply(params, function(x) as.numeric(x), numeric(1))

  # Upstream column -> canonical name, discovered by pattern (the u<l> set and
  # the window sizes f are configurable upstream). `start` columns are the
  # primary 30/30 window or an f-nt symmetric variant; region means carry their
  # real region token. The plain start mean keeps its original name
  # (rnaplfold_unpaired_u<l>_start); every other statistic names itself:
  # rnaplfold_<stat>_unpaired_u<l>_<region>.
  stats <- "mean|meanlog|min|max|median|openfrac|up_meanlog|down_meanlog"
  renames <- list(
    c("^start_mean_unpaired_(u[0-9]+)$",       "rnaplfold_unpaired_\\1_start"),
    c(paste0("^start_(", stats, ")_unpaired_(u[0-9]+)$"),
                                               "rnaplfold_\\1_unpaired_\\2_start"),
    c("^(flank[0-9]+_(?:mean|meanlog))_unpaired_(u[0-9]+)$",
                                               "rnaplfold_\\1_unpaired_\\2_start"),
    c("^utr5_meanlog_unpaired_(u[0-9]+)$",     "rnaplfold_meanlog_unpaired_\\1_5utr"),
    c("^cds_meanlog_unpaired_(u[0-9]+)$",      "rnaplfold_meanlog_unpaired_\\1_cds"),
    c("^utr3_meanlog_unpaired_(u[0-9]+)$",     "rnaplfold_meanlog_unpaired_\\1_3utr"),
    c("^cap50_meanlog_unpaired_(u[0-9]+)$",    "rnaplfold_cap50_meanlog_unpaired_\\1_mrna"))
  new_name <- rep(NA_character_, ncol(df)); names(new_name) <- names(df)
  for (r in renames) {
    hit <- is.na(new_name) & grepl(r[1], names(df), perl = TRUE)
    new_name[hit] <- sub(r[1], r[2], names(df)[hit], perl = TRUE)
  }
  new_name["aug_unpaired"] <- "rnaplfold_aug_unpaired_start"
  new_name["transcript_id"] <- "transcript_id"
  out <- df[, !is.na(new_name), drop = FALSE]
  names(out) <- new_name[!is.na(new_name)]
  out <- dplyr::as_tibble(out)
  if (!all) {
    missing_cols <- setdiff(RNAPLFOLD_COLUMNS, names(out))
    if (length(missing_cols)) {
      stop("rnaplfold file lacks column(s): ", paste(missing_cols, collapse = ", "),
           call. = FALSE)
    }
    out <- out[c("transcript_id", RNAPLFOLD_COLUMNS)]
  }

  # Gating. seq_shorter_than_window makes every statistic unreliable. The
  # start-window statistics are also unreliable when the window is clipped at
  # the transcript start (short 5' UTR). Region means are not clipped by that,
  # so they keep their values.
  short_seq <- df$seq_shorter_than_window %in% 1
  clipped   <- df$short_utrs %in% c("true", "TRUE", TRUE) |
    df$cds_offset < RNAPLFOLD_MIN_UPSTREAM
  short_seq[is.na(short_seq)] <- TRUE
  clipped[is.na(clipped)]     <- TRUE
  value_cols <- setdiff(names(out), "transcript_id")
  start_cols <- grep("_start$", value_cols, value = TRUE)
  out[short_seq | clipped, start_cols] <- NA_real_
  out[short_seq, setdiff(value_cols, start_cols)] <- NA_real_
  unreliable <- short_seq | clipped
  message("  rnaplfold: ", nrow(out), " transcripts, ", length(value_cols),
          " columns, ", sum(unreliable),
          " start-window rows gated to NA (short UTR / short sequence / clipped window); W=",
          params[["rnaplfold_window"]], " L=", params[["rnaplfold_span"]])

  attr(out, "rnaplfold_params") <- params
  out
}


#' Load RNAup ncRNA avoidance at the start codon (from tools/rnaup_avoidance/,
#' collated by 05_collate.sh -t rnaup_avoidance into `combined.tsv`).
#'
#' One row per transcript. The 63-nt start window (30 nt + AUG + 30 nt, folded
#' on its own, no mRNA context) is scored by RNAup against 34 abundant human
#' ncRNAs (20 tRNA, 1 rRNA, 1 SRP, 5 snRNA, 3 Y RNA, 4 snoRNA) and the 34
#' energies summed; the same for 100 dinucleotide shuffles of the window gives
#' a robust z of the native sum, (native - median) / (1.4826 * MAD).
#'
#' Energies are kcal/mol, more negative = stronger predicted binding. The z
#' runs the other way in words: z > 0 = the window binds the ncRNAs LESS than
#' its shuffles (avoidance). `G_int` is the duplex energy alone (the metric);
#' `G_total` adds both partners' opening costs (reference only).
#'
#' Returns a transcript-level frame keyed on `transcript_id` (versioned Ensembl
#' ID), region token LAST. By default only the two model columns:
#'   rnaup_gint_zscore_start   robust z of the G_int sum (primary)
#'   rnaup_gint_sum_start      the G_int sum itself (tracks window GC)
#' `all = TRUE` also returns the strongest single partner (rnaup_gint_min_start),
#' the per-family sums and z-scores (rnaup_gint_<family>_sum_start,
#' rnaup_gint_<family>_zscore_start; family before statistic so the stems above
#' claim only the totals), the shuffle median and raw MAD, and the same set for
#' G_total (rnaup_gtotal_*). Not returned: the `_mean` columns (sum / 34) and
#' the three GC columns (gc_content_start already covers the window); the
#' window GC is kept as the "rnaup_avoidance_gc" attribute, which
#' build_dataset() checks against gc_content_start as a join check.
#'
#' No gating: only full 63-nt windows (5'UTR >= 30 nt) are run, so a transcript
#' with a shorter 5'UTR has no row, as does one whose run failed or is
#' unfinished. short_utrs == "true" flags a short 3'UTR, not the window, and is
#' left to the cohort filter. NA z-scores (MAD = 0) stay NA.
#'
#' The run parameters in the file (window, window_length, n_ncrna, n_shuffles)
#' must be constant apart from n_shuffles, which may dip below 100 for a few
#' genes; the loader stops otherwise and returns them as the
#' "rnaup_avoidance_params" attribute (attached to the cache by build_dataset()).
#' RNAup's own arguments and the ncRNA set are not in the file.
#' @param all Return every statistic in the file, not just the model columns.
RNAUP_AVOIDANCE_COLUMNS <- c("rnaup_gint_zscore_start", "rnaup_gint_sum_start")
RNAUP_AVOIDANCE_WINDOW_LENGTH <- 63L
RNAUP_AVOIDANCE_N_NCRNA <- 34L
RNAUP_AVOIDANCE_FAMILIES <- c(trna = "trna", rrna = "rrna", srp = "srp",
                              snrna = "snrna", y_rna = "yrna", snorna = "snorna")

load_rnaup_avoidance <- function(species, all = FALSE) {
  df <- read_if_exists(species_path(species, "rnaup_avoidance_combined.tsv"),
                       na = c("", "NA"))
  if (is.null(df)) return(NULL)
  df <- lowercase_names(df) |> normalise_region()

  need <- c("transcript_id", "region", "window", "window_length", "n_ncrna",
            "n_shuffles", "avoidance_g_int_sum", "avoidance_g_int_sum_robust_z",
            "gc_content_mrna_window")
  if (!all(need %in% names(df))) {
    stop("rnaup_avoidance file is missing column(s): ",
         paste(setdiff(need, names(df)), collapse = ", "), call. = FALSE)
  }
  # A seqname missing from the upstream manifest is joined with empty strings.
  if (any(is.na(df$transcript_id) | !nzchar(df$transcript_id))) {
    stop("rnaup_avoidance: empty transcript_id (seqname missing from the manifest)",
         call. = FALSE)
  }
  if (anyDuplicated(df$transcript_id)) {
    stop("rnaup_avoidance: transcript_id is not unique", call. = FALSE)
  }

  params <- lapply(df[c("region", "window", "window_length", "n_ncrna")],
                   function(x) unique(x[!is.na(x)]))
  if (any(lengths(params) != 1L) ||
      params$window_length != RNAUP_AVOIDANCE_WINDOW_LENGTH ||
      params$n_ncrna != RNAUP_AVOIDANCE_N_NCRNA) {
    stop("rnaup_avoidance: run parameters are not the expected constants (", paste(
           names(params), vapply(params, paste, "", collapse = "/"),
           sep = "=", collapse = ", "), "; expected window_length=",
         RNAUP_AVOIDANCE_WINDOW_LENGTH, ", n_ncrna=", RNAUP_AVOIDANCE_N_NCRNA,
         "); do not mix runs with different settings", call. = FALSE)
  }
  region <- params$region   # start_codon_region -> start via REGION_ALIASES
  if (!region %in% REGIONS) {
    stop("rnaup_avoidance: region '", region, "' has no REGION_ALIASES entry",
         call. = FALSE)
  }
  n_shuf <- df$n_shuffles
  n_shuf_mode <- as.numeric(names(which.max(table(n_shuf))))

  # Upstream column -> canonical name: rnaup_<energy>[_<family>]_<stat>_<region>.
  energies <- c(avoidance_g_int = "gint", rnaup_g_total = "gtotal")
  map <- character()
  for (e in names(energies)) {
    to <- paste0("rnaup_", energies[[e]])
    map[paste0(e, "_sum_robust_z")]    <- paste0(to, "_zscore")
    map[paste0(e, "_sum")]             <- paste0(to, "_sum")
    map[paste0(e, "_min")]             <- paste0(to, "_min")
    map[paste0(e, "_sum_shuf_median")] <- paste0(to, "_shuf_median")
    map[paste0(e, "_sum_shuf_mad")]    <- paste0(to, "_shuf_mad")
    for (f in names(RNAUP_AVOIDANCE_FAMILIES)) {
      fam <- RNAUP_AVOIDANCE_FAMILIES[[f]]
      map[paste0(e, "_sum_", f)]            <- paste0(to, "_", fam, "_sum")
      map[paste0(e, "_sum_", f, "_robust_z")] <- paste0(to, "_", fam, "_zscore")
    }
  }
  map <- stats::setNames(paste0(map, "_", region), names(map))
  map <- map[names(map) %in% names(df)]

  out <- dplyr::as_tibble(df[c("transcript_id", names(map))])
  names(out) <- c("transcript_id", unname(map))
  if (!all) {
    missing_cols <- setdiff(RNAUP_AVOIDANCE_COLUMNS, names(out))
    if (length(missing_cols)) {
      stop("rnaup_avoidance file lacks column(s): ",
           paste(missing_cols, collapse = ", "), call. = FALSE)
    }
    out <- out[c("transcript_id", RNAUP_AVOIDANCE_COLUMNS)]
  }

  n_low <- sum(n_shuf < n_shuf_mode, na.rm = TRUE)
  message("  rnaup_avoidance: ", nrow(out), " transcripts, ", ncol(out) - 1L,
          " columns; n_shuffles ", min(n_shuf, na.rm = TRUE), "-",
          max(n_shuf, na.rm = TRUE), " (", n_low, " rows below the mode of ",
          n_shuf_mode, "); window=", params$window, " n_ncrna=", params$n_ncrna)

  attr(out, "rnaup_avoidance_params") <- list(
    window        = params$window,
    window_length = as.numeric(params$window_length),
    n_ncrna       = as.numeric(params$n_ncrna),
    n_shuffles    = n_shuf_mode,
    n_shuffles_min = min(n_shuf, na.rm = TRUE)
  )
  attr(out, "rnaup_avoidance_gc") <- stats::setNames(df$gc_content_mrna_window,
                                                     df$transcript_id)
  out
}


#' Load sequence basic metrics (Long Form)
#' Replaces old load_length_gc and load_skews.
load_sequence_basic <- function(species) {
  df <- read_if_exists(species_path(species, "sequence_basic.tsv"))
  if (is.null(df)) return(NULL)
  df |> lowercase_names() |> normalise_region() |>
    dplyr::select(-dplyr::any_of("gene_id")) # gene_id handled by transcripts
}

#' Load NMD fragility model (Wide Form)
load_nmd_fragility <- function(species) {
  df <- read_if_exists(species_path(species, "nmd_fragility.tsv"))
  if (is.null(df)) return(NULL)

  df |>
    lowercase_names() |>
    dplyr::select(-dplyr::any_of(c("gene_id", "strand", "model", "cds_length", "zone_length",
                                   "n_transition_fragile_codons", "n_transversion_fragile_codons",
                                   "n_snv_fragile_codons", "n_alt_stop_codons"
                                   ))) |>
    # Normalise count metric stems to "feature first" form.
    rename_if_present(c(
      fragile_codon_count      = "n_fragile_codons",
      alt_stop_count           = "n_alt_stops"
    )) |>
    # Prefix with nmd_, suffix with the mrna region token.
    affix_payload(prefix = "nmd_", suffix = "_mrna", keys = "transcript_id")
}

#' Load Architecture features (Wide Form)
#'
#' v4: architecture metrics are whole-transcript scalars (one value per
#' transcript). They carry the real `mrna` region suffix and "feature first"
#' stems so they obey the region-suffix-last invariant and group cleanly
#' under FEATURE_PATTERNS. Note `intron_length_mean_mrna` is a mild abuse —
#' introns are spliced out of the mRNA — accepted in v4 to keep one region
#' vocabulary; the metric stem still reads correctly.
load_architecture <- function(species) {
  df <- read_if_exists(species_path(species, "architecture.tsv"))
  if (is.null(df)) return(NULL)
  df |>
    lowercase_names() |>
    dplyr::select(-dplyr::any_of(c("gene_id", "strand", "n_exons", "first_exon_length"))) |>
    rename_if_present(c(
      intron_length_mean_mrna        = "intron_mean",
      exon_length_first_mrna         = "first_exon_length",
      exon_length_last_mrna          = "last_exon_length",
      exon_count_internal_mrna       = "n_internal_exons",
      noncoding_length_fraction_mrna = "length_noncoding_fraction"
    ))
}

#' Load uORF features (Updated for new uorf.tsv schema)
#'
#' v4: the whole-transcript uORF scalars (count, presence flag, cap-to-uATG
#' distance) carry the real `mrna` region suffix. Any other `uorf_*` columns
#' in the raw file pass through unchanged — review them if they should also
#' carry a region token.
load_uorfs <- function(species) {
  df <- read_if_exists(species_path(species, "uorf.tsv"))
  if (is.null(df)) return(NULL)
  df |>
    lowercase_names() |>
    dplyr::select(-dplyr::any_of("gene_id")) |>
    rename_if_present(c(
      uorf_count_mrna             = "n_uorfs",
      uorf_present_mrna           = "has_uorf",
      dist_cap_to_first_uatg_mrna = "dist_cap_to_first_uatg"
    ))
}

#' Load Codon and Amino Acid counts (Wide Form)
#'
#' Raw columns are bare codon triplets / single-letter AA codes
#' (`codon_aaa`, `aa_l`, …) and are CDS-only. Codon triplets are folded onto
#' the RNA alphabet first — upstream disagrees on DNA vs RNA spelling per
#' species, see normalise_codon_alphabet(). Per the region-suffix-last
#' invariant the loader then stamps `_cds` on every payload column. The counts
#' are converted to row-normalised fractions in add_codon_aa_fractions().
load_codon_aa_counts <- function(species) {
  df <- read_if_exists(species_path(species, "codon_aa_counts.tsv"))
  if (is.null(df)) return(NULL)
  df |>
    lowercase_names() |>
    normalise_codon_alphabet() |>
    dplyr::select(-dplyr::any_of(c("gene_id", "strand"))) |>
    affix_payload(suffix = "_cds", keys = "transcript_id")
}

#' Load Junctions and Distances (Wide Form)
load_junctions_wide <- function(species) {
  df <- read_if_exists(species_path(species, "junctions.tsv"))
  if (is.null(df)) return(NULL)
  df |>
    lowercase_names() |>
    dplyr::select(-dplyr::any_of(c("gene_id", "strand"))) |>
    rename_if_present(c(
      # Junction counts: feature first, region last.
      junctions_count_5utr = "n_5utr_junctions",
      junctions_count_cds  = "n_cds_junctions",
      junctions_count_3utr = "n_3utr_junctions",
      junctions_count_mrna = "n_mrna_junctions",
      exon_count_mrna      = "n_exons",
      # EEJ distances: metric first, anchor (start/stop) region last.
      eej_dist_upstream_start = "start_dist_closest_upstream",
      eej_dist_downstream_start  = "start_dist_closest_downstream",
      eej_dist_upstream_stop  = "stop_dist_closest_upstream",
      eej_dist_downstream_stop   = "stop_dist_closest_downstream"
    ))
}

#' Load stop-free region sizes.
#' Columns: transcript_id, region, stopfree.
load_stopfree <- function(species) {
  df <- read_if_exists(species_path(species, "stopfree.tsv"))
  if (is.null(df)) return(NULL)
  df |> lowercase_names() |> normalise_region()
}

# --- Wide-form transcript-level loaders --------------------------------------
# These return one row per transcript, no region column (the columns may still
# carry a region token, e.g. cai_cds).

#' Load Codon Adaptation Index.
#' Expected columns: transcript_id, cai. CAI is computed over the CDS, so the
#' column is renamed `cai_cds` to carry its real region token.
load_cai <- function(species) {
  df <- read_if_exists(species_path(species, "cai.tsv"))
  if (is.null(df)) return(NULL)
  df |> 
    dplyr::select(-dplyr::any_of(c("gene_id", "n_codons_cai"))) |>
    lowercase_names() |>
    dplyr::rename(cai_cds = cai)
}


#' Load Alu content (mRNA_stability bin/repeats_on_transcripts.py, hg38 rmsk;
#' see alu_summary.provenance.txt next to the file).
#'
#' The raw columns describe the 3' UTR (the script's --pair-region), plus
#' n_alu_elsewhere for the 5' UTR and CDS, so the whole-mRNA count is their
#' sum. An inverted pair is two Alus in opposite orientation in the 3' UTR,
#' which can fold back into a long duplex; alu_pair_gap_3utr is the smallest
#' gap (nt) between the two members of a pair, NA without a pair.
load_alu <- function(species) {
  df <- read_if_exists(species_path(species, "alu_summary.tsv"), na = c("", "NA"))
  if (is.null(df)) return(NULL)
  df |>
    lowercase_names() |>
    dplyr::transmute(
      transcript_id,
      alu_count_mrna          = n_alu + n_alu_elsewhere,
      alu_count_3utr          = n_alu,
      alu_frac_3utr           = alu_frac,
      alu_inverted_pairs_3utr = n_opposite_pairs,
      alu_pair_gap_3utr       = min_pair_gap
    )
}


#' Load CDS codon-junction dinucleotides (mRNA_stability
#' `bin/01b_metrics.py -m codon_junction`; see the codon_junction.tsv section
#' of that repo's METRICS.md).
#'
#' A junction is position 3 of codon i plus position 1 of codon i+1, over the
#' in-frame CDS with the terminal stop removed. For each of the 16
#' dinucleotides XY:
#'   freq  count(XY) / n_valid: motif density at codon boundaries, the primary
#'         measure (a codon-pair-bias proxy). Not composition-corrected, so it
#'         tracks GC3 and codon usage; the 16 sum to 1 per transcript.
#'   rho   freq(XY) / (f_P3(X) * f_A1(Y)), a junction-specific odds ratio with a
#'         position-specific expectation (our own variant of the Burge et al.
#'         1992 formula). Exploratory only: not for the primary analysis, not
#'         comparable with published whole-sequence rho. 0 is a real value
#'         (both bases occur, the pair does not); NA means base X never sits
#'         at P3, or Y at A1.
#' The table rows decide how they are used: freq is core, rho exploratory only.
#'
#' Upstream `cds_junc_<stat>_<XY>` is renamed `codon_junc_<stat>_<xy>_cds`:
#' lowercase, region token last (§1.2), and a stem that cannot be confused with
#' the exon-exon `junctions_*` columns. `cds_junc_n_valid` (junctions used) is
#' kept as `codon_junc_n_valid_cds`, a never-used bookkeeping column like
#' icshape_nvalid: both stats are noisy for short CDSs, and filtering on it is
#' a choice for an analysis to make, not the loader. The file has one row per
#' manifest transcript (all-NA payload when there is no usable CDS); gene_id is
#' dropped (R12).
load_codon_junction <- function(species) {
  df <- read_if_exists(species_path(species, "codon_junction.tsv"), na = c("", "NA"))
  if (is.null(df)) return(NULL)

  # Upstream order: aa ac ag au ca ... uu (first base varies slowest).
  dinucs <- as.vector(t(outer(c("a", "c", "g", "u"), c("a", "c", "g", "u"), paste0)))
  want   <- c("cds_junc_n_valid",
              paste0("cds_junc_freq_", dinucs), paste0("cds_junc_rho_", dinucs))
  df <- lowercase_names(df)
  # Upstream spells the bases with U; fold a T spelling onto it just in case.
  hit <- grepl("^cds_junc_(freq|rho)_[acgt]{2}$", names(df))
  names(df)[hit] <- chartr("t", "u", names(df)[hit])
  missing <- setdiff(want, names(df))
  if (length(missing)) {
    stop("load_codon_junction: codon_junction.tsv lacks ",
         paste(head(missing, 5), collapse = ", "),
         if (length(missing) > 5) ", ...", call. = FALSE)
  }
  if (anyDuplicated(df$transcript_id)) {
    stop("load_codon_junction: duplicate transcript_id in codon_junction.tsv",
         call. = FALSE)
  }

  df <- df[, c("transcript_id", want)]
  names(df) <- c("transcript_id",
                 paste0(sub("^cds_junc_", "codon_junc_", want), "_cds"))
  df
}


#' Load regulatory-motif bitscore sums (Long Form).
#'
#' One row per (transcript, region) for mRNA, 5' UTR, CDS and 3' UTR: the
#' summed bitscore of every occurrence of the AU-rich element (ARE), Pumilio
#' binding element (PBE) and polyadenylation element (polyA) in that region.
#' 0 means no occurrence, not missing. mRNA = 5' UTR + CDS + 3' UTR.
#'
#' The file's transcript ids are unversioned (it was built on MANE v1.5; the
#' pipeline is on v1.3), so they are mapped onto the versioned ids in
#' transcripts.csv. A cross-check of the two MANE releases found no project
#' transcript whose version differs between them, so matching on the
#' unversioned id joins no score from a changed sequence. Transcripts with no
#' row here (about 1% of the cohort, MANE Select in both releases, cause
#' upstream) stay NA, as do the few built transcripts absent from
#' transcripts.csv (no gene_id, so no half-life either). The file's half_life (identical to halflife.csv) and
#' gene_id are dropped (R12).
load_motif_scores <- function(species) {
  df <- read_if_exists(species_path(species, "motif_scores.tsv"))
  if (is.null(df)) return(NULL)
  tx <- load_transcripts(species)
  if (is.null(tx)) {
    warning("load_motif_scores: transcripts.csv missing, cannot map ",
            "unversioned transcript ids; skipped", call. = FALSE)
    return(NULL)
  }
  id_map <- tx |>
    dplyr::distinct(transcript_id) |>
    dplyr::mutate(tid = sub("\\..*$", "", transcript_id)) |>
    dplyr::distinct(tid, .keep_all = TRUE)

  df <- df |>
    lowercase_names() |>
    normalise_region() |>
    dplyr::select(tid = transcript_id, region, are_score, pbe_score, polya_score)

  n_tx  <- dplyr::n_distinct(df$tid)
  n_hit <- sum(unique(df$tid) %in% id_map$tid)
  message(sprintf("  motif_scores: %d of %d transcripts map to transcripts.csv",
                  n_hit, n_tx))

  df |>
    dplyr::inner_join(id_map, by = "tid") |>
    dplyr::select(transcript_id, region, are_score, pbe_score, polya_score)
}


#' Load nucleotide translation efficiency features (whatever your upstream
#' `nte` step produces). Expected columns: transcript_id plus nte_* columns.
load_nte <- function(species) {
  df <- read_if_exists(species_path(species, "nte.csv"))
  if (is.null(df)) return(NULL)
  df |> lowercase_names()
}


#' Load Agarwal features (shared file, subset by gene_id).
#' Expected columns: gene_id (or ENSID), expression, orfexondensity.
#' `expression` is the Xpresso label: median RPKM across 57 Roadmap epigenomes,
#' linear scale (Agarwal & Shendure 2020), so a cross-tissue level, not the
#' icSHAPE cell type's.
load_agarwal_features <- function(species) {
  df <- read_if_exists(species_path(species, "agarwal_features.csv"))
  if (is.null(df)) return(NULL)
  df <- lowercase_names(df)
  if ("ensid" %in% names(df)) df <- dplyr::rename(df, gene_id = ensid)
  df |> dplyr::select(dplyr::any_of(c("gene_id", "expression", "orfexondensity")))
}

#' Load Gini probing scores (icSHAPE-derived) from a shared long-form file.
#'
#' Replaces the former load_dani_probing. The shared file `gini_long.tsv` holds
#' both species in a `species` column and is LONG over two dimensions:
#' `compartment` (nucleoplasm / cytoplasm) and `region` (mrna / 5utr / cds /
#' 3utr), one `gini` value per (gene_id, compartment, region).
#'
#' Keyed on `gene_id`, NOT transcript_id: the icSHAPE data came from an older
#' annotation whose transcript IDs don't match the rest of the pipeline, but
#' the gene_ids do (and are unversioned, matching transcripts.csv). The new
#' gini pipeline collapsed to one transcript per gene, so each
#' (gene_id, compartment, region) cell is a single value — the pivot below is
#' guaranteed not to produce list-columns. `transcript_id` is dropped; `n_valid`
#' is kept as icshape_nvalid_<compartment>_<region> (see below).
#'
#' Returns wide form keyed on gene_id, with columns `gini_<compartment>_<region>`
#' (region token last, per the schema invariant). Routed through the gene-level
#' join in build_dataset(); gini is therefore broadcast to every transcript of
#' a gene.
load_gini_probing <- function(species) {
  df <- read_if_exists(shared_path("gini_long.tsv"))
  if (is.null(df)) return(NULL)
  
  df <- df |>
    lowercase_names() |>      # MRNA -> mrna handled by normalise_region below
    normalise_region()        # lowercases the region column
  
  if (!"species" %in% names(df)) return(NULL)
  df <- dplyr::filter(df, species == !!species)
  if (nrow(df) == 0) return(NULL)
  
  gini_wide <- df |>
    dplyr::select(dplyr::any_of(c("gene_id", "compartment", "region", "gini"))) |>
    tidyr::pivot_wider(
      id_cols     = gene_id,
      names_from  = c(compartment, region),
      values_from = gini,
      names_glue  = "gini_{compartment}_{region}"
    )

  # n_valid: positions with usable icSHAPE reactivity, i.e. the coverage the
  # Gini was estimated from. A measurement covariate, not a feature of the
  # mRNA. Named icshape_nvalid_* so the ^gini_ pattern does not claim it.
  if (!"n_valid" %in% names(df)) return(gini_wide)
  nvalid_wide <- df |>
    dplyr::select(dplyr::any_of(c("gene_id", "compartment", "region", "n_valid"))) |>
    tidyr::pivot_wider(
      id_cols     = gene_id,
      names_from  = c(compartment, region),
      values_from = n_valid,
      names_glue  = "icshape_nvalid_{compartment}_{region}"
    )
  dplyr::left_join(gini_wide, nvalid_wide, by = "gene_id")
}

#' Load sequence-family assignments from the shared clustering seam.
#'
#' `family.tsv` is produced by the Python side of the pipeline (see
#' FAMILY_CLUSTERING.md) and is the ONLY artefact this side reads from it —
#' never the alignment table. One row per gene, wide over clustering levels,
#' with a family ID and size at each of strict / medium / loose.
#'
#' Keyed on `gene_id`, NOT transcript_id, for the same reason as
#' load_gini_probing(): gene_id is the stable join key across the pipeline.
#' The file's own `transcript_id` column is dropped rather than joined on —
#' load_transcripts() owns that column, and carrying a second copy produces
#' the `transcript_id.x` / `.y` collision R12 exists to prevent. (It was
#' verified to match the v8 human cache exactly, version suffix included, so
#' nothing is lost by preferring the gene key.)
#'
#' A cohort is a set of datasets clustered TOGETHER, so a species absent from
#' the cohort has no meaningful family assignment — orthologues merging across
#' species is the point of pooling them, and a species clustered alone would
#' get labels that silently fail to block cross-species leakage. Returning
#' NULL for such a species is therefore correct, not a degradation: the
#' columns are absent for that species, and any blocked-CV consumer of a
#' stacked `build_all()` frame must guard on their presence.
#'
#' Three columns of the seam are deliberately NOT ingested — see FAMILY_COLS
#' in config.R for why.
#'
#' Every gene in the cohort appears, singletons included, so the join is
#' lossless and `NA` never appears in a `family_id_*` column for a gene the
#' clustering saw. Genes the clustering did NOT see (rows that reached the
#' cache via the half-life join without sequence features) do get NA — that is
#' a genuine absence and is asserted on rather than hidden.
#'
#' @param species Character, one of names(SPECIES_CONFIG).
#' @return A wide tibble keyed on gene_id with the FAMILY_COLS columns, or
#'   NULL if the file is missing or holds no rows for this species.
load_family <- function(species) {
  df <- read_if_exists(shared_path("family.tsv"))
  if (is.null(df)) return(NULL)

  df <- lowercase_names(df)

  if (!"species" %in% names(df)) {
    warning("family.tsv has no species column — skipped")
    return(NULL)
  }
  df <- dplyr::filter(df, species == !!species)
  if (nrow(df) == 0) {
    message("  skip (no rows for ", species, "): ", shared_path("family.tsv"))
    return(NULL)
  }

  # One row per gene is the seam's contract. A breach means the cohort listed
  # a dataset twice, or two datasets share a species label — either way the
  # join below would multiply rows, so fail here where the cause is visible.
  if (anyDuplicated(df$gene_id)) {
    stop("family.tsv has duplicate gene_id values for species '", species,
         "' — the cohort config is wrong (a dataset listed twice, or two ",
         "datasets sharing a species label)")
  }

  df |>
    dplyr::rename(family_searched          = searched,
                  family_had_internal_stop = had_internal_stop) |>
    dplyr::select(dplyr::all_of(c("gene_id", FAMILY_COLS)))
}


#' Provenance for the family seam: which clustering run produced it.
#'
#' `family.tsv` carries no record of the `<search_hash>` it came from, so a
#' re-clustered cohort would replace it with a file that looks identical and
#' joins identically while assigning different families. Checksumming it at
#' ingest makes "which family run is this cache / split traceable to" an
#' answerable question after the fact.
#'
#' @return A list(path, md5, mtime, n_rows), or NULL if the file is absent.
family_provenance <- function() {
  path <- shared_path("family.tsv")
  if (!file.exists(path)) return(NULL)
  list(
    path   = path,
    md5    = unname(tools::md5sum(path)),
    mtime  = file.info(path)$mtime,
    n_rows = length(readLines(path, warn = FALSE)) - 1L
  )
}


#' #' Load Dani probing data (icSHAPE + Keth-seq) from a shared file.
#' #'
#' #' The shared file holds data for multiple genomes in genome-suffixed columns
#' #' (e.g. `icSHAPE_hg38_*` vs `icSHAPE_mm10_*`). This picks the right subset
#' #' for the requested species using SPECIES_CONFIG[[species]]$dani patterns,
#' #' and renames them to generic `shape_*` / `keth_*` columns.
#' load_dani_probing <- function(species) {
#'   df <- read_if_exists(shared_path("dani_probing.csv"))
#'   if (is.null(df)) return(NULL)
#' 
#'   cfg <- SPECIES_CONFIG[[species]]$dani
#'   id_cols <- c("gene_name", "transcript_id", "gene_id")
#'   id_cols <- intersect(id_cols, names(df))
#' 
#'   # Pull id columns + shape/keth columns for this species + any extras
#'   keep <- c(
#'     id_cols,
#'     grep(cfg$shape_pattern, names(df), value = TRUE),
#'     grep(cfg$keth_pattern,  names(df), value = TRUE),
#'     intersect(cfg$extra_cols, names(df))
#'   )
#'   df <- df[, unique(keep), drop = FALSE]
#' 
#'   # Rename: icSHAPE_hg38_* → shape_*, Keth_seq_hg38_* → keth_*
#'   names(df) <- stringr::str_replace(names(df), cfg$shape_pattern, "shape")
#'   names(df) <- stringr::str_replace(names(df), cfg$keth_pattern,  "keth")
#'   names(df) <- tolower(names(df))
#'   # Drop any columns containing the string "cvg"
#'   df <- df[, !grepl("cvg", names(df)), drop = FALSE]
#'   df <- affix_payload(df, suffix = "_mrna", keys = c("gene_name", "pairwise_identy_CDS"))
#'   df
#' }


# --- Internal helpers --------------------------------------------------------

# Reduce a list of optional (possibly NULL) dataframes by full_join on an id.
Reduce_safely_by_id <- function(dfs, id_col) {
  dfs <- Filter(Negate(is.null), dfs)
  if (length(dfs) == 0) return(NULL)
  Reduce(function(a, b) dplyr::full_join(a, b, by = id_col), dfs)
}
