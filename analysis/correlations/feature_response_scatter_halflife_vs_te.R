# =============================================================================
# Feature x two-response correlation scatter: half-life vs TE (main version)
# =============================================================================
# THE feature-correlation scatter. Each point is a feature in one region,
# placed by its correlation with half-life (x) and translation efficiency (y).
# It replaces feature_response_scatter.R and its plots (te_vs_halflife
# "included" / top_3 / top_1, and the earlier halflife_vs_te_top30); that file
# is deleted and feature_response_scatter() now lives only here.
#
# Main plot (runner below), output feature_response_scatter_halflife_vs_te.*:
#   - core features, with all codons and amino acids; stop-free length in the
#     5' UTR only; codons labelled "cdn.<x>%" on this plot only
#     (short_name_overrides; the feature table keeps "codon.<x>%")
#   - points with p <= 1e-100 on either axis labelled (label_p; label_quantile
#     labels a top fraction by distance instead)
#   - square panel, both axes fixed at +/-0.6, ticks every 0.1
#   - per-axis p-value bands at 1e-2 / 1e-25 / 1e-100 / 1e-250 (cross style;
#     band_style = "box" bands by the smaller p instead)
#   - codon and amino-acid points drawn first (underneath), points at alpha 0.7
#
# Quadrant tables: analysis/correlations/quadrant_export.R.
#
# Sourcing this file at top level runs the runner. To get the function only:
#   e <- new.env(); sys.source("analysis/correlations/feature_response_scatter_halflife_vs_te.R", envir = e)
#   out <- e$feature_response_scatter(build_dataset("human"))
#
# Other uses of the function:
#   # One point per (group, region), noise filtered:
#   feature_response_scatter(df, collapse = "region", noise_filter = 0.1)
#   # Structure features only:
#   feature_response_scatter(df, include = "structure")
#   # Saluki diagnostic: which features explain Saluki's residuals?
#   feature_response_scatter(df, response_x = "saluki_prediction",
#                            response_y = "prediction_difference",
#                            exclude_columns = c("^halflife$"))
# =============================================================================

source("R/load_all.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(purrr)
  library(tibble)
})


#' Scatter of feature correlations against two responses.
#'
#' @param df             Dataframe from build_dataset() or build_all().
#' @param response_x     Character. Column for the x-axis correlation.
#' @param response_y     Character. Column for the y-axis correlation.
#' @param method         Correlation method (default "spearman").
#' @param include        Selection tokens: "core" (default), "exploratory",
#'                       "model", or supergroup / group / feature ids. See
#'                       select_features().
#' @param exclude        Tokens to subtract from `include`. NULL = none.
#' @param regions        Region tokens to keep ("5utr", "cds", ...). NULL
#'                       (default) = all. A named list restricts features
#'                       individually, e.g. list(stopfree = "mrna"); see
#'                       select_features().
#' @param collapse       "none" (one point per column, default), "region" (one
#'                       point per group × region — median r), or "group" (one
#'                       point per group — median r across all members).
#' @param max_features   Integer or NULL (default). When set, keep at most this
#'                       many points per (species, group) by distance from
#'                       origin: max_features = 3 shows only the three most
#'                       informative members per group. Applied after
#'                       noise_filter and `top_n`, before label selection.
#' @param top_n          Named list: feature id -> integer. Trims a family to
#'                       its N strongest members, so you can cap codon_freqs
#'                       at 2 while leaving other features unconstrained.
#'                       Ranked here by distance from origin (both responses),
#'                       max across species so panel selections stay
#'                       consistent; applied after noise_filter.
#' @param noise_filter   Numeric. Drop points with distance-from-origin below
#'                       this. 0 (default) = no filter. Try 0.1 to declutter.
#' @param label_quantile Numeric in [0, 1]. Label the top (1 - q) fraction by
#'                       distance from origin. Default 0.9 = label top 10%.
#'                       Ignored when `label_p` is set.
#' @param label_p        Numeric in (0, 1] or NULL (default). When set, label
#'                       every point whose raw p-value reaches this on either
#'                       axis (min(p_x, p_y) <= label_p), instead of using
#'                       label_quantile. Same raw p as the bands, so with
#'                       label_p equal to a band tier, the labelled points
#'                       are those outside that tier's band on at least one
#'                       axis. Per-column only (collapse = "none").
#' @param exclude_columns Regex patterns of columns to drop. Default = R10
#'                       derived-prediction set, unless response_x or
#'                       response_y is one of them (in which case it's
#'                       auto-removed from the list).
#' @param min_n          Minimum non-NA pairs to compute a correlation.
#' @param formatter      Display formatter (default format_col_name).
#' @param palette        Named colour vector keyed by feature id.
#'                       Default FEATURE_GROUP_COLOURS.
#' @param shapes         Named shape vector keyed by region token.
#'                       Default REGION_SHAPES.
#' @param axis_title_size Axis title font size.
#' @param axis_text_size  Axis tick-number font size.
#' @param axis_step       Spacing of tick labels and major gridlines on both
#'                       axes (default 0.1).
#' @param axis_limit      Both axes run from -axis_limit to +axis_limit on a
#'                       square panel (default 0.6). NULL = fit to the data,
#'                       panel shape free.
#' @param short_name_overrides Named character, feature id -> short-name
#'                       template, overriding the table's Display Short name
#'                       for this plot only (point labels and legend), e.g.
#'                       c(codon_freqs = "cdn.<x>%"). `<x>` stands for the
#'                       member token, as in the table. NULL = table names.
#' @param p_tiers         Raw p-value cutoffs for the significance bands
#'                       (default 1e-2, 1e-25, 1e-100, 1e-250: band edges
#'                       near |rho| 0.025, 0.1, 0.2, 0.3 for half-life at
#'                       n ~ 12,000). Doubles bottom out near 1e-308, so
#'                       tiers much past 1e-300 cannot be drawn. Each tier is
#'                       drawn per axis as the |rho| a correlation needs to
#'                       reach that p, so bands are crosses, not circles.
#'                       NULL = no bands.
#' @param band_style      "cross" (default): per-axis bands, shaded where
#'                       that axis has not reached the tier. "box": nested
#'                       rectangles, shaded where neither axis has, i.e.
#'                       banded by the stronger of the two p-values. Neither
#'                       combines the p-values (that would give ellipses).
#' @param band_fill       Band colour (default "grey40").
#' @param band_alpha      Opacity of one band layer (default 0.09); bands
#'                       stack, so the centre is darkest.
#' @param point_alpha     Point opacity (default 0.7).
#' @param underneath_groups Feature ids whose points are drawn first, under
#'                       everything else (default codons and amino acids,
#'                       84 points that would otherwise cover the rest).
#'                       NULL = data order.
#' @param repel_args      Named list overriding ggrepel::geom_text_repel()
#'                       settings (see `repel_defaults` in the body).
#' @return list(plot, table). Table columns:
#'   species, variable, group, supergroup, region, n_x, correlation_x,
#'   p_value_x, q_x, n_y, correlation_y, p_value_y, q_y,
#'   distance_from_origin, labelled.
#' @export
feature_response_scatter <- function(df,
                                     response_x     = "halflife",
                                     response_y     = "translation_efficiency",
                                     method         = c("spearman", "pearson",
                                                        "kendall"),
                                     include        = "core",
                                     exclude        = NULL,
                                     regions        = NULL,
                                     collapse       = c("none", "region",
                                                        "group"),
                                     max_features   = NULL,
                                     top_n          = NULL,
                                     noise_filter   = 0,
                                     label_quantile = 0.9,
                                     label_p        = NULL,
                                     exclude_columns = c("^saluki_prediction$",
                                                         "^prediction_difference$"),
                                     min_n          = 30,
                                     formatter      = format_col_name,
                                     palette        = NULL,
                                     shapes         = NULL,
                                     axis_title_size = 16,
                                     axis_text_size  = 14,
                                     axis_step       = 0.1,
                                     axis_limit      = 0.6,
                                     p_tiers         = 10^-c(2, 25, 100, 250),
                                     short_name_overrides = NULL,
                                     band_style      = c("cross", "box"),
                                     band_fill       = "grey40",
                                     band_alpha      = 0.09,
                                     point_alpha     = 0.7,
                                     underneath_groups = c("codon_freqs",
                                                           "aa_freqs"),
                                     repel_args      = list()) {

  method     <- match.arg(method)
  band_style <- match.arg(band_style)
  collapse <- match.arg(collapse)
  if (is.null(palette)) palette <- FEATURE_GROUP_COLOURS
  if (is.null(shapes))  shapes  <- REGION_SHAPES

  # --- R5: guard ----------------------------------------------------------
  if (!response_x %in% names(df)) stop("response_x '", response_x, "' not in df")
  if (!response_y %in% names(df)) stop("response_y '", response_y, "' not in df")
  if (!"species" %in% names(df)) {
    stop("species column missing — pipeline invariant violated")
  }
  if (response_x == response_y) {
    stop("response_x and response_y must differ")
  }
  if (label_quantile < 0 || label_quantile >= 1) {
    stop("label_quantile must be in [0, 1)")
  }
  if (!is.null(label_p)) {
    if (!is.numeric(label_p) || length(label_p) != 1 ||
        label_p <= 0 || label_p > 1) {
      stop("label_p must be a single number in (0, 1], or NULL")
    }
    if (collapse != "none") {
      stop("label_p needs per-column p-values; use label_quantile with ",
           "collapse = \"", collapse, "\"")
    }
  }
  if (!is.null(max_features) && (!is.numeric(max_features) ||
                                 length(max_features) != 1 ||
                                 max_features < 1 ||
                                 max_features != floor(max_features))) {
    stop("max_features must be a positive integer or NULL")
  }

  # Don't exclude a response if the user is correlating against it
  exclude_columns <- exclude_columns[!vapply(exclude_columns, function(rgx) {
    grepl(rgx, response_x) || grepl(rgx, response_y)
  }, logical(1))]

  # --- Enumerate candidate columns ----------------------------------------
  # Family trimming (`top_n`) is done below, on distance from origin, because
  # this figure has two responses; select_features() ranks against one.
  sel <- select_features(df, include, exclude, regions = regions)
  col_to_group <- stats::setNames(as.list(sel$feature_id), sel$column)

  candidates <- names(col_to_group)

  # Apply column exclusions
  for (rgx in exclude_columns) {
    candidates <- candidates[!vapply(candidates, function(c) grepl(rgx, c),
                                     logical(1))]
  }

  # Never include the responses themselves
  candidates <- setdiff(candidates, c(response_x, response_y))

  if (length(candidates) == 0) {
    stop("No candidate features after filtering — check `include`, `exclude` and `exclude_columns`")
  }

  # --- Per-species correlation computation --------------------------------
  has_species <- length(unique(df$species)) > 1

  compute_one <- function(sub, sp_label) {
    purrr::map_dfr(candidates, function(co) {
      v  <- sub[[co]]
      vx <- sub[[response_x]]
      vy <- sub[[response_y]]

      ok_x <- !is.na(v) & !is.na(vx)
      ok_y <- !is.na(v) & !is.na(vy)

      if (sum(ok_x) < min_n || sum(ok_y) < min_n) return(tibble::tibble())
      if (length(unique(v[ok_x])) < 2 ||
          length(unique(v[ok_y])) < 2) return(tibble::tibble())

      ct_x <- suppressWarnings(stats::cor.test(
        v[ok_x], vx[ok_x], method = method, exact = FALSE
      ))
      ct_y <- suppressWarnings(stats::cor.test(
        v[ok_y], vy[ok_y], method = method, exact = FALSE
      ))

      tibble::tibble(
        species       = sp_label,
        variable      = co,
        group         = col_to_group[[co]],
        n_x           = sum(ok_x),
        correlation_x = unname(ct_x$estimate),
        p_value_x     = ct_x$p.value,
        n_y           = sum(ok_y),
        correlation_y = unname(ct_y$estimate),
        p_value_y     = ct_y$p.value
      )
    })
  }

  result <- if (has_species) {
    purrr::map_dfr(unique(df$species), function(sp) {
      compute_one(df |> dplyr::filter(species == sp), sp)
    })
  } else {
    compute_one(df, unique(df$species)[1])
  }

  if (nrow(result) == 0) {
    stop("No correlations computed — try lowering min_n or check coverage")
  }

  # --- Region extraction (REGIONS-aware) ----------------------------------
  # A region-less feature (te) sits in the mrna slot, as in the other
  # region-aware plots; anything else with no region token stays "none".
  result <- result |>
    dplyr::mutate(
      region     = dplyr::coalesce(column_regions(variable, group), "none"),
      supergroup = dplyr::coalesce(supergroup_of(group), "other")
    )

  # --- BH q-values, per species, per response axis ------------------------
  result <- result |>
    dplyr::group_by(species) |>
    dplyr::mutate(
      q_x = stats::p.adjust(p_value_x, method = "BH"),
      q_y = stats::p.adjust(p_value_y, method = "BH")
    ) |>
    dplyr::ungroup()

  # --- Collapse if requested ----------------------------------------------
  if (collapse != "none") {
    grp_cols <- switch(collapse,
                       region = c("species", "group", "region"),
                       group  = c("species", "group"))

    result <- result |>
      dplyr::group_by(dplyr::across(dplyr::all_of(grp_cols))) |>
      dplyr::summarise(
        n_variables       = dplyr::n(),
        representative    = variable[which.max(abs(correlation_x) +
                                               abs(correlation_y))],
        correlation_x     = stats::median(correlation_x, na.rm = TRUE),
        correlation_y     = stats::median(correlation_y, na.rm = TRUE),
        n_x               = stats::median(n_x, na.rm = TRUE),
        n_y               = stats::median(n_y, na.rm = TRUE),
        q_x               = stats::median(q_x, na.rm = TRUE),
        q_y               = stats::median(q_y, na.rm = TRUE),
        .groups = "drop"
      ) |>
      dplyr::mutate(
        # Variable name: synthetic, useful for the table identifier
        variable   = if (collapse == "region") {
          paste(group, region, sep = "__")
        } else {
          group
        },
        # Recompute supergroup (collapse may have dropped it)
        supergroup = dplyr::coalesce(supergroup_of(group), "other"),
        # Drop region in group-only collapse
        region     = if (collapse == "group") "none" else region
      )
  }

  # --- Distance + noise filter --------------------------------------------
  result <- result |>
    dplyr::mutate(
      distance_from_origin = sqrt(correlation_x^2 + correlation_y^2)
    ) |>
    dplyr::filter(distance_from_origin >= noise_filter)

  if (nrow(result) == 0) {
    stop("All points filtered out — noise_filter too high?")
  }

  # --- Family trim (top_n) --------------------------------------------------
  # Rank by max distance across species so panel selections stay consistent.
  if (length(top_n) > 0) {
    for (g in names(top_n)) {
      n_keep <- top_n[[g]]
      if (!any(result$group == g)) next

      keep_vars <- result |>
        dplyr::filter(group == g) |>
        dplyr::group_by(variable) |>
        dplyr::summarise(max_dist = max(distance_from_origin, na.rm = TRUE),
                         .groups = "drop") |>
        dplyr::arrange(dplyr::desc(max_dist)) |>
        dplyr::slice_head(n = n_keep) |>
        dplyr::pull(variable)

      result <- result |>
        dplyr::filter(group != g | variable %in% keep_vars)
    }
  }

  # --- max_features: keep top N per (species, group) by distance -----------
  if (!is.null(max_features)) {
    result <- result |>
      dplyr::group_by(species, group) |>
      dplyr::slice_max(order_by = distance_from_origin,
                       n = max_features, with_ties = FALSE) |>
      dplyr::ungroup()
  }

  if (nrow(result) == 0) {
    stop("All points filtered out — max_features too restrictive?")
  }

  # --- Label selection -----------------------------------------------------
  # By p-value: label anything significant at label_p on either axis.
  # Otherwise, per species, threshold at the requested quantile of distance.
  if (!is.null(label_p)) {
    result <- result |>
      dplyr::mutate(labelled = pmin(p_value_x, p_value_y) <= label_p)
  } else {
    result <- result |>
      dplyr::group_by(species) |>
      dplyr::mutate(
        .thr     = stats::quantile(distance_from_origin,
                                   probs = label_quantile, na.rm = TRUE),
        labelled = distance_from_origin >= .thr
      ) |>
      dplyr::ungroup() |>
      dplyr::select(-.thr)
  }

  # --- Display labels (R4) -------------------------------------------------
  # group_label() dispatches per element: selection keys (feature / group /
  # supergroup) via format_group_name(); anything else via format_col_name().
  # The key sets are read from the registries rather than hardcoded, so adding
  # a supergroup cannot silently mislabel it.
  group_label <- function(g) {
    selection_keys <- c(names(FEATURE_PATTERNS), names(FEATURE_GROUPS),
                        names(SUPERGROUPS), "other")
    ifelse(g %in% selection_keys,
           format_group_name(g, kind = "auto"),
           formatter(g))
  }

  result <- result |>
    dplyr::mutate(
      display_label = dplyr::case_when(
        collapse == "group"  ~ group_label(group),
        collapse == "region" ~ paste0(
          group_label(group),
          ifelse(region == "none", "",
                 paste0(" — ", format_col_name(region)))
        ),
        TRUE                 ~ format_metric_name(variable)
      )
    )

  # --- Plot-only short-name overrides ---------------------------------------
  # The feature table stays the source of truth; an override renames a
  # feature on this plot only, and is passed explicitly by the caller so the
  # change is recorded where the plot is made. A point label is rewritten
  # only if it matches the table's template for that feature (with <x> as a
  # wildcard), so labels built some other way are left alone.
  short_names <- FEATURE_SHORT_NAMES
  if (length(short_name_overrides) > 0) {
    unknown <- setdiff(names(short_name_overrides), names(FEATURE_SHORT_NAMES))
    if (length(unknown) > 0) {
      stop("short_name_overrides: unknown feature id(s): ",
           paste(unknown, collapse = ", "))
    }
    rx_escape <- function(s) gsub("([][{}()^$.|*+?\\\\])", "\\\\\\1", s)
    for (g in names(short_name_overrides)) {
      old_tpl <- FEATURE_SHORT_NAMES[[g]]
      new_tpl <- short_name_overrides[[g]]
      rows    <- result$group == g
      if (grepl("<x>", old_tpl, fixed = TRUE)) {
        parts   <- strsplit(old_tpl, "<x>", fixed = TRUE)[[1]]
        pattern <- paste0("^", rx_escape(parts[1]), "(.+)",
                          rx_escape(if (length(parts) > 1) parts[2] else ""),
                          "$")
        repl    <- gsub("<x>", "\\\\1", gsub("\\\\", "\\\\\\\\", new_tpl))
        # Codon / aa labels are built in format_single_name(), not read from
        # the table; if the two ever drift apart, say so rather than leave
        # the old names silently in place.
        matched <- grepl(pattern, result$display_label[rows])
        if (any(rows) && !all(matched)) {
          warning("short_name_overrides: ", sum(!matched), " ", g,
                  " label(s) do not match the table template '", old_tpl,
                  "' and were left unchanged")
        }
        result$display_label[rows] <- sub(pattern, repl,
                                          result$display_label[rows])
      } else {
        result$display_label[rows & result$display_label == old_tpl] <- new_tpl
      }
    }
    short_names[names(short_name_overrides)] <- short_name_overrides
  }

  result <- result |>
    dplyr::mutate(label_text = ifelse(labelled, display_label, NA_character_))

  # --- Build the plot ------------------------------------------------------
  # Colour aesthetic is group; legend label reuses the same per-element
  # dispatch as the in-plot labels.
  # The legend uses each feature's short name; collapsed group / supergroup
  # keys have none, so they keep the in-plot label.
  # Placeholders in a short name (nt.<x>%) are stripped: the legend names the
  # feature, not one of its members.
  legend_labeller <- function(g) {
    short <- gsub("\\.?<[^>]*>", "", short_names[g])
    ifelse(g %in% names(short_names), short, group_label(g))
  }

  # Make the categorical axes factors so legend ordering is consistent
  # Draw order: ggplot draws points in row order, so the many small-effect
  # codon / amino-acid points go first and sit underneath the rest
  # (the returned table keeps its original order)
  result$.row <- seq_len(nrow(result))
  if (length(underneath_groups) > 0) {
    result <- result[order(!(result$group %in% underneath_groups)), ]
  }

  group_order <- intersect(names(palette), unique(result$group))
  result$group_f <- factor(result$group, levels = group_order)
  shape_order <- intersect(names(shapes), unique(result$region))
  result$region_f <- factor(result$region, levels = shape_order)

  axis_x_lab <- sprintf("Correlation with %s", formatter(response_x))
  axis_y_lab <- sprintf("Correlation with %s", formatter(response_y))

  title <- sprintf("Feature correlations: %s vs %s",
                   formatter(response_x), formatter(response_y))
  subtitle_bits <- character()
  if (collapse != "none") {
    subtitle_bits <- c(subtitle_bits,
                       paste0("collapsed by ", collapse,
                              " (median ", method, ")"))
  } else {
    subtitle_bits <- c(subtitle_bits, paste0("per-column ", method))
  }
  if (noise_filter > 0) {
    subtitle_bits <- c(subtitle_bits,
                       sprintf("noise filter |r| >= %.2f", noise_filter))
  }
  if (!is.null(max_features)) {
    subtitle_bits <- c(subtitle_bits,
                       sprintf("top %d per group", as.integer(max_features)))
  }
  subtitle_bits <- c(subtitle_bits,
                     if (!is.null(label_p)) {
                       sprintf("labelled: p <= %.0e on either axis", label_p)
                     } else {
                       sprintf("top %d%% labelled",
                               round((1 - label_quantile) * 100))
                     })

  # Fixed symmetric axes: warn rather than silently clip a point
  if (!is.null(axis_limit)) {
    out_of_range <- abs(result$correlation_x) > axis_limit |
                    abs(result$correlation_y) > axis_limit
    if (any(out_of_range)) {
      warning(sum(out_of_range), " point(s) fall outside +/-", axis_limit,
              ": ", paste(result$variable[out_of_range], collapse = ", "))
    }
  }

  # Ticks every `axis_step` on both axes, covering the data range (or the
  # fixed limits)
  tick_seq <- function(v) {
    if (!is.null(axis_limit)) v <- c(-axis_limit, axis_limit)
    # round(): -6 * 0.1 is -0.6000000000000001, which falls just outside
    # the -0.6 limit and drops the end tick
    round(seq(floor(min(v, 0) / axis_step + 1e-9) * axis_step,
              ceiling(max(v, 0) / axis_step - 1e-9) * axis_step,
              by = axis_step), 10)
  }
  fmt_tick <- function(x) sprintf("%.1f", round(x, 10))

  # Label placement. force_pull < 1 weakens the pull back towards each point,
  # so labels can sit further away (longer connecting segments); higher
  # max.iter / max.time let the solver keep searching for free positions.
  # Fixed seed = reproducible layout.
  repel_defaults <- list(
    size = 4, max.overlaps = Inf,
    box.padding = 0.5, point.padding = 0.2,
    force = 1, force_pull = 0.1,
    max.iter = 50000, max.time = 10,
    min.segment.length = 0, segment.size = 0.3, segment.alpha = 0.6,
    seed = 3, show.legend = FALSE, na.rm = TRUE
  )
  repel_args_final <- utils::modifyList(repel_defaults, repel_args)

  # --- Significance bands ----------------------------------------------------
  # Each axis is tested on its own, so each p tier gives one |rho| cutoff per
  # axis: a vertical band around x = 0 (response_x) and a horizontal band
  # around y = 0 (response_y). The bands are drawn translucent and stacked,
  # so the shade deepens towards the axes and is darkest in the centre, where
  # neither response passes; the two p-values are never combined.
  # Cutoff: invert the t approximation cor.test() uses (exact = FALSE) at the
  # median n of that axis. n varies little between features, so the band edge
  # moves by < 0.002 in rho.
  bands <- NULL
  if (length(p_tiers) > 0 && method == "kendall") {
    warning("p_tiers: band cutoffs need the t approximation, not available ",
            "for Kendall; bands not drawn")
  } else if (length(p_tiers) > 0) {
    p_tiers <- sort(p_tiers, decreasing = TRUE)   # weakest tier first
    rho_cut <- function(n, p) {
      t <- stats::qt(p / 2, df = n - 2, lower.tail = FALSE)
      t / sqrt(n - 2 + t^2)
    }
    bands <- result |>
      dplyr::group_by(species) |>
      dplyr::summarise(n_x = stats::median(n_x), n_y = stats::median(n_y),
                       .groups = "drop") |>
      tidyr::crossing(tier = seq_along(p_tiers)) |>
      dplyr::mutate(p     = p_tiers[tier],
                    rho_x = rho_cut(n_x, p),
                    rho_y = rho_cut(n_y, p))

    band_rects <- if (band_style == "cross") {
      # Shaded where that axis has not reached the tier
      dplyr::bind_rows(
        bands |> dplyr::transmute(species, tier,
                                  xmin = -rho_x, xmax = rho_x,
                                  ymin = -Inf,   ymax = Inf),
        bands |> dplyr::transmute(species, tier,
                                  xmin = -Inf,   xmax = Inf,
                                  ymin = -rho_y, ymax = rho_y)
      )
    } else {
      # Shaded where neither axis has reached the tier: outside the box,
      # the stronger of the two p-values is at or below it
      bands |> dplyr::transmute(species, tier,
                                xmin = -rho_x, xmax = rho_x,
                                ymin = -rho_y, ymax = rho_y)
    }
    band_title <- if (band_style == "cross") {
      "p-value (each axis)"
    } else {
      # Short response names keep the legend narrow; the feature table has
      # no short form for TE
      short_resp <- function(r) {
        abbrev <- c(halflife = "half-life", translation_efficiency = "TE")
        if (r %in% names(abbrev)) abbrev[[r]] else formatter(r)
      }
      sprintf("Smaller p (%s or %s)", short_resp(response_x),
              short_resp(response_y))
    }

    # Legend: one key per region between tiers, from the centre outwards.
    # The region inside tier k's cutoff but outside tier k-1's carries
    # (K - k + 1) stacked layers; its key shows that cumulative shade,
    # blended onto the panel background so it matches what is drawn.
    # Keys name only each region's upper bound ("p <= 1e-25" rather than
    # "1e-100 < p <= 1e-25"): shorter, and the shading order gives the rest.
    sup <- function(e) chartr("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻",
                              as.character(e))
    p_lab <- function(p) {
      e <- log10(p)
      if (abs(e - round(e)) < 1e-9) paste0("10", sup(round(e))) else format(p)
    }
    K <- length(p_tiers)
    tier_labels <- c(
      paste0("p > ", p_lab(p_tiers[1])),
      vapply(p_tiers, function(t) paste0("p ≤ ", p_lab(t)), character(1))
    )
    band_rects$tier_f <- factor(tier_labels[band_rects$tier],
                                levels = tier_labels)

    blend <- function(alpha) {
      fg <- grDevices::col2rgb(band_fill) / 255
      bg <- grDevices::col2rgb("grey95") / 255
      mix <- alpha * fg + (1 - alpha) * bg
      grDevices::rgb(mix[1], mix[2], mix[3])
    }
    key_fill <- vapply(c(K:1, 0), function(n_layers) {
      blend(1 - (1 - band_alpha)^n_layers)
    }, character(1))
  }

  p <- ggplot2::ggplot(
    result,
    ggplot2::aes(x = correlation_x, y = correlation_y)
  )

  if (!is.null(bands)) {
    p <- p +
      ggplot2::geom_rect(
        data = band_rects, inherit.aes = FALSE,
        ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                     fill = tier_f),
        alpha = band_alpha, colour = NA
      ) +
      ggplot2::scale_fill_manual(
        values = stats::setNames(rep(band_fill, K + 1), tier_labels),
        limits = tier_labels, drop = FALSE,
        name   = band_title
      )
  }

  p <- p +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                        colour = "grey50", linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                        colour = "grey50", linewidth = 0.4) +
    ggplot2::geom_point(
      ggplot2::aes(colour = group_f, shape = region_f),
      size = 3, alpha = point_alpha, stroke = 0.7
    ) +
    do.call(ggrepel::geom_text_repel, c(
      list(mapping = ggplot2::aes(label = label_text, colour = group_f)),
      repel_args_final
    )) +
    ggplot2::scale_colour_manual(
      values = palette,
      labels = legend_labeller,
      name   = "Feature group",
      drop   = TRUE
    ) +
    ggplot2::scale_shape_manual(
      values = shapes,
      labels = function(r) ifelse(r %in% names(REGION_DISPLAYS) &
                                  nzchar(REGION_DISPLAYS[r]),
                                  REGION_DISPLAYS[r], formatter(r)),
      name   = "Region",
      drop   = TRUE
    ) +
    ggplot2::scale_x_continuous(breaks = tick_seq(result$correlation_x),
                                labels = fmt_tick) +
    ggplot2::scale_y_continuous(breaks = tick_seq(result$correlation_y),
                                labels = fmt_tick) +
    (if (is.null(axis_limit)) {
      ggplot2::coord_cartesian(clip = "off")
    } else {
      # Square panel, exactly +/- axis_limit on both axes (no padding)
      ggplot2::coord_fixed(ratio = 1,
                           xlim = c(-axis_limit, axis_limit),
                           ylim = c(-axis_limit, axis_limit),
                           expand = FALSE, clip = "off")
    }) +
    ggplot2::labs(
      title    = title,
      #subtitle = paste(subtitle_bits, collapse = " · "),
      x        = axis_x_lab,
      y        = axis_y_lab
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      plot.title       = ggplot2::element_text(size = 14, face = "bold"),
      plot.subtitle    = ggplot2::element_text(size = 10, colour = "grey30"),
      legend.position  = "right",
      legend.title     = ggplot2::element_text(face = "bold"),
      legend.text      = ggplot2::element_text(size = 12),
      legend.key.size  = ggplot2::unit(0.8, "lines"),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "grey82",
                                               linewidth = 0.3),
      axis.title       = ggplot2::element_text(size = axis_title_size),
      axis.text        = ggplot2::element_text(size = axis_text_size,
                                               colour = "black"),
      panel.background  = ggplot2::element_rect(fill = "grey95")
    ) +
    ggplot2::guides(
      colour = ggplot2::guide_legend(order = 1, ncol = 1,
                                     override.aes = list(size = 3, alpha = 1)),
      shape  = ggplot2::guide_legend(order = 2,
                                     override.aes = list(size = 3))
    )

  if (!is.null(bands)) {
    p <- p + ggplot2::guides(
      fill = ggplot2::guide_legend(order = 3,
                                   override.aes = list(fill = key_fill,
                                                       alpha = 1))
    )
  }

  if (has_species) {
    p <- p + ggplot2::facet_wrap(~ species)
  }

  # --- R9: return table without the plot-only helper columns -------------
  table_out <- result |>
    dplyr::arrange(.row) |>
    dplyr::select(dplyr::any_of(c(
      "species", "variable", "group", "supergroup", "region",
      "n_variables", "representative",
      "n_x", "correlation_x", "p_value_x", "q_x",
      "n_y", "correlation_y", "p_value_y", "q_y",
      "distance_from_origin", "labelled", "display_label"
    )))

  list(plot = p, table = table_out,
       bands = if (is.null(bands)) NULL else
         dplyr::select(bands, species, p, n_x, rho_x, n_y, rho_y))
}


# -----------------------------------------------------------------------------
# Runner
# -----------------------------------------------------------------------------

if (sys.nframe() == 0 || identical(environment(), globalenv())) {

  df <- build_dataset("human")

  dir.create(file.path(OUTPUT_DIR, "plots"),
             showWarnings = FALSE, recursive = TRUE)
  dir.create(file.path(OUTPUT_DIR, "tables"),
             showWarnings = FALSE, recursive = TRUE)

  out <- feature_response_scatter(
    df,
    # All codons and amino acids; stop-free length in the 5' UTR only
    regions        = list(stopfree = "5utr"),
    noise_filter   = 0,
    top_n = list(codon_freqs = 10),
    # Label points with p <= 1e-100 on either axis: matches a band tier, so
    # every point outside the 1e-100 band on at least one axis is labelled
    label_p        = 1e-100,
    band_style     = "cross",
    # This plot only: "cdn.AUG%" instead of the table's "codon.AUG%"
    short_name_overrides = c(codon_freqs = "cdn.<x>%")
  )

  # Interactive only: under Rscript, print() writes Rplots.pdf on the
  # default pdf device, which cannot draw the superscripts or Δ
  if (interactive()) print(out$plot)

  base <- "feature_response_scatter_halflife_vs_te"
  ggplot2::ggsave(
    file.path(OUTPUT_DIR, "plots", paste0(base, ".jpg")),
    plot = out$plot, width = 300, height = 220, units = "mm", dpi = 300
  )
  ggplot2::ggsave(
    file.path(OUTPUT_DIR, "plots", paste0(base, ".pdf")),
    plot = out$plot, width = 300, height = 220, units = "mm",
    device = grDevices::cairo_pdf
  )
  write.csv(out$table,
            file.path(OUTPUT_DIR, "tables", paste0(base, ".csv")),
            row.names = FALSE)

  message("\nFeature response scatter (half-life vs TE) complete: ",
          file.path(OUTPUT_DIR, "plots", base), ".{jpg,pdf}")
}
