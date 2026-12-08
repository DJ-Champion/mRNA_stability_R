# =============================================================================
# CDS codon-junction dinucleotides vs half-life and TE
# =============================================================================
# Every codon_junc_freq_<xy>_cds (frequency) and codon_junc_rho_<xy>_cds (odds
# ratio) column against half-life and translation efficiency, as raw Spearman
# rho with a 95% CI and BH q over all 64 tests.
#
# freq is the primary measure: motif density at codon boundaries, the
# codon-pair-bias proxy with direct experimental support (Tulloch et al. 2014).
# rho is a junction-specific odds ratio (our own position-specific variant of
# the Burge et al. 1992 formula), exploratory only: it is in screen.csv and the
# console tables for comparison, but not the figure or the primary analysis,
# and it is not comparable with published whole-sequence rho.
#
# Unadjusted, by project policy (README, "No covariate adjustment"). Neither
# stat is independent of composition (freq less so than rho). The descriptives
# table reports how strongly each column tracks CDS length, CDS C+G%, CAI and
# n_valid so a reader can see it, but nothing is partialled out.
#
# Also, for the frequencies:
#   * short-CDS sensitivity: all transcripts vs n_valid >= 100 (short CDSs are
#     noisy; this is a subset, not an adjustment);
#   * where they rank among all core columns.
#
# Figure: the 16 frequencies only.
#
# Cohort: build_dataset("human") with the default UTR-length filter.
#
# Usage: Rscript analysis/codon_junction/codon_junction_screen.R
# Writes CSVs and a figure to data/outputs/codon_junction/.
# =============================================================================

suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
source("R/load_all.R")

OUT <- file.path(OUTPUT_DIR, "codon_junction")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

MIN_NVAL  <- 100
responses <- c("halflife", "translation_efficiency")
resp_lab  <- c(halflife = "Half-life", translation_efficiency = "Translation efficiency")

df <- build_dataset("human")
for (v in c(responses, "codon_junc_n_valid_cds", "length_cds", "gc_content_cds", "cai_cds")) {
  if (!v %in% names(df)) stop("column '", v, "' missing from the human dataset")
}
feat <- selected_columns(select_features(df, "codon_junctions"))
stopifnot(length(feat) == 32)
freq_cols <- grep("^codon_junc_freq_", feat, value = TRUE)
cat("cohort transcripts:", nrow(df), " with junction data:",
    sum(!is.na(df$codon_junc_n_valid_cds)), "\n")

stat_of  <- function(v) sub("^codon_junc_([a-z]+)_.*$", "\\1", v)
dinuc_of <- function(v) toupper(sub("^codon_junc_[a-z]+_([acgu]{2})_cds$", "\\1", v))

spearman_ci <- function(x, y) {
  ok <- complete.cases(x, y); n <- sum(ok)
  r  <- cor(x[ok], y[ok], method = "spearman")
  se <- 1.06 / sqrt(n - 3)
  c(n = n, rho = r, lo = tanh(atanh(r) - 1.96 * se),
    hi = tanh(atanh(r) + 1.96 * se), p = 2 * pnorm(-abs(atanh(r)) / se))
}

# --- Screen ---------------------------------------------------------------------
tab <- bind_rows(lapply(responses, function(y) bind_rows(lapply(feat, function(v)
  data.frame(feature = v, stat = stat_of(v), dinuc = dinuc_of(v), response = y,
             t(spearman_ci(df[[v]], df[[y]])))))))
tab$q <- p.adjust(tab$p, "BH")
write.csv(tab, file.path(OUT, "screen.csv"), row.names = FALSE)

for (y in responses) for (s in c("freq", "rho")) {
  cat("\n=== ", y, " : ", s, " (sorted by |rho|) ===\n", sep = "")
  print(tab |> filter(response == y, stat == s) |> arrange(desc(abs(rho))) |>
          transmute(dinuc, n, rho = round(rho, 3), lo = round(lo, 3),
                    hi = round(hi, 3), q = signif(q, 2)) |>
          as.data.frame(), row.names = FALSE)
}

# --- Descriptives: distribution, zeros, overlap with length / composition --------
desc <- bind_rows(lapply(feat, function(v) {
  d  <- df[[v]]
  sp <- function(w) cor(d, w, method = "spearman", use = "pairwise.complete.obs")
  data.frame(feature = v, stat = stat_of(v), dinuc = dinuc_of(v),
             n = sum(!is.na(d)), mean = mean(d, na.rm = TRUE),
             median = median(d, na.rm = TRUE),
             q25 = quantile(d, 0.25, na.rm = TRUE, names = FALSE),
             q75 = quantile(d, 0.75, na.rm = TRUE, names = FALSE),
             zeros = sum(d == 0, na.rm = TRUE),
             rho_length = sp(df$length_cds), rho_gc = sp(df$gc_content_cds),
             rho_cai = sp(df$cai_cds),
             rho_n_valid = sp(df$codon_junc_n_valid_cds))
}))
cat("\n=== Descriptives and overlap with length / composition (Spearman) ===\n")
print(desc |> select(-feature) |> mutate(across(where(is.double), ~ round(.x, 3))),
      row.names = FALSE)
write.csv(desc, file.path(OUT, "descriptives.csv"), row.names = FALSE)

# --- Short-CDS sensitivity --------------------------------------------------------
long_cds <- !is.na(df$codon_junc_n_valid_cds) & df$codon_junc_n_valid_cds >= MIN_NVAL
cat(sprintf("\ntranscripts with n_valid < %d: %d\n", MIN_NVAL,
            sum(!is.na(df$codon_junc_n_valid_cds) & !long_cds)))
sens <- bind_rows(lapply(responses, function(y) bind_rows(lapply(
  freq_cols, function(v) {
    a <- spearman_ci(df[[v]], df[[y]])
    b <- spearman_ci(df[[v]][long_cds], df[[y]][long_cds])
    data.frame(feature = v, dinuc = dinuc_of(v), response = y,
               n_all = a[["n"]], rho_all = a[["rho"]],
               n_long = b[["n"]], rho_long = b[["rho"]])
  }))))
cat(sprintf("\n=== Frequencies: all vs n_valid >= %d ===\n", MIN_NVAL))
print(sens |> select(-feature) |> mutate(across(starts_with("rho"), ~ round(.x, 3))),
      row.names = FALSE)
write.csv(sens, file.path(OUT, "short_cds_sensitivity.csv"), row.names = FALSE)

# --- Rank among all core columns ----------------------------------------------------
core <- selected_columns(select_features(df, "core"))
rank_tab <- bind_rows(lapply(responses, function(y) {
  r <- vapply(core, function(v) suppressWarnings(
    cor(df[[v]], df[[y]], method = "spearman", use = "pairwise.complete.obs")), 0)
  data.frame(response = y, column = core, rho = r) |>
    arrange(desc(abs(rho))) |> mutate(rank = row_number(), of = length(core))
}))
write.csv(rank_tab, file.path(OUT, "core_rank.csv"), row.names = FALSE)
cat("\n=== Best junction columns among all core columns (by |rho|) ===\n")
print(rank_tab |> filter(grepl("^codon_junc_", column)) |> group_by(response) |>
        slice_head(n = 5) |> ungroup() |> mutate(rho = round(rho, 3)) |>
        as.data.frame(), row.names = FALSE)

# --- Figure: |Spearman rho| per frequency, by response ------------------------------
# Rows ordered by |rho| with half-life (largest at the top), shared by both
# panels. x is |rho|: a negative rho and its CI are mirrored onto the positive
# side ([lo, hi] -> [-hi, -lo]), so a CI that spans 0 still does. The sign is
# carried by colour (guide §4 signed-correlation endpoints) paired with shape,
# since colour must not carry it alone (guide §4).
pd <- tab |> filter(stat == "freq")
dn_order <- pd |> filter(response == "halflife") |> arrange(abs(rho)) |> pull(dinuc)
pd <- pd |>
  mutate(neg      = rho < 0,
         abs_rho  = abs(rho),
         abs_lo   = ifelse(neg, -hi, lo),
         abs_hi   = ifelse(neg, -lo, hi),
         dinuc    = factor(dinuc, dn_order),
         sign     = factor(ifelse(neg, "Negative", "Positive"),
                           c("Positive", "Negative")),
         response = factor(resp_lab[response], resp_lab))
sign_col   <- c(Positive = "#B2182B", Negative = "#2166AC")
sign_shape <- c(Positive = 24, Negative = 25)
base_size <- 11
pl <- ggplot(pd, aes(abs_rho, dinuc)) +
  geom_vline(xintercept = 0, colour = "grey20", linewidth = 0.3) +
  geom_pointrange(aes(xmin = abs_lo, xmax = abs_hi, colour = sign, fill = sign,
                      shape = sign), size = 0.34, linewidth = 0.4) +
  scale_colour_manual(values = sign_col, name = "Sign of ρ") +
  scale_fill_manual(values = sign_col, name = "Sign of ρ") +
  scale_shape_manual(values = sign_shape, name = "Sign of ρ") +
  facet_wrap(~ response, nrow = 1) +
  labs(x = "|Spearman ρ| (95% CI)",
       y = "Junction dinucleotide (P3–A1), by |ρ| with half-life",
       title = "CDS codon-junction dinucleotide frequency vs response",
       subtitle = sprintf("Unadjusted; n = %s–%s transcripts",
                          format(min(pd$n), big.mark = ","),
                          format(max(pd$n), big.mark = ","))) +
  theme_bw(base_size = base_size) +
  theme(plot.title = element_text(face = "bold", hjust = 0, size = base_size + 2),
        strip.text = element_text(face = "bold", size = base_size),
        panel.grid.minor = element_blank(), legend.position = "bottom")
ggsave(file.path(OUT, "screen.png"), pl, width = 210, height = 120,
       units = "mm", dpi = 300)
message("wrote ", OUT)
