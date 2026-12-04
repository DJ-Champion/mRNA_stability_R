# =============================================================================
# Regulatory-motif bitscore sums (ARE / PBE / polyA) vs half-life and TE
# =============================================================================
# Every are_score_*, pbe_score_* and polya_score_* column against half-life and
# translation efficiency, as raw Spearman rho with a 95% CI.
#
# Unadjusted, by project policy (README, "No covariate adjustment"): the scores
# are SUMS over occurrences, so they grow with region length, and ARE / PBE are
# AU-rich, so they track composition. The descriptives table reports how
# strongly each column tracks length, C+G% and U% so a reader can see it, but
# nothing is partialled out.
#
# Also reports the share of transcripts with a non-zero score and ARE vs PBE.
#
# Cohort: build_dataset("human") with the default UTR-length filter.
#
# Usage: Rscript analysis/motif_scores/motif_screen.R
# Writes CSVs and a figure to data/outputs/motif_scores/.
# =============================================================================

suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
source("R/load_all.R")

OUT <- file.path(OUTPUT_DIR, "motif_scores")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

MOTIFS    <- c("are", "pbe", "polya")
REGIONS_M <- c("5utr", "cds", "3utr", "mrna")
responses <- c("halflife", "translation_efficiency")

df <- build_dataset("human")
feat <- selected_columns(select_features(df, "regulatory_motifs"))
stopifnot(length(feat) == length(MOTIFS) * length(REGIONS_M))
cat("cohort transcripts:", nrow(df), "\n")

spearman_ci <- function(x, y) {
  ok <- complete.cases(x, y); n <- sum(ok)
  r  <- cor(x[ok], y[ok], method = "spearman")
  se <- 1.06 / sqrt(n - 3)
  c(n = n, rho = r, lo = tanh(atanh(r) - 1.96 * se),
    hi = tanh(atanh(r) + 1.96 * se), p = 2 * pnorm(-abs(atanh(r)) / se))
}

tab <- bind_rows(lapply(responses, function(y) bind_rows(lapply(feat, function(v)
  data.frame(feature = v, motif = sub("_score_.*", "", v),
             region = sub(".*_", "", v), response = y,
             t(spearman_ci(df[[v]], df[[y]])))))))
tab$q <- p.adjust(tab$p, "BH")
write.csv(tab, file.path(OUT, "screen.csv"), row.names = FALSE)

for (y in responses) {
  cat("\n=== ", y, " ===\n", sep = "")
  print(tab |> filter(response == y) |>
          transmute(feature, n, rho = round(rho, 3), lo = round(lo, 3),
                    hi = round(hi, 3), q = signif(q, 2)) |>
          as.data.frame(), row.names = FALSE)
}

# --- Descriptives: zeros, and how much each column tracks length / composition
desc <- bind_rows(lapply(feat, function(v) {
  rg <- sub(".*_", "", v)
  d  <- df[[v]]
  sp <- function(w) cor(d, df[[w]], method = "spearman",
                        use = "pairwise.complete.obs")
  data.frame(feature = v, n = sum(!is.na(d)),
             nonzero = mean(d > 0, na.rm = TRUE),
             median_nonzero = median(d[d > 0], na.rm = TRUE),
             rho_length = sp(paste0("length_", rg)),
             rho_gc     = sp(paste0("gc_content_", rg)),
             rho_u      = sp(paste0("frac_u_", rg)))
}))
cat("\n=== Descriptives and overlap with length / composition ===\n")
print(desc |> mutate(across(where(is.double), ~ round(.x, 3))), row.names = FALSE)
write.csv(desc, file.path(OUT, "descriptives.csv"), row.names = FALSE)

cat("\n=== ARE vs PBE (Spearman) ===\n")
for (rg in REGIONS_M) {
  cat(sprintf("%-5s %.3f\n", rg, cor(df[[paste0("are_score_", rg)]],
                                     df[[paste0("pbe_score_", rg)]],
                                     method = "spearman",
                                     use = "pairwise.complete.obs")))
}

# --- Figure: rho by region, per response, coloured by motif -------------------
resp_lab <- c(halflife = "Half-life", translation_efficiency = "Translation efficiency")
ids <- paste0(MOTIFS, "_score")
pd <- tab |>
  mutate(fid    = factor(paste0(motif, "_score"), ids),
         region = factor(REGION_DISPLAYS[region], rev(REGION_DISPLAYS[REGIONS_M])),
         response = resp_lab[response])
pl <- ggplot(pd, aes(rho, region, colour = fid)) +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.3,
                  position = position_dodge(width = 0.5)) +
  facet_wrap(~ response) +
  # Not feature_colours(): within Sequence the three motifs get near-identical
  # cyans (#00B7D2 / #00BCDD / #00C2E7), unreadable side by side.
  scale_colour_manual(values = setNames(c("#0072B2", "#E69F00", "#999999"), ids),
                      labels = vapply(ids, format_group_name, "")) +
  labs(x = "Spearman rho (95% CI)", y = NULL, colour = NULL,
       title = "Regulatory-motif bitscore sums vs response",
       subtitle = sprintf("Unadjusted; n = %d..%d transcripts",
                          min(tab$n), max(tab$n))) +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave(file.path(OUT, "screen.jpg"), pl, width = 210, height = 120,
       units = "mm", dpi = 200)
message("wrote ", OUT)
