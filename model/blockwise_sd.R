# header ####################################################
# 'blockwise_sd.R'

# Title: Recompute the incidence deviations from the block records
# Author: Kwang-Hyung Kim's group, with Claude
# Note:
#   The workbook's incidence_구역별 sheet holds the per-block readings
#   for Suwon and Jeonju 2024 only. This recomputes each assessment's
#   mean and sample standard deviation across blocks and checks them
#   against obs_total_info.csv. No other site-year has block records, so
#   no other deviation can be recovered.
# ###########################################################

rootDir <- normalizePath(".")
src <- file.path(rootDir, "Input", "incidence_blocks_2024.csv")
if (!file.exists(src))
  stop("Input/incidence_blocks_2024.csv is missing; extract it from the ",
       "workbook's incidence_구역별 sheet first.")

b <- read.csv(src, stringsAsFactors = FALSE)
b <- b[b$cultivar == "susceptible", ]

obs <- read.csv(file.path(rootDir, "Input", "obs_total_info.csv"),
                stringsAsFactors = FALSE)
pick <- function(site, year, what) {
  r <- obs[obs$valuename == what & obs$site == site & obs$year == year, ]
  as.numeric(r$value[order(as.numeric(sub("^num", "", r$num)))])
}

cat(sprintf("%-8s %2s %-12s %2s %9s %9s %9s %9s\n",
            "site", "#", "date", "n", "mean", "stored", "sd", "stored"))
for (site in unique(b$site)) {
  s <- b[b$site == site, ]
  m_st  <- pick(site, 2024, "diseaseIncidence")
  sd_st <- pick(site, 2024, "standardDeviation_Inci")
  for (k in sort(unique(s$assessment))) {
    v <- s$incidence_pct[s$assessment == k] / 100
    cat(sprintf("%-8s %2d %-12s %2d %9.6f %9.6f %9.6f %9.6f%s\n",
                site, k, s$date[s$assessment == k][1], length(v),
                mean(v), m_st[k], sd(v), sd_st[k],
                if (isTRUE(all.equal(sd(v), sd_st[k], tolerance = 1e-6)))
                  "" else "   <- MISMATCH"))
  }
}

# --- Suwon 2025 ------------------------------------------------------------
# A different unit of replication. Input/incidence_replicates_2025.csv holds
# the per-replicate readings from the workbook's 2025_병조사_원자료 sheet:
# three inoculum groups of ten replicates, twenty fruit each. Only the first
# assessment is there; the source sheets for the other five were never
# supplied. Blanks in 발병과실수 mean no diseased fruit, not a missing
# reading, which the arithmetic below confirms.
r25 <- read.csv(file.path(rootDir, "Input", "incidence_replicates_2025.csv"),
                stringsAsFactors = FALSE)
r25$pct <- 100 * r25$fruit_diseased / r25$fruit_examined
pop_sd <- function(x) sqrt(mean((x - mean(x))^2))

cat("\nSuwon 2025\n")
for (d in unique(r25$date)) {
  v <- r25$pct[r25$date == d]
  gm <- tapply(r25$pct[r25$date == d], r25$inoculum_group[r25$date == d], mean)
  cat(sprintf("  %s  n=%d  mean=%.7f %%\n", d, length(v), mean(v)))
  cat(sprintf("    group means          : %s\n",
              paste(sprintf("%.2f", gm), collapse = ", ")))
  cat(sprintf("    sd over %2d replicates: population %.7f   sample %.7f\n",
              length(v), pop_sd(v), sd(v)))
  cat(sprintf("    sd over %d group means: population %.7f   sample %.7f\n",
              length(gm), pop_sd(gm), sd(gm)))
}
cat("  the v4 workbook stored 4.0173236 for this assessment, which is the\n",
    "  population standard deviation over the replicates, not over the group\n",
    "  means. The 2024 deviations are the sample standard deviation over the\n",
    "  three blocks, so the two years are not on the same footing.\n", sep = "")
