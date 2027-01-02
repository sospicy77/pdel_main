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
