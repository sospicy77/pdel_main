d <- "/home/user/pdel_main/Pepper anthracnose model"
source(file.path(d, "pepperAnthracnoseRisk_v4.R"))
e <- read.csv("/tmp/claude-0/s/178966571559/scratchpad/expect_v4.csv", stringsAsFactors = FALSE)
bad <- 0
for (i in seq_len(nrow(e))) {
  w <- read.csv(e$path[i], stringsAsFactors = FALSE, colClasses = c(data_dt_str = "character"))
  p <- pa_predict(pepperAnthracnoseRisk4(w), w, planting_doy = e$planting_doy[i])
  fw <- if (is.na(p$first_warning)) NA_integer_ else as.integer(p$first_warning)
  ew <- if (is.na(e$first_warning[i])) NA_integer_ else as.integer(e$first_warning[i])
  ok <- identical(as.integer(p$D_inoc), as.integer(e$D_inoc[i])) &&
        identical(p$limiting, e$limiting[i]) &&
        identical(fw, ew) &&
        identical(as.integer(p$n_warnings), as.integer(e$n_warnings[i]))
  if (!ok) {
    bad <- bad + 1
    cat(sprintf("  불일치 %s/%d : R(D=%s,%s,fw=%s,n=%d) vs Py(D=%d,%s,fw=%s,n=%d)\n",
      e$ID[i], e$year[i], p$D_inoc, p$limiting, fw, p$n_warnings,
      e$D_inoc[i], e$limiting[i], ew, e$n_warnings[i]))
  }
}
cat(sprintf("\n전수 대조 %d행 : 불일치 %d건\n", nrow(e), bad))
