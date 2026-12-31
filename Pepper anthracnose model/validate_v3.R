d <- "/home/user/pdel_main/Pepper anthracnose model"
source(file.path(d,"pepperAnthracnoseRisk.R")); source(file.path(d,"pepperAnthracnoseRisk_v2.R"))
source(file.path(d,"pepperAnthracnoseRisk_v3.R"))
map <- read.csv("rowmap.csv", stringsAsFactors=FALSE)   # year,label,site,observed
cache <- new.env()
out <- data.frame(label=map$label, year=map$year, AIRs=NA_real_, hours=NA_real_, rescaled=NA_real_)
t0 <- Sys.time()
for (i in seq_len(nrow(map))) {
  key <- paste0(map$year[i],"_",map$site[i])
  if (!exists(key, envir=cache)) {
    p <- file.path(if (map$year[i]==2025) "csv" else "csv26", paste0(map$site[i],".csv"))
    assign(key, pa_weather_risk_from_csv(p, raw=TRUE), envir=cache)
  }
  r <- get(key, envir=cache)
  out$AIRs[i] <- r$AIRs; out$hours[i] <- r$hours; out$rescaled[i] <- pa_rescale01(r$AIRs)
}
cat("소요", round(as.numeric(difftime(Sys.time(),t0,units="secs")),1), "초 | 행", nrow(out), "\n")
cat("AIRs 범위", round(min(out$AIRs),2), "~", round(max(out$AIRs),2),
    "| 중앙 2025", round(median(out$AIRs[out$year==2025]),2),
    "/ 2026", round(median(out$AIRs[out$year==2026]),2), "\n")
cat("기존 노출값과 Spearman:",
    round(cor(out$AIRs, map$observed, method="spearman"), 4),
    "| 2025", round(cor(out$AIRs[out$year==2025], map$observed[out$year==2025], method="spearman"),4),
    "| 2026", round(cor(out$AIRs[out$year==2026], map$observed[out$year==2026], method="spearman"),4), "\n")
write.csv(out, "r_v3_result.csv", row.names=FALSE)
