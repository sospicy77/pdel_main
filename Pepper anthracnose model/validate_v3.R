d <- "/home/user/pdel_main/Pepper anthracnose model"
source(file.path(d,"pepperAnthracnoseRisk.R")); source(file.path(d,"pepperAnthracnoseRisk_v2.R"))
source(file.path(d,"pepperAnthracnoseRisk_v3.R"))
map <- read.csv("rowmap.csv", stringsAsFactors=FALSE)   # year,label,site,observed
cache <- new.env()
out <- data.frame(label=map$label, year=map$year, ir_sum=NA_real_, hours=NA_real_, exposure=NA_real_)
t0 <- Sys.time()
for (i in seq_len(nrow(map))) {
  key <- paste0(map$year[i],"_",map$site[i])
  if (!exists(key, envir=cache)) {
    p <- file.path(if (map$year[i]==2025) "csv" else "csv26", paste0(map$site[i],".csv"))
    assign(key, pa_exposure3_from_csv(p, raw=TRUE), envir=cache)
  }
  r <- get(key, envir=cache)
  out$ir_sum[i] <- r$ir_sum; out$hours[i] <- r$hours; out$exposure[i] <- r$exposure
}
cat("소요", round(as.numeric(difftime(Sys.time(),t0,units="secs")),1), "초 | 행", nrow(out), "\n")
write.csv(out, "r_v3_result.csv", row.names=FALSE)
