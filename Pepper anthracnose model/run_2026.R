d <- "/home/user/pdel_main/Pepper anthracnose model"
source(file.path(d,"pepperAnthracnoseRisk.R"))
source(file.path(d,"pepperAnthracnoseRisk_v2.R"))
files <- sort(list.files("csv26", pattern="\\.csv$", full.names=TRUE))
cat("기상 지점:", length(files), "\n")
t0 <- Sys.time()
out <- data.frame(site=sub("\\.csv$","",basename(files)), hours=NA_real_, exposure=NA_real_)
for (i in seq_along(files)) {
  r <- pa_exposure_from_csv(files[i], raw=TRUE)
  out$hours[i] <- r$hours; out$exposure[i] <- r$exposure
  if (i==1) cat("구동기간 일수:", r$days, "| period:", r$period, "\n")
}
cat("소요:", round(as.numeric(difftime(Sys.time(),t0,units="secs")),1), "초\n")
cat("노출시간 x: min", min(out$hours), " median", median(out$hours), " max", max(out$hours), "\n")
write.csv(out, "r_v2_2026.csv", row.names=FALSE)
