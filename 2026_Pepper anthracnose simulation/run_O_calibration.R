# header #######################################################################
# 'run_O_calibration.R'
#
# pepperAnthracnoseSim v1.0 을 설문조사 O계열의 "Y2 피해도_전체" 로
# 캘리브레이션하고 검증한다.
#
# 입력
#   data/O_survey.csv        설문조사 O계열 22행
#                              obs_incidence = "Y2 피해도_전체" (0~1 비율)
#                              planting_doy  = 정식_DOY
#                              wth_id        = 농가그룹 (기상파일명)
#                              first_doy     = 초발_DOY (검증용, 적합에 안 씀)
#                              resistance    = 품종저항성_ord (0 감수성 / 2 저항성)
#   data/wth_O/<wth_id>.csv  시간 기상 (data_dt_str, ta, hm, rn_60m)
#
# 산출
#   Output/O_par.csv         적합 모수와 적합도
#   Output/O_sites.csv       지점별 관측 대 모의
#   Output/O_curves.csv      지점별 일별 병진전곡선
#   Output/O_inoculum.csv    D_inoc 대 관측 초발일 (검증)
#   Figs/O_obs_vs_sim.png, Figs/O_curves.png, Figs/O_inoculum.png
#
# 실행:  LANG=C.UTF-8 Rscript run_O_calibration.R
###############################################################################

rm(list = ls())

## SET #########################################################################
rootDir <- getwd()
FILE_SRV <- "data/O_survey.csv"
DIR_WTH  <- "data/wth_O"
LINK     <- "s2i"        # severityToIncidence.R 변환 사용
LOSS     <- "sse"        # incidence 가 0~1 이므로 변환 없는 SSE 가 적절
PAR0     <- c(baserho = 0.15, prim = 0.0075)   # prim = baserho * xi0 (§재매개화)
YEAR     <- 2026        # 적합에 쓸 조사연도. NA 면 전부.
                        #   §중요 — 첨부된 시간기상(2026weather_hourly_data)은 Y25 농가에도
                        #   2026-05-01~08-19 자료가 붙어 있다. 조사연도와 기상연도가
                        #   어긋나므로 Y25 행은 기본적으로 제외한다. 2025 기상이 준비되면
                        #   YEAR <- NA 로 두고 다시 돌릴 것.
################################################################################

source(file.path(rootDir, "severityToIncidence.R"))     # 공식 변환식
## v4 가 있으면 그 엔진을 쓴다 (없으면 내장 엔진, 규칙은 동일)
for (p in c(file.path(rootDir, "pepperAnthracnoseRisk_v4.R"),
            file.path(dirname(rootDir), "pepperAnthracnoseRisk_v4.R")))
  if (file.exists(p)) { try(source(p), silent = TRUE); break }
source(file.path(rootDir, "pepperAnthracnoseSim_v1.R"))

cat("감염위험 엔진:",
    if (exists("pepperAnthracnoseRisk4")) "pepperAnthracnoseRisk_v4.R"
    else "pepperAnthracnoseSim 내장 (v4 와 동일 규칙)", "\n")

dir.create(file.path(rootDir, "Output"), showWarnings = FALSE)
dir.create(file.path(rootDir, "Figs"),   showWarnings = FALSE)


## 1. 자료 적재 ----------------------------------------------------------------
srv <- read.csv(file.path(rootDir, FILE_SRV), stringsAsFactors = FALSE)
srv_all <- srv[!is.na(srv$obs_incidence) & !is.na(srv$planting_doy), , drop = FALSE]
srv <- if (is.na(YEAR)) srv_all else srv_all[srv_all$year == YEAR, , drop = FALSE]
cat("O계열 전체:", nrow(srv_all), "행 / 적합 대상(YEAR=",
    ifelse(is.na(YEAR), "전부", YEAR), "):", nrow(srv), "행,",
    length(unique(srv$wth_id)), "농가그룹\n")
if (!is.na(YEAR) && nrow(srv_all) > nrow(srv))
  cat("  제외:", nrow(srv_all) - nrow(srv), "행 (기상연도 불일치 — header 참조)\n")

## 시간기상은 농가그룹 단위라 부계통(-1, -2)이 공유한다. 한 번만 읽고 캐시한다.
wids <- unique(srv$wth_id)
hcache <- setNames(lapply(wids, function(i) {
  f <- file.path(rootDir, DIR_WTH, paste0(i, ".csv"))
  if (!file.exists(f)) stop("기상파일 없음: ", f)
  pas_hourly(read.csv(f, stringsAsFactors = FALSE,
                      colClasses = c(data_dt_str = "character")))
}), wids)

sites <- lapply(seq_len(nrow(srv)), function(i) list(
  id = srv$id[i], planting_doy = as.integer(srv$planting_doy[i]),
  obs = as.numeric(srv$obs_incidence[i]), wth = NULL))
cache <- lapply(srv$wth_id, function(i) hcache[[i]])


## 2. 접종원 가용일 검증 (적합에 쓰지 않는 독립 점검) --------------------------
inoc <- do.call(rbind, lapply(seq_len(nrow(srv)), function(i) {
  dly <- pas_backfill(pas_daily(cache[[i]]), srv$planting_doy[i])
  data.frame(id = srv$id[i], wth_id = srv$wth_id[i],
             planting_doy = srv$planting_doy[i],
             D_inoc = pas_inoculum_ready(dly, srv$planting_doy[i]),
             first_doy = srv$first_doy[i], obs = srv$obs_incidence[i],
             stringsAsFactors = FALSE)
}))
inoc$margin <- inoc$first_doy - inoc$D_inoc
write.csv(inoc, file.path(rootDir, "Output", "O_inoculum.csv"), row.names = FALSE)
cat(sprintf("\nD_inoc 검증: 초발기록 %d건 중 위반(D_inoc > 초발일) %d건, 여유 중앙 %.0f일 (%.0f~%.0f)\n",
            sum(!is.na(inoc$margin)), sum(inoc$margin < 0, na.rm = TRUE),
            median(inoc$margin, na.rm = TRUE),
            min(inoc$margin, na.rm = TRUE), max(inoc$margin, na.rm = TRUE)))


## 3. 캘리브레이션 -------------------------------------------------------------
cat("\n=== 캘리브레이션 (baserho, xi0) ===\n")
fixed_args <- list(link = LINK)
cal <- pas_calibrate(sites, par0 = PAR0, loss = LOSS,
                     fixed = fixed_args, cache = cache)
cat("\n적합 모수:\n");   print(signif(cal$par, 5))

## baserho 단면 — 다환 증폭이 자료에 의해 지지되는지 본다
cat("\nbaserho 단면 (각 baserho 에서 prim 만 재적합):\n")
prof <- do.call(rbind, lapply(c(0.02, 0.05, 0.10, 0.15, 0.21, 0.30, 0.45), function(b) {
  cc <- pas_calibrate(sites, par0 = c(baserho = b, prim = cal$par[["prim"]]),
                      loss = LOSS, fixed = fixed_args, cache = cache,
                      bounds = c(b, b))                 # baserho 고정
  data.frame(baserho = b, prim = cc$par[["prim"]], xi0 = cc$par[["xi0"]],
             RMSE = cc$fit[["RMSE"]], r = cc$fit[["r"]], R2 = cc$fit[["R2"]])
}))
print(prof, row.names = FALSE, digits = 3)
write.csv(prof, file.path(rootDir, "Output", "O_profile_baserho.csv"), row.names = FALSE)
cat("\n적합도:\n");      print(round(cal$fit, 4))

res <- cal$result
res$wth_id     <- srv$wth_id
res$resistance <- srv$resistance
res$first_doy  <- srv$first_doy
res$resid      <- res$sim - res$obs

write.csv(data.frame(parameter = c(names(cal$par), names(cal$fit)),
                     value = c(cal$par, cal$fit), link = LINK, loss = LOSS,
                     convergence = cal$conv),
          file.path(rootDir, "Output", "O_par.csv"), row.names = FALSE)
write.csv(res, file.path(rootDir, "Output", "O_sites.csv"), row.names = FALSE)
cat("\n지점별 결과:\n")
print(res[, c("id", "planting", "D_inoc", "obs", "sim", "resid", "resistance")],
      row.names = FALSE, digits = 3)


## 4. 적합 모수로 병진전곡선 재계산 --------------------------------------------
curves <- do.call(rbind, lapply(seq_len(nrow(srv)), function(i) {
  r <- pas_simulate(NULL, planting_doy = srv$planting_doy[i], hourly = cache[[i]],
                    baserho = cal$par[["baserho"]], xi0 = cal$par[["xi0"]],
                    link = LINK)
  cbind(id = srv$id[i], obs = srv$obs_incidence[i], r$daily)
}))
write.csv(curves, file.path(rootDir, "Output", "O_curves.csv"), row.names = FALSE)


## 5. 그림 ---------------------------------------------------------------------
png(file.path(rootDir, "Figs", "O_obs_vs_sim.png"), 1100, 1100, res = 150)
lim <- c(0, max(res$obs, res$sim, na.rm = TRUE) * 1.08)
plot(res$obs, res$sim, xlim = lim, ylim = lim, pch = 19,
     col = ifelse(res$resistance > 0, "#2c7fb8c0", "#d9534fc0"), cex = 1.3,
     xlab = "관측 Y2 피해도_전체 (발병과율)", ylab = "모의 발병과율",
     main = sprintf("O계열 캘리브레이션  RMSE=%.3f  r=%.3f  n=%d",
                    cal$fit[["RMSE"]], cal$fit[["r"]], cal$fit[["n"]]))
abline(0, 1, lty = 2); grid()
text(res$obs, res$sim, res$id, pos = 4, cex = 0.5, col = "grey30")
legend("topleft", bty = "n", pch = 19, col = c("#d9534f", "#2c7fb8"),
       legend = c("감수성 (ord 0)", "저항성 (ord 2)"))
dev.off()

png(file.path(rootDir, "Figs", "O_curves.png"), 1500, 950, res = 140)
ids <- unique(curves$id)
obsd <- as.integer(format(as.Date(paste0(
  format(curves$date[1], "%Y"), "-", PAS$obs_date)), "%j"))
plot(NA, xlim = range(curves$doy), ylim = c(0, max(curves$incid, curves$obs) * 1.05),
     xlab = "DOY", ylab = "발병과율 (0~1)",
     main = "모의 병진전곡선 — O계열 (점 = 8/15 관측 Y2 피해도_전체)")
for (k in ids) { cc <- curves[curves$id == k, ]; lines(cc$doy, cc$incid, col = "#c0392b55") }
abline(v = obsd, lty = 3, col = "grey40")
points(rep(obsd, length(ids)), res$obs[match(ids, res$id)], pch = 19, cex = 0.8)
legend("topleft", bty = "n", legend = c("모의 곡선", "관측 (8/15)"),
       col = c("#c0392b", "black"), lty = c(1, NA), pch = c(NA, 19))
dev.off()

png(file.path(rootDir, "Figs", "O_inoculum.png"), 1100, 1000, res = 150)
ok <- !is.na(inoc$first_doy)
plot(inoc$D_inoc[ok], inoc$first_doy[ok], pch = 19, col = "#00000099",
     xlim = range(c(inoc$D_inoc, inoc$first_doy), na.rm = TRUE),
     ylim = range(c(inoc$D_inoc, inoc$first_doy), na.rm = TRUE),
     xlab = "모의 접종원 가용일 D_inoc (DOY)", ylab = "관측 초발일 (DOY)",
     main = "접종원 가용일 검증 — 1:1 선 위쪽이면 경보가 초발보다 이르다")
abline(0, 1, lty = 2); grid()
dev.off()

cat("\n완료. Output/ 과 Figs/ 를 확인하십시오.\n")
