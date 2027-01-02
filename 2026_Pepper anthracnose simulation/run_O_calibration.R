# header #######################################################################
# 'run_O_calibration.R'
#
# pepperAnthracnoseSim v1.0 을 설문조사 O계열의 "Y2 피해도_전체" 로
# 캘리브레이션하고 검증한다.
#
# 입력
#   data/O_survey.csv        설문조사 O계열 22행
#                              obs_incidence = "Y2 피해도_전체" (0~1 비율, 발병과율)
#                              planting_doy  = 정식_DOY
#                              wth_id        = 농가그룹 (기상파일명)
#                              removal       = 이환과_즉시제거 (1/0)
#                              first_doy     = 초발_DOY (검증용, 적합에 안 씀)
#                              resistance    = 품종저항성_ord (0 감수성 / 2 저항성)
#                              id_prefix     = ID 접두사 Y25/Y26 (조사연도가 아님)
#   data/wth_O/<wth_id>.csv  시간 기상 (data_dt_str, ta, hm, rn_60m)
#
# 산출
#   Output/O_par.csv              적합 모수와 적합도
#   Output/O_sites.csv            지점별 관측 대 모의
#   Output/O_curves.csv           지점별 일별 병진전곡선
#   Output/O_inoculum.csv         D_inoc 대 관측 초발일 (검증)
#   Output/O_damping_profile.csv  감쇠율 단면 (RUN_PROFILE = TRUE 일 때 갱신)
#   Figs/O_obs_vs_sim.png, Figs/O_curves.png, Figs/O_inoculum.png
#
# 실행:  LANG=C.UTF-8 Rscript run_O_calibration.R
###############################################################################

rm(list = ls())

## SET #########################################################################
rootDir   <- getwd()
FILE_SRV  <- "data/O_survey.csv"
DIR_WTH   <- "data/wth_O"
LINK      <- "s2i"       # severityToIncidence.R 변환 사용
LOSS      <- "sse"
FIT_SPACE <- "severity"  # 모형 고유 출력 공간에서 잔차를 잰다 (§pas_calibrate)
SUBSET    <- NA          # ID 접두사로 부분집합을 보고 싶을 때만 "Y25"/"Y26".
                         #   NA = O계열 22행 전부 (기본).
                         #   주의 — ID 의 Y25/Y26 은 조사연도가 아니라 식별자
                         #   접두사다. 22행 모두 2026년에 수집된 자료이고, 첨부된
                         #   시간기상(2026-05-01~08-19)이 전 행에 올바르게 대응한다.

## 감쇠 기작 (§.pas_deriv). 아래 값은 O_damping_profile.csv 단면의 최적점이다.
TURN     <- 0.001        # 과실 회전율 (1/도일)
REMOVAL  <- 0.010        # 이환과 즉시제거 추가율 (removal = 1 인 지점에만)
## 적합 모수 — 2026 O계열 22행에서 식별 가능한 조합 (FINDINGS.md §8)
##   baserho  최대 감염률. 어떤 설정에서도 하한에 붙는다 = 자료는 단환을 지지한다
##   prim     baserho * xi0 (§재매개화). 척도
##   xi_decay 1차접종원 감쇠율. 유행 구간의 '모양'을 정한다.
##            이 모수를 넣은 것이 R2 를 -0.007 -> +0.178 로 바꾼 유일한 변경이다.
PAR0     <- c(baserho = 0.21, prim = 0.05, xi_decay = 0.02)

## 다중 시작점은 PAR0 에서 만든다. 손으로 적으면 PAR0 에 모수를 더했을 때 이름이
## 어긋나 optim 에 비유한값이 들어간다 (실제로 xi_decay 를 더했을 때 그렇게 깨졌다).
STARTS <- local({
  base <- list(c(baserho = 0.05, prim = 1), c(baserho = 0.50, prim = 0.005))
  lapply(base, function(b) {
    v <- PAR0
    for (k in intersect(names(b), names(v))) v[[k]] <- b[[k]]
    v
  })
})

RUN_PROFILE  <- FALSE    # TRUE 면 감쇠율 단면을 다시 계산한다 (약 40분)
PROF_TURN    <- c(0, 0.001, 0.003, 0.01, 0.03, 0.10)
PROF_REMOVAL <- c(0, 0.01, 0.05, 0.20)
################################################################################

source(file.path(rootDir, "severityToIncidence.R"))     # 공식 변환식
## 위험도 예측모형은 pepperAnthracnoseSim_v1.R 이 같은 폴더에서 자동 로드한다
## (v5 -> v4 순서). 여기서 따로 source 하지 않는다.
source(file.path(rootDir, "pepperAnthracnoseSim_v1.R"))

cat("감염위험 엔진:",
    if (!is.na(PAS_ENGINE_FILE)) PAS_ENGINE_FILE
    else "pepperAnthracnoseSim 내장 (v5 와 동일 규칙)",
    if (exists("pa_inoculum_ready")) "/ D_inoc: 정식 pa_inoculum_ready()"
    else "/ D_inoc: 내장", "\n")

dir.create(file.path(rootDir, "Output"), showWarnings = FALSE)
dir.create(file.path(rootDir, "Figs"),   showWarnings = FALSE)


## 1. 자료 적재 ----------------------------------------------------------------
srv <- read.csv(file.path(rootDir, FILE_SRV), stringsAsFactors = FALSE)
srv_all <- srv[!is.na(srv$obs_incidence) & !is.na(srv$planting_doy), , drop = FALSE]
srv <- if (is.na(SUBSET)) srv_all else srv_all[srv_all$id_prefix == SUBSET, , drop = FALSE]
cat("O계열 전체:", nrow(srv_all), "행 / 적합 대상:", nrow(srv), "행,",
    length(unique(srv$wth_id)), "농가그룹\n")

## 시간기상은 농가그룹 단위라 부계통(-1, -2)이 공유한다. 한 번만 읽고 캐시한다.
wids <- unique(srv$wth_id)
hcache <- setNames(lapply(wids, function(i) {
  f <- file.path(rootDir, DIR_WTH, paste0(i, ".csv"))
  if (!file.exists(f)) stop("기상파일 없음: ", f)
  pas_hourly(read.csv(f, stringsAsFactors = FALSE,
                      colClasses = c(data_dt_str = "character")))
}), wids)
cache <- lapply(srv$wth_id, function(i) hcache[[i]])

## 부계통은 기상·정식일·제거관행이 같아 예측이 동일하다. key 로 중복계산을 없앤다.
rflag <- ifelse(is.na(srv$removal), 0, srv$removal)
sites <- lapply(seq_len(nrow(srv)), function(i) list(
  id = srv$id[i], planting_doy = as.integer(srv$planting_doy[i]),
  obs = as.numeric(srv$obs_incidence[i]), removal_flag = rflag[i], wth = NULL,
  key = paste(srv$wth_id[i], srv$planting_doy[i], rflag[i])))
cat("  고유 (기상, 정식일, 제거관행) 조합:",
    length(unique(vapply(sites, function(s) s$key, ""))),
    "/ 이환과 즉시제거:", sum(rflag), "행\n")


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


## 3. 감쇠율 단면 (선택) --------------------------------------------------------
## 각 (turn, removal) 에서 baserho 와 prim 만 적합한다. 2모수라 수렴이 빠르고
## 결과가 단면표로 읽혀 해석이 된다. 4모수 동시 탐색은 고원에서 멈춘다.
if (RUN_PROFILE) {
  cat("\n=== 감쇠율 단면 ===\n")
  one <- function(tu, rm_) {
    cc <- pas_calibrate(sites, par0 = PAR0, loss = LOSS,
                        fixed = list(link = LINK, turn = tu, removal = rm_),
                        cache = cache, fit_space = FIT_SPACE,
                        starts = STARTS)
    cat(sprintf("  turn=%-6.3f removal=%-5.3f baserho=%-8.4f xi0=%-10.4g | sev RMSE=%.4f R2=%+.3f\n",
                tu, rm_, cc$par[["baserho"]], cc$par[["xi0"]],
                cc$fit_sev[["RMSE"]], cc$fit_sev[["R2"]]))
    flush.console()
    data.frame(turn = tu, removal = rm_, baserho = cc$par[["baserho"]],
               prim = cc$par[["prim"]], xi0 = cc$par[["xi0"]],
               sev_RMSE = cc$fit_sev[["RMSE"]], sev_r = cc$fit_sev[["r"]],
               sev_R2 = cc$fit_sev[["R2"]], inc_RMSE = cc$fit[["RMSE"]],
               inc_r = cc$fit[["r"]], inc_R2 = cc$fit[["R2"]])
  }
  P1 <- do.call(rbind, lapply(PROF_TURN, one, rm_ = 0))
  tu <- P1$turn[which.min(P1$sev_RMSE)]
  P2 <- do.call(rbind, lapply(setdiff(PROF_REMOVAL, 0), one, tu = tu))
  prof <- rbind(P1, P2)
  write.csv(prof, file.path(rootDir, "Output", "O_damping_profile.csv"),
            row.names = FALSE)
  k <- which.min(prof$sev_RMSE)
  TURN <- prof$turn[k]; REMOVAL <- prof$removal[k]
  cat(sprintf("단면 최적: turn=%.3f removal=%.3f\n", TURN, REMOVAL))
}


## 3b. 도달 가능한 R² 상한 --------------------------------------------------
## 부계통은 기상·정식일이 같아 모형이 같은 값을 낼 수밖에 없다. 그 '그룹 내'
## 분산은 기상 기반 모형이 원리적으로 설명할 수 없다. 남은 '그룹 간' 분산이
## 상한이다. 단, 실제 구속 조건은 이쪽이 아니라 노출-병 상관 쪽이다 (FINDINGS §5).
{
  y <- srv$obs_incidence
  ss_tot <- sum((y - mean(y))^2)
  ss_wit <- sum((y - ave(y, srv$wth_id))^2)
  cat(sprintf("\n설명 불가 분산(부계통 내): %.1f%% -> 기상 기반 모형의 R2 상한 = %.3f\n",
              100 * ss_wit / ss_tot, 1 - ss_wit / ss_tot))
}


## 4. 캘리브레이션 -------------------------------------------------------------
cat(sprintf("\n=== 캘리브레이션 · turn=%.3f removal=%.3f ===\n",
            TURN, REMOVAL))
cal <- pas_calibrate(sites, par0 = PAR0, loss = LOSS,
                     fixed = list(link = LINK, turn = TURN, removal = REMOVAL),
                     cache = cache, fit_space = FIT_SPACE,
                     starts = STARTS)
cat("\n적합 모수:\n"); print(signif(cal$par, 5))
cat("\n적합도 — severity 공간 (적합 기준):\n"); print(round(cal$fit_sev, 4))
cat("\n적합도 — incidence 공간 (관측 원단위):\n"); print(round(cal$fit, 4))

res <- cal$result
res$wth_id     <- srv$wth_id
res$resistance <- srv$resistance
res$first_doy  <- srv$first_doy
res$removal    <- rflag
res$resid      <- res$sim - res$obs

write.csv(data.frame(
  parameter = c(names(cal$par), paste0("sev_", names(cal$fit_sev)),
                paste0("inc_", names(cal$fit))),
  value = c(cal$par, cal$fit_sev, cal$fit),
  link = LINK, loss = LOSS, fit_space = FIT_SPACE,
  turn = TURN, removal = REMOVAL, convergence = cal$conv),
  file.path(rootDir, "Output", "O_par.csv"), row.names = FALSE)
write.csv(res, file.path(rootDir, "Output", "O_sites.csv"), row.names = FALSE)
cat("\n지점별 결과:\n")
print(res[, c("id", "planting", "D_inoc", "obs_sev", "sim_sev", "obs", "sim", "resid")],
      row.names = FALSE, digits = 3)


## 5. 적합 모수로 병진전곡선 재계산 --------------------------------------------
curves <- do.call(rbind, lapply(seq_len(nrow(srv)), function(i) {
  r <- pas_simulate(NULL, planting_doy = srv$planting_doy[i], hourly = cache[[i]],
                    baserho = cal$par[["baserho"]], xi0 = cal$par[["xi0"]],
                    turn = TURN, removal = REMOVAL, removal_flag = rflag[i],
                    link = LINK)
  cbind(id = srv$id[i], obs = srv$obs_incidence[i], r$daily)
}))
write.csv(curves, file.path(rootDir, "Output", "O_curves.csv"), row.names = FALSE)


## 6. 그림 ---------------------------------------------------------------------
png(file.path(rootDir, "Figs", "O_obs_vs_sim.png"), 1100, 1100, res = 150)
lim <- c(0, max(res$obs, res$sim, na.rm = TRUE) * 1.08)
plot(res$obs, res$sim, xlim = lim, ylim = lim, pch = 19,
     col = ifelse(res$resistance > 0, "#2c7fb8c0", "#d9534fc0"), cex = 1.3,
     xlab = "관측 Y2 피해도_전체 (발병과율)", ylab = "모의 발병과율",
     main = sprintf("O계열 캘리브레이션  RMSE=%.3f  r=%.3f  R2=%.3f  n=%d",
                    cal$fit[["RMSE"]], cal$fit[["r"]], cal$fit[["R2"]],
                    cal$fit[["n"]]))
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
     main = "접종원 가용일 검증 — 1:1 선 위쪽이면 D_inoc 이 초발보다 이르다")
abline(0, 1, lty = 2); grid()
dev.off()

cat("\n완료. Output/ 과 Figs/ 를 확인하십시오.\n")
