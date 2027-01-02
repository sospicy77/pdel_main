################################################################################
# make_final_report.R — 최종 적합 결과 보고 (표 · 그래프 · 통계)
#
#   LANG=C.UTF-8 Rscript make_final_report.R
#
# 읽는 것 : Output/O_par.csv, O_sites.csv, O_curves.csv, O_cv_grouped_B.csv
# 내는 것 : Figs/O_final_report.png, Output/O_final_table.csv
################################################################################

rootDir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) ".")
source(file.path(rootDir, "severityToIncidence.R"))
source(file.path(rootDir, "pepperAnthracnoseSim_v1.R"))

st  <- read.csv(file.path(rootDir, "Output/O_sites.csv"),      stringsAsFactors = FALSE)
pr  <- read.csv(file.path(rootDir, "Output/O_par.csv"),        stringsAsFactors = FALSE)
cv  <- read.csv(file.path(rootDir, "Output/O_cv_grouped_B.csv"), stringsAsFactors = FALSE)
cur <- read.csv(file.path(rootDir, "Output/O_curves.csv"),     stringsAsFactors = FALSE)
gv  <- function(k) pr$value[pr$parameter == k]
## removal 은 적합에 '고정값으로' 쓴 값이다. PAS 기본값이 아니라 산출물에서
## 읽어야 한다 (PAS$removal = 0 이라 그대로 찍으면 틀린다).
REMOVAL_USED <- pr$removal[1]

## CV 예측(severity) -> incidence
st$sim_cv_sev <- cv$sim_cv[match(st$id, cv$id)]
st$sim_cv     <- convert_severity_to_incidence(st$sim_cv_sev)

gof <- function(sim, obs) {
  ok <- !is.na(sim) & !is.na(obs); s <- sim[ok]; o <- obs[ok]
  c(n = sum(ok), RMSE = sqrt(mean((s-o)^2)), MAE = mean(abs(s-o)),
    bias = mean(s-o), r = cor(s,o), R2 = 1 - sum((s-o)^2)/sum((o-mean(o))^2))
}

################################################################################
## 1. 최종 모수
################################################################################
cat("\n################ 최종 적합 모형의 매개변수 ################\n\n")
cat("[A] 캘리브레이션으로 추정한 모수 — 2026 O계열 22행, Y2 피해도_전체 기준\n\n")
cat(sprintf("  %-10s %-14s %s\n", "모수", "값", "뜻"))
cat(sprintf("  %-10s %-14.5g %s\n", "baserho", gv("baserho"),
            "최대 감염률 (1/도일). 탐색 하한 = 자료는 단환을 지지"))
cat(sprintf("  %-10s %-14.5g %s\n", "prim",    gv("prim"),
            "baserho x xi0. 유행의 척도"))
cat(sprintf("  %-10s %-14.5g %s\n", "xi_decay",gv("xi_decay"),
            sprintf("1차접종원 감쇠율 (1/도일). 반감 %.0f 도일", log(2)/gv("xi_decay"))))
cat(sprintf("  %-10s %-14.5g %s\n", "xi0",     gv("xi0"),
            "= prim / baserho (파생값, 독립 모수 아님)"))
cat("\n[B] 고정한 모수 — 출처 모형에서 그대로 가져왔고 적합하지 않았다\n\n")
fx <- rbind(
 c("removal",  sprintf("%.3f", REMOVAL_USED), "이환과 즉시제거율 (1/도일). 설문 해당 3행에만"),
 c("tL",       sprintf("%.1f", PAS$tL),      "잠복기 (도일). getUserInput_dev.R"),
 c("tI",       sprintf("%.0f", PAS$tI),      "전염기 (도일). getUserInput_dev.R"),
 c("Amax",     sprintf("%.3f", PAS$Amax),    "최대 열매 표면적 (cm2/주). odeModel_dev2.R"),
 c("A_b",      sprintf("%.3f", PAS$A_b),     "열매 growth 형상모수. odeModel_dev2.R"),
 c("A_r",      sprintf("%.4f", PAS$A_r),     "열매 growth 증가율 (1/도일). odeModel_dev2.R"),
 c("dd_base",  sprintf("%.1f", PAS$dd_base), "도일 기준온도. thermalAnthrRisk.R"),
 c("dwnthshd", sprintf("%.1f", PAS$dwnthshd),"relrho 하한 ACCIR. thermalAnthrRisk.R"),
 c("uprthshd", sprintf("%.1f", PAS$uprthshd),"로지스틱 변곡점. thermalAnthrRisk.R"),
 c("k_rho",    sprintf("%.1f", PAS$k_rho),   "로지스틱 기울기. thermalAnthrRisk.R"),
 c("gdd_req",  sprintf("%.0f", PAS$gdd_req), "D_inoc 열시간 임계. pepperAnthracnoseRisk v5"),
 c("rain_mm/n/win", sprintf("%.0f/%.0f/%.0f", PAS$rain_mm, PAS$rain_n, PAS$rain_win),
                                             "D_inoc 강우 조건. pepperAnthracnoseRisk v5"),
 c("sev_alpha",sprintf("%.3f", PAS$sev_alpha),"severity->incidence. severityToIncidence.R"),
 c("sev_beta", sprintf("%.3f", PAS$sev_beta), "severity->incidence. severityToIncidence.R"))
for (i in seq_len(nrow(fx))) cat(sprintf("  %-16s %-10s %s\n", fx[i,1], fx[i,2], fx[i,3]))

################################################################################
## 2. 관측 대 모의 비교표
################################################################################
cat("\n\n################ 관측 대 모의 — 발병과율 (incidence) ################\n\n")
o <- st[order(-st$obs), ]
cat(sprintf("  %-11s %4s %6s %8s %8s %9s %8s\n",
            "지점", "정식", "D_inoc", "관측", "모의", "잔차", "CV모의"))
cat("  ", strrep("-", 62), "\n", sep="")
for (i in seq_len(nrow(o)))
  cat(sprintf("  %-11s %4d %6d %8.4f %8.4f %+9.4f %8.4f\n",
      o$id[i], o$planting[i], o$D_inoc[i], o$obs[i], o$sim[i],
      o$sim[i]-o$obs[i], o$sim_cv[i]))
cat("  ", strrep("-", 62), "\n", sep="")
cat(sprintf("  %-11s %4s %6s %8.4f %8.4f %+9.4f %8.4f\n", "평균", "", "",
    mean(o$obs), mean(o$sim), mean(o$sim-o$obs), mean(o$sim_cv)))

################################################################################
## 3. 통계
################################################################################
gi <- gof(st$sim, st$obs);          gis <- gof(st$sim_sev, st$obs_sev)
gc_ <- gof(st$sim_cv, st$obs);      gcs <- gof(st$sim_cv_sev, st$obs_sev)
cat("\n\n################ 적합도 통계 ################\n\n")
cat(sprintf("  %-26s %3s %7s %7s %8s %7s %7s\n","","n","RMSE","MAE","bias","r","R2"))
pl <- function(lab, g) cat(sprintf("  %-26s %3d %7.4f %7.4f %+8.4f %+7.3f %+7.3f\n",
                           lab, g["n"], g["RMSE"], g["MAE"], g["bias"], g["r"], g["R2"]))
pl("발병과율 (표본내)",   gi)
pl("발병과율 (교차검증)", gc_)
pl("병반면적률 (표본내)", gis)
pl("병반면적률 (교차검증)", gcs)
cat("\n  적합은 병반면적률(severity) 공간에서 했다. 발병과율은 공식 변환식으로 옮긴 값이다.\n")
cat("  교차검증은 기상그룹 13개를 하나씩 빼는 LOGO-CV (run_O_crossval.R).\n")
sp <- cor(st$sim, st$obs, method="spearman")
cat(sprintf("\n  순위상관 (Spearman, 표본내) = %+.3f\n", sp))
cat(sprintf("  관측 범위 %.3f ~ %.3f (평균 %.3f) / 모의 범위 %.3f ~ %.3f (평균 %.3f)\n",
    min(st$obs), max(st$obs), mean(st$obs), min(st$sim), max(st$sim), mean(st$sim)))

## 병진전곡선이 단조증가인지 실제로 검사한다 — v1.1 의 핵심 수정 사항이다.
{
  dec <- 0; mn <- 0
  for (i in unique(cur$id)) {
    d <- cur[cur$id == i, ]; d <- d[order(d$doy), ]
    dv <- diff(d$sev); mn <- min(mn, min(dv))
    if (any(dv < -1e-12)) dec <- dec + 1
  }
  cat(sprintf("\n  병진전곡선 단조성: 감소하는 지점 %d / %d, 최소 일증분 %.3g\n",
              dec, length(unique(cur$id)), mn))
}

write.csv(st[, c("id","planting","D_inoc","obs","sim","sim_cv","obs_sev","sim_sev",
                 "sim_cv_sev","wth_id","first_doy","removal")],
          file.path(rootDir, "Output/O_final_table.csv"), row.names = FALSE)

################################################################################
## 4. 그래프
################################################################################
S1 <- "#257de0"; S2 <- "#f47230"           # 검증된 기본 팔레트 슬롯 1·2
TXT <- "#191919"; TX2 <- "#666666"; GRID <- "#e6e6e6"

png(file.path(rootDir, "Figs/O_final_report.png"), width = 2000, height = 1020, res = 160)
par(mfrow = c(1,2), mar = c(5.8,4.2,4.4,3.0), mgp = c(2.6,0.7,0),
    family = "sans", col.axis = TX2, col.lab = TXT, fg = TX2)
## 세로축 이름은 가로로 눕혀 축 위에 둔다 — 한글은 90도 회전하면 읽기 나쁘다
ylab_h <- function(txt) mtext(txt, side = 3, line = 0.9, adj = 0, at = par("usr")[1],
                              cex = 0.82, col = TX2)

## --- (가) 관측 대 모의 ------------------------------------------------------
lim <- c(0, max(st$obs, st$sim, st$sim_cv, na.rm=TRUE) * 1.06)
plot(NA, xlim = lim, ylim = lim, xlab = "관측 발병과율  (Y2 피해도_전체)",
     ylab = "", main = "", bty = "n", las = 1)
ylab_h("모의 발병과율")
abline(h = pretty(lim), v = pretty(lim), col = GRID, lwd = 1)
abline(0, 1, col = TX2, lwd = 2, lty = 2)
## 같은 기상그룹(부계통)은 모의값이 같다 — 수평으로 이어 보여 준다
for (g in unique(st$wth_id)) {
  k <- which(st$wth_id == g)
  if (length(k) > 1) segments(min(st$obs[k]), st$sim[k[1]],
                              max(st$obs[k]), st$sim[k[1]], col = "#c9c9c9", lwd = 2)
}
points(st$obs, st$sim_cv, pch = 21, cex = 1.5, lwd = 2, col = S2, bg = "white")
points(st$obs, st$sim,    pch = 21, cex = 1.6, lwd = 2, col = "white", bg = S1)
worst <- order(abs(st$sim - st$obs), decreasing = TRUE)[1:3]
text(st$obs[worst], st$sim[worst], st$id[worst], pos = c(2,2,4),
     cex = 0.78, col = TXT, offset = 0.65)
title(main = "(가) 관측 대 모의 발병과율", adj = 0, cex.main = 1.15, col.main = TXT,
      font.main = 1, line = 3.0)
mtext(sprintf("표본내 RMSE %.3f  r %+.2f  R\u00b2 %+.2f      교차검증 RMSE %.3f  R\u00b2 %+.2f",
      gi["RMSE"], gi["r"], gi["R2"], gc_["RMSE"], gc_["R2"]),
      side = 3, adj = 0, line = 2.0, cex = 0.8, col = TX2)
legend("topleft", bty = "n", cex = 0.86, pt.cex = 1.4, text.col = TXT,
       legend = c("표본내 적합", "교차검증 (LOGO)", "1:1", "부계통 쌍 (모의값 동일)"),
       pch = c(21,21,NA,NA), lty = c(NA,NA,2,1), lwd = 2,
       col = c("white", S2, TX2, "#c9c9c9"), pt.bg = c(S1,"white",NA,NA))

## --- (나) 병 진전곡선 -------------------------------------------------------
plot(NA, xlim = c(120, 240), ylim = c(0, max(st$obs)*1.06),
     xlab = "일련일 (DOY)", ylab = "", bty = "n", las = 1, xaxt = "n")
axis(1, at = seq(120, 240, 20))
mtext("발병과율 (누적)", side = 3, line = 0.9, adj = 0,
      at = par("usr")[1], cex = 0.82, col = TX2)
abline(h = pretty(c(0, max(st$obs))), col = GRID, lwd = 1)
for (i in unique(cur$id)) {
  d <- cur[cur$id == i, ]
  lines(d$doy, convert_severity_to_incidence(d$sev), col = adjustcolor(S1, 0.55), lwd = 2)
}
abline(v = 227, col = TX2, lwd = 2, lty = 3)
text(227, max(st$obs)*1.02, "8/15 병조사", pos = 2, cex = 0.8, col = TX2, offset = 0.4)
points(rep(227, nrow(st)), st$obs, pch = 21, cex = 1.5, lwd = 2, col = "white", bg = S2)
rug(unique(st$D_inoc), side = 1, lwd = 2, col = S1, ticksize = 0.03)
title(main = "(나) 모의 병진전곡선과 8/15 관측", adj = 0, cex.main = 1.15,
      col.main = TXT, font.main = 1, line = 3.0)
mtext(sprintf("%d개 지점 = %d개 기상그룹 · 눈금은 D_inoc %d~%d · 모든 곡선 단조증가",
      nrow(st), length(unique(st$wth_id)), min(st$D_inoc), max(st$D_inoc)),
      side = 3, adj = 0, line = 2.0, cex = 0.8, col = TX2)
legend("topleft", bty = "n", cex = 0.86, pt.cex = 1.4, text.col = TXT,
       legend = c("모의 병진전곡선", "관측 (8/15)"),
       pch = c(NA,21), lty = c(1,NA), lwd = 2,
       col = c(adjustcolor(S1,0.55), "white"), pt.bg = c(NA, S2))
## 발병 전 구간이 0 이 아니라 0.01 에 붙어 있는 것은 모형이 아니라 변환식 탓이다.
mtext("발병 전 0.01 은 severityToIncidence.R 의 바닥값 (병반면적률 <= 0.001 -> 발병과율 0.01)",
      side = 1, adj = 0, line = 4.0, at = par("usr")[1], cex = 0.7, col = TX2)
invisible(dev.off())
cat("\n그림: Figs/O_final_report.png\n표  : Output/O_final_table.csv\n")
