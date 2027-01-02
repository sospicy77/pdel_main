################################################################################
# run_O_crossval.R — 그룹단위 교차검증 (LOGO-CV)
#
# 왜 그룹 단위인가
#   부계통(-1, -2)은 기상도 정식일도 같아 모형이 같은 값을 낼 수밖에 없다.
#   행 단위로 빼면 같은 기상이 훈련과 검증 양쪽에 들어가 정보가 새고 R2 가
#   부풀려진다. 그래서 기상그룹(13개)을 통째로 뺀다.
#
# 왜 이어 돌리기가 되게 했나
#   겹 하나에 3~5분, 13겹에 1시간 안팎이 걸린다. 겹마다 결과를 체크포인트
#   파일에 적고, 이미 끝난 겹은 건너뛴다. 중간에 끊겨도 다시 실행하면 이어서
#   간다. 끝나면 요약을 내고 Output/ 에 저장한다.
#
# 실행
#   LANG=C.UTF-8 Rscript run_O_crossval.R          # B 모형 (xi_decay 적합)
#   LANG=C.UTF-8 Rscript run_O_crossval.R A        # A 모형 (xi_decay = 0)
################################################################################

MODEL   <- { a <- commandArgs(TRUE); if (length(a) && toupper(a[1]) == "A") "A" else "B" }
rootDir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) ".")
source(file.path(rootDir, "severityToIncidence.R"))
source(file.path(rootDir, "pepperAnthracnoseSim_v1.R"))

CK   <- file.path(rootDir, "Output", sprintf("O_cv_folds_%s.csv", MODEL))
## 이환과 즉시제거율. run_O_calibration.R 의 REMOVAL 과 같은 값이어야 한다.
## (turn 은 v1.1 에서 모형에서 제거했다 — FINDINGS.md §11)
REMOVAL <- 0.010
OUT  <- file.path(rootDir, "Output", sprintf("O_cv_grouped_%s.csv", MODEL))
dir.create(file.path(rootDir, "Output"), showWarnings = FALSE)

srv  <- read.csv(file.path(rootDir, "data/O_survey.csv"), stringsAsFactors = FALSE)
wids <- unique(srv$wth_id)
hc   <- setNames(lapply(wids, function(i) pas_hourly(read.csv(
          file.path(rootDir, "data/wth_O", paste0(i, ".csv")),
          stringsAsFactors = FALSE, colClasses = c(data_dt_str = "character")))), wids)
cache <- lapply(srv$wth_id, function(i) hc[[i]])
rflag <- ifelse(is.na(srv$removal), 0, srv$removal)
sites <- lapply(seq_len(nrow(srv)), function(i) list(
  id = srv$id[i], planting_doy = srv$planting_doy[i], obs = srv$obs_incidence[i],
  removal_flag = rflag[i], wth = NULL,
  key = paste(srv$wth_id[i], srv$planting_doy[i], rflag[i])))
obs_sev <- convert_incidence_to_severity(srv$obs_incidence)
grp <- srv$wth_id; ug <- unique(grp)

## A 와 B 는 시작점 수·고정값을 똑같이 맞춘다. 다른 점은 xi_decay 뿐이다.
if (MODEL == "B") {
  FIX <- list(link="s2i", removal=REMOVAL, baserho=1e-4)
  PAR0 <- c(prim = 0.05, xi_decay = 0.02)
  ST   <- list(c(prim=1, xi_decay=0.01), c(prim=10, xi_decay=0.005))
} else {
  FIX <- list(link="s2i", removal=REMOVAL, xi_decay=0)
  PAR0 <- c(baserho = 0.21, prim = 0.05)
  ST   <- list(c(baserho=0.01, prim=1), c(baserho=1e-3, prim=10))
}

done <- if (file.exists(CK)) read.csv(CK, stringsAsFactors = FALSE) else NULL
todo <- if (is.null(done)) ug else setdiff(ug, unique(done$grp))
cat(sprintf("=== %s 모형 LOGO-CV — 완료 %d겹 / 남은 %d겹 ===\n",
            MODEL, length(ug) - length(todo), length(todo)))

for (g in todo) {
  t0 <- Sys.time()
  tr <- which(grp != g); te <- which(grp == g)
  cc <- pas_calibrate(sites[tr], par0 = PAR0, loss = "sse", fixed = FIX,
                      cache = cache[tr], fit_space = "severity", starts = ST)
  a  <- list(removal = REMOVAL, xi0 = cc$par[["xi0"]],
             hourly_cache = cache[te])
  a$baserho  <- if ("baserho" %in% names(cc$par)) cc$par[["baserho"]] else 1e-4
  a$xi_decay <- if ("xi_decay" %in% names(cc$par)) cc$par[["xi_decay"]] else 0
  pv <- do.call(pas_run_sites, c(list(sites[te]), a))$sim_sev
  done <- rbind(done, data.frame(grp = g, id = srv$id[te], obs_sev = obs_sev[te],
                sim_cv = pv, baserho = a$baserho, prim = cc$par[["prim"]],
                xi_decay = a$xi_decay))
  write.csv(done, CK, row.names = FALSE)
  cat(sprintf("  %-10s prim=%-8.4g xi_decay=%.5f  (%.0f초)\n", g, cc$par[["prim"]],
      a$xi_decay, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  flush.console()
}

if (length(unique(done$grp)) == length(ug)) {
  ok <- !is.na(done$sim_cv)
  ss <- sum((done$sim_cv[ok] - done$obs_sev[ok])^2)
  st <- sum((done$obs_sev[ok] - mean(done$obs_sev[ok]))^2)
  cat(sprintf("\n=== %s 모형 CV 완료 ===\nRMSE %.4f  r %+.3f  R2 %+.3f  (n=%d)\n",
      MODEL, sqrt(ss / sum(ok)), cor(done$sim_cv[ok], done$obs_sev[ok]),
      1 - ss / st, sum(ok)))
  u <- done[!duplicated(done$grp), ]
  cat(sprintf("겹별 prim    : 중앙 %.4g  범위 %.4g ~ %.4g\n",
      median(u$prim), min(u$prim), max(u$prim)))
  if (MODEL == "B") cat(sprintf("겹별 xi_decay: 중앙 %.5f  범위 %.5f ~ %.5f\n",
      median(u$xi_decay), min(u$xi_decay), max(u$xi_decay)))
  write.csv(done[, c("id","grp","obs_sev","sim_cv")], OUT, row.names = FALSE)
  cat("저장:", basename(OUT), "\n")
}
