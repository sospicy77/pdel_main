# header #######################################################################
# pepperAnthracnoseRisk v4.0 — 고추탄저병 감염위험 모형
#
#   v1.0  Kang/Ahn 표준 구현 (thermalAnthrRisk.R 기준, 시간단위)
#   v2.0  엔진 확정 — 엽면습윤 RH>=90 또는 강우, 유효 기온범위 20~33 C
#   v3.0  기상위험도 AIRs (취약성평가용 계절 지표)
#   v4.0  + 접종원 가용일 모듈 — 구동 시작일을 정식일 이후 기상으로 결정  <<< 신규
#
# v4.0 은 서로 목적이 다른 두 가지 산출물을 낸다. 섞어 쓰지 말 것.
#
#   (1) 살포 의사결정 — pa_predict()
#       지점별 접종원 가용일 D_inoc 부터 8/15 까지, 일 최고 AIR > 3 인 날 경보.
#       D_inoc 은 정식일 이후의 열시간과 강우로 정한다 (v4.0 신규).
#
#   (2) 기상위험도(취약성평가) — pa_weather_risk()
#       고정 기간 7/1~8/15 의 AIRs. v3.0 과 완전히 동일하며 D_inoc 을 쓰지 않는다.
#       2025·2026 설문자료의 '새노출값'이 이 값이므로 정의를 바꾸지 않는다.
#
# 인용
#   주 인용: Ahn et al. (2008) Plant Pathol. J. 24(1):46-51.
#            Wt = -0.659*T + 25.108, 시간별 1/Wt 누적, 습윤 대용 RH/강우, 경보 AIR>3.
#   6시간 건조 초기화: Kang et al. (2010) Plant Pathol. J. 26(1):17-24 (Eq.7).
#   Kang(2010) 은 선형식을 열등하다고 결론하므로 주 인용으로 쓰지 않는다.
#
# 원 모형에서 적용하지 않은 요소 (§20.7)
#   - 강우 4 mm/h 초기화 (Kang Eq.7): 접종원 양이 아니라 감염 조건을 다루므로 제외.
#   - 강우 후 6시간 습윤 연장 (Ahn): 모든 지점에서 시간별 RH 가 관측되어 직접 판정.
#   - 습윤기간 평균기온: 해당 시각 기온을 쓴다.
#   - 감염위험 산출부의 강우 모듈: 네 계열을 시험했으나 효과가 없어 넣지 않는다(§20.2).
#     강우는 접종원 가용일 판정에만 쓴다.
#
# 의존: 없음 (base R). v1~v3 를 같은 폴더에서 자동 source.
###############################################################################

## 선행 버전 로드 --------------------------------------------------------------
local({
  .d <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) ".")
  for (.f in c("pepperAnthracnoseRisk.R",
               "pepperAnthracnoseRisk_v2.R",
               "pepperAnthracnoseRisk_v3.R")) {
    .p <- file.path(.d, .f)
    if (file.exists(.p)) source(.p, local = FALSE)
    else if (!exists(sub("\\.R$", "", .f)))
      stop(.f, " 을 먼저 source() 하십시오.")
  }
})


## 설정 ------------------------------------------------------------------------
PA_V4 <- list(
  ## 엔진 (v2.0 과 동일 — 바꾸지 않는다)
  rh_on      = 90,          # 엽면습윤 판정 상대습도 (%)
  rain_on    = 0,           # 엽면습윤 판정 강우 (mm, 초과)
  temp_range = c(20, 33),   # 유효 기온범위 (degree C). 실효는 하한 20 뿐
  dry_reset  = 6,           # 누적건조 초기화 (시간)

  ## 접종원 가용일 D_inoc (v4.0 신규, §19.2)
  gdd_base   = 10,          # 열시간 기준온도 (degree C)
  gdd_req    = 560,         # 정식후 누적 열시간 임계 (degree C-day)
  rain_mm    = 10,          # 강우 사건으로 셀 일강우 하한 (mm)
  rain_n     = 2,           # 필요한 강우 사건 수
  rain_win   = 14,          # 강우 사건을 세는 이동창 (일, 당일 포함)
  lead       = 0,           # 보호살균제 선행일수 (일): 보호 개시 = D_inoc - lead
                            #   기본 0 = D_inoc 당일 개시. 운용상 D_inoc 은 7일 기상예보로
                            #   미리 산출할 수 있으므로 별도 선행일수가 없어도 준비 시간이
                            #   확보된다. 예보 없이 실측 기상만 쓰거나 더 큰 안전여유를
                            #   원하면 lead 를 키운다 (문서 14.x 민감도 참조):
                            #   lead=7 이면 95 농가-연도 전체에서 관측 초발일보다 최소
                            #   10일 앞서지만 절감은 51.9% -> 42.8% 로 줄어든다.
  min_start  = NA,          # 시작일 하한 DOY (NA = 제한 없음)
  max_start  = NA,          # 시작일 상한 DOY (NA = 제한 없음)
  col_rain   = "rn_60m",    # 시간강우 컬럼명 (일강우 합계용)

  ## 살포 경보
  warn_thr   = 3,           # 일 최고 AIR 경보 임계 (Ahn et al. 2008)
  pred_end   = "08-15",     # 경보 구동 종료 (월-일)

  ## 기상위험도 (v3.0 과 동일 — 고정 기간)
  risk_start = "07-01",
  risk_end   = "08-15",
  ir_thr     = 0.45,
  mm_lo      = 0,
  mm_hi      = 44.56
)


# 1. 시간별 감염위험 ###########################################################

#' 시간별 기상 -> 시간별 감염위험 (v2.0 엔진, v3 과 동일)
pepperAnthracnoseRisk4 <- function(wth,
                                   rh_on           = PA_V4$rh_on,
                                   rain_on         = PA_V4$rain_on,
                                   temp_range      = PA_V4$temp_range,
                                   dry_reset_hours = PA_V4$dry_reset,
                                   ...) {
  pepperAnthracnoseRisk2(wth,
                         rh_on           = rh_on,
                         rain_on         = rain_on,
                         temp_range      = temp_range,
                         dry_reset_hours = dry_reset_hours,
                         ...)
}


# 2. 접종원 가용일 D_inoc  (v4.0 신규) #########################################

#' 시간별 결과 -> 일별 요약 (DOY, 평균기온, 일강우, 일 최고 AIR)
#'
#' @param res   pepperAnthracnoseRisk4() 반환값
#' @param wth   원 시간별 기상 (일강우 합계를 내기 위해 필요)
#' @param col_rain 시간강우 컬럼명 (기본 "rn_60m")
#' @return data.frame(doy, date, tmean, rain, maxACCIR)
pa_daily <- function(res, wth = NULL, col_rain = PA_V4$col_rain) {
  d  <- as.Date(res$datetime)
  ud <- sort(unique(d))
  rain <- rep(NA_real_, length(ud))
  if (!is.null(wth)) {
    if (!col_rain %in% names(wth))
      stop("기상자료에 강우 컬럼 '", col_rain, "' 이 없습니다.")
    rv <- suppressWarnings(as.numeric(wth[[col_rain]]))
    if (length(rv) != nrow(res))
      stop("기상자료 행수(", length(rv), ")와 모형 결과 행수(", nrow(res), ")가 다릅니다.")
    rain <- as.numeric(tapply(rv, factor(d, ud), sum, na.rm = TRUE))
  }
  data.frame(
    doy      = as.integer(format(ud, "%j")),
    date     = ud,
    tmean    = as.numeric(tapply(res$temp,  factor(d, ud), mean, na.rm = TRUE)),
    rain     = as.numeric(rain),
    maxACCIR = as.numeric(tapply(res$ACCIR, factor(d, ud), max,  na.rm = TRUE)),
    stringsAsFactors = FALSE
  )
}

#' 접종원 가용일 D_inoc
#'
#'   D_inoc = 정식일 이후, 아래 두 조건이 모두 충족되는 첫날
#'     (a) 누적 열시간  sum( max(Tmean - gdd_base, 0) ) >= gdd_req
#'     (b) 최근 rain_win 일(당일 포함)에 일강우 >= rain_mm 인 날이 rain_n 회 이상
#'
#' (a) 는 월동 접종원의 증식과 착과에 필요한 열 축적을, (b) 는 분생포자의 형성과
#' 빗방울 비산(splash dispersal)에 필요한 강우 사건을 뜻한다.
#'
#' 2025+2026 에서 초발 기록이 있는 전체 101 지점(M·O 계열, 저항성 포함) 검증:
#' 중앙 DOY 183, 범위 173~198, **위반 0/101**, 최소 여유 4일, 중앙 여유 28일 (§23).
#' 이동창은 14일이 아니라 21일을 쓴다. 14일이면 24일 무강우 뒤 초발한 1 지점에서
#' 위반이 생기며, 21일로 넓혀도 O계열 보정(§19) 지표는 전혀 달라지지 않는다.
#'
#' @param dly          pa_daily() 반환값
#' @param planting_doy 정식일 DOY. NA 면 자료 첫날부터 누적한다.
#' @param ...          PA_V4 의 gdd_* / rain_* / min_start / max_start 덮어쓰기
#' @param raw          TRUE 면 판정 근거도 함께 반환
#'
#' @return raw=FALSE 면 D_inoc (DOY, 정수). 조건 미충족이면 NA.
#'         TRUE 면 list(D_inoc, date, limiting, gdd_doy, rain_doy, accum_from)
#'           limiting = "thermal" (열시간 충족일이 곧 D_inoc) /
#'                      "rain"    (강우 조건이 D_inoc 을 더 늦춤)
pa_inoculum_ready <- function(dly,
                              planting_doy = NA,
                              gdd_base  = PA_V4$gdd_base,
                              gdd_req   = PA_V4$gdd_req,
                              rain_mm   = PA_V4$rain_mm,
                              rain_n    = PA_V4$rain_n,
                              rain_win  = PA_V4$rain_win,
                              lead      = PA_V4$lead,
                              min_start = PA_V4$min_start,
                              max_start = PA_V4$max_start,
                              raw = FALSE) {
  if (!all(c("doy", "tmean", "rain") %in% names(dly)))
    stop("dly 에 doy, tmean, rain 열이 필요합니다. pa_daily() 를 쓰십시오.")
  if (anyNA(dly$rain))
    stop("일강우에 결측이 있습니다. pa_daily(res, wth) 로 강우를 넘기십시오.")
  n <- nrow(dly)

  ## 누적 시작: 정식일과 자료 첫날 중 늦은 쪽
  from <- if (is.na(planting_doy)) dly$doy[1] else max(planting_doy, dly$doy[1])
  if (!is.na(planting_doy) && planting_doy < dly$doy[1])
    warning(sprintf(
      "정식일(DOY %d)이 기상자료 시작일(DOY %d)보다 이릅니다. DOY %d 부터 누적합니다.",
      as.integer(planting_doy), dly$doy[1], dly$doy[1]))
  on <- dly$doy >= from

  ## (a) 열시간
  dd  <- ifelse(on, pmax(dly$tmean - gdd_base, 0), 0)
  dd[is.na(dd)] <- 0
  gdd <- cumsum(dd)
  ok_t <- gdd >= gdd_req

  ## (b) 이동창 강우 사건 수
  evd <- as.integer(on & !is.na(dly$rain) & dly$rain >= rain_mm)
  cnt <- integer(n)
  for (j in seq_len(n)) cnt[j] <- sum(evd[max(1L, j - rain_win + 1L):j])
  ok_r <- cnt >= rain_n

  ok <- ok_t & ok_r
  if (!is.na(min_start)) ok <- ok & dly$doy >= min_start
  if (!is.na(max_start)) ok <- ok & dly$doy <= max_start

  i <- which(ok)[1]
  D <- if (length(i) && !is.na(i)) dly$doy[i] else NA_integer_
  S <- if (is.na(D)) NA_integer_ else as.integer(D - lead)
  if (!raw) return(S)

  ## 구속 요인: 열시간 단독 충족일보다 D_inoc 이 늦으면 강우가 늦춘 것
  it <- which(ok_t & on)[1]; ir <- which(ok_r & on)[1]
  gd <- if (is.na(it)) NA_integer_ else dly$doy[it]
  list(D_inoc     = D,
       D_start    = S,
       lead       = lead,
       date       = if (is.na(D)) as.Date(NA) else dly$date[i],
       start_date = if (is.na(S)) as.Date(NA) else dly$date[i] - lead,
       limiting   = if (is.na(D)) NA_character_
                    else if (!is.na(gd) && D > gd) "rain" else "thermal",
       gdd_doy    = gd,
       rain_doy   = if (is.na(ir)) NA_integer_ else dly$doy[ir],
       accum_from = as.integer(from))
}


# 3. 살포 경보 (예측모형) ######################################################

#' 시간별 결과 + 정식일 -> 일별 살포 경보
#'
#' 경보일 = D_inoc 부터 pred_end 까지 중 일 최고 AIR > warn_thr 인 날.
#' 지연(lag)은 더하지 않는다. 경보는 감염 이전에 나와야 하므로 경험적 보정값을
#' 경보일에 더하면 보호 목적이 뒤집힌다 (§17.7).
#'
#' @param res          pepperAnthracnoseRisk4() 반환값
#' @param wth          원 시간별 기상 (일강우용)
#' @param planting_doy 정식일 DOY
#' @param ...          PA_V4 의 gdd_* / rain_* 덮어쓰기
#' @param col_rain     시간강우 컬럼명 (기본 "rn_60m")
#' @param warn_thr     경보 임계 (기본 3)
#' @param end          경보 구동 종료 "MM-DD" (기본 08-15)
#'
#' @return list(
#'   D_inoc, D_inoc_date, limiting,      # 구동 시작
#'   first_warning, first_warning_date,  # 첫 경보일 (없으면 NA)
#'   n_warnings, warning_doy,            # 경보 일수와 목록
#'   daily                               # doy, date, maxACCIR, in_window, warning
#' )
pa_predict <- function(res, wth, planting_doy = NA,
                       warn_thr = PA_V4$warn_thr,
                       end      = PA_V4$pred_end,
                       col_rain = PA_V4$col_rain,
                       ...) {
  dly <- pa_daily(res, wth, col_rain = col_rain)
  ri  <- pa_inoculum_ready(dly, planting_doy = planting_doy, ..., raw = TRUE)
  D   <- ri$D_start          # 보호 개시일 = D_inoc - lead

  yr   <- as.integer(format(dly$date[1], "%Y"))
  eday <- as.integer(format(as.Date(sprintf("%d-%s", yr, end)), "%j"))

  inw <- if (is.na(D)) rep(FALSE, nrow(dly)) else (dly$doy >= D & dly$doy <= eday)
  wrn <- inw & !is.na(dly$maxACCIR) & dly$maxACCIR > warn_thr
  wd  <- dly$doy[wrn]

  dly$in_window <- inw
  dly$warning   <- wrn

  list(D_start            = D,
       D_start_date       = ri$start_date,
       D_inoc             = ri$D_inoc,
       D_inoc_date        = ri$date,
       lead               = ri$lead,
       limiting           = ri$limiting,
       first_warning      = if (length(wd)) wd[1] else NA_integer_,
       first_warning_date = if (length(wd)) dly$date[wrn][1] else as.Date(NA),
       n_warnings         = length(wd),
       warning_doy        = wd,
       daily              = dly)
}

#' CSV 경로에서 바로 (열 이름은 PA_V2 기본값: data_dt_str, ta, hm, rn_60m)
pa_predict_from_csv <- function(path, planting_doy = NA, ...) {
  wth <- utils::read.csv(path, stringsAsFactors = FALSE,
                         colClasses = c(data_dt_str = "character"))
  pa_predict(pepperAnthracnoseRisk4(wth), wth, planting_doy = planting_doy, ...)
}


# 4. 기상위험도 (취약성평가) ###################################################
# v3.0 과 완전히 동일하다. 고정 기간 7/1~8/15 를 쓰며 D_inoc 을 쓰지 않는다.
# 2025·2026 설문자료의 '새노출값'이 이 값이므로 정의를 바꾸지 않는다.
#
#   pa_weather_risk(res)            AIRs  (주 산출물, 무차원)
#   pa_weather_risk(res, raw=TRUE)  $AIRs $hours $days $period $ir_thr
#   pa_minmax01(AIRs)               0~1 (min-max, lo=0 hi=44.56)
#   pa_exposure3(res)               위 두 줄을 합친 편의 함수
#
# 아래는 이름만 v4 로 맞춘 별칭이다.
pa_weather_risk4 <- function(res, ...) pa_weather_risk(res, ...)
pa_exposure4     <- function(res, ...) pa_exposure3(res, ...)


# 5. 사용 예 ###################################################################
# source("pepperAnthracnoseRisk_v4.R")     # v1~v3 자동 로드
#
# ## (1) 살포 의사결정
# w <- read.csv("hourly_Y26O001.csv")
# p <- pa_predict(pepperAnthracnoseRisk4(w), w, planting_doy = 117)   # 4/27 정식
# p$D_inoc            #> 182   (7/1)
# p$limiting          #> "rain"
# p$first_warning     #> 190   (7/9)
# p$n_warnings        #> 2
# p$warning_doy       #> 190 191
# subset(p$daily, warning)[, c("date", "maxACCIR")]
#
# ## 정식일을 모를 때 (자료 첫날부터 누적 — 시작일이 이르게 나올 수 있다)
# pa_predict(pepperAnthracnoseRisk4(w), w)
#
# ## 접종원 가용일만
# pa_inoculum_ready(pa_daily(pepperAnthracnoseRisk4(w), w), planting_doy = 117,
#                   raw = TRUE)
#
# ## (2) 기상위험도 — D_inoc 과 무관, 고정 7/1~8/15
# pa_weather_risk(pepperAnthracnoseRisk4(w))     #> AIRs
# pa_exposure3(pepperAnthracnoseRisk4(w))        #> 0~1
#
# ## 여러 지점 일괄 (정식일 표가 있을 때)
# # pl <- read.csv("planting.csv")               # ID, planting_doy
# # out <- do.call(rbind, lapply(seq_len(nrow(pl)), function(i) {
# #   p <- pa_predict_from_csv(file.path("csv26", paste0(pl$ID[i], ".csv")),
# #                            planting_doy = pl$planting_doy[i])
# #   data.frame(ID = pl$ID[i], D_inoc = p$D_inoc, limiting = p$limiting,
# #              first_warning = p$first_warning, n_warnings = p$n_warnings)
# # }))
#
# ## 주의 — 경보일에 지연을 더하지 말 것 (§17.7)
# ## 모형은 평균적으로 12일 이르지만, 경보는 감염 이전에 나와야 한다.
###############################################################################
