# header ######################################################################
# 'pepperAnthracnoseRisk.R'
#
# Title:  고추 탄저병(Colletotrichum acutatum) 시간단위 감염위험 예측모형
#
# Description:
#   Kang et al.(2010) / Ahn et al.(2008) 의 고추 탄저병 감염모형을
#   시간(hourly) 단위로 구현한 standalone 함수.
#
#   기준 구현(reference)은 thermalAnthrRisk.R (Kim/Byeon/Jung, SNU) 이며,
#   구현체 간 불일치가 있는 항목은 모두 thermalAnthrRisk.R 의 선택을 따랐다.
#   단 thermalAnthrRisk.R 의 열시간(growing degree-day) 변환부는 제거하고,
#   시간별 기상자료 -> 시간별 감염위험도를 그대로 출력한다.
#
# Reference:
#   Kang, W.S., Yun, S.C. and Park, E.W. (2010)
#     Nonlinear Regression Analysis to Determine Infection Models of
#     Colletotrichum acutatum Causing Anthracnose of Chili Pepper Using
#     Logistic Equation. Plant Pathol. J. 26(1):17-24
#   Ahn, M.I., Kang, W.S., Park, E.W. and Yun, S.C. (2008)
#     Validation of an Anthracnose Forecaster to Schedule Fungicide Spraying
#     for Pepper. Plant Pathol. J. 24(1):46-51
#
# Dependencies: none (base R only)
#
# Input  : 시간별 기상자료 data.frame
# Output : 시간별 감염위험도 data.frame
#
# Script version: 1.0
###############################################################################


# 1. 요구 엽면습윤지속시간 Wt ##################################################

#' 목표 부착기 형성률에 요구되는 엽면습윤지속시간 (시간)
#'
#' @param temp   기온 (degree C)
#' @param model  "linear"    : Ahn et al.(2008) 운영식, Wt = 25.108 - 0.659*T
#'                             (= Kang et al. 2010 Eq.9 에 P = 10% 대입)
#'                             thermalAnthrRisk.R 이 사용하는 기준 모형
#'               "nonlinear" : Kang et al.(2010) Eq.11 로지스틱 감염모형
#' @param P      목표 부착기 형성률 (%). nonlinear 에서만 사용. 기본 10
#'
#' @return Wt (시간). 모형 정의역을 벗어나면 NA
pa_required_wetness <- function(temp, model = c("linear", "nonlinear"), P = 10) {

  model <- match.arg(model)

  if (model == "linear") {
    # Kang et al.(2010) Eq.9:  W = (13.3 + P)/0.928 - 0.659*T
    #   P = 10 -> W = 25.108 - 0.659*T
    # P = 10 일 때는 Ahn et al.(2008) 및 thermalAnthrRisk.R 이 쓰는 게재 상수
    # 25.108 을 그대로 사용한다. (13.3+10)/0.928 = 25.107759 로 2.4e-4 차이가 있어
    # 기준 구현과의 완전 일치를 위해 반올림된 공표값을 따른다.
    Wt <- if (isTRUE(all.equal(P, 10))) {
            25.108 - 0.659 * temp
          } else {
            (13.3 + P) / 0.928 - 0.659 * temp
          }

  } else {
    # Kang et al.(2010) Eq.10 / Eq.11
    #   A(T) : 점근값, 효소반응 평형모형(Equilibrium Model) 단순화형, Teq = 305.15 K
    #   B(T) = 37.08 / (T - 19.37)
    #   k(T) =  3.26 / (T - 19.13)      <- 역수 방향 주의
    #   Wt   = { B(T) - ln( A(T)/P - 1 ) } / k(T)
    TK <- temp + 273.15
    A  <- 73732765 * TK * exp(-6077.9 / TK) /
          (1 + exp(68466.2 * (1 / 305.15 - 1 / TK)))
    B  <- 37.08 / (temp - 19.37)
    k  <- 3.26  / (temp - 19.13)

    Wt <- suppressWarnings((B - log(A / P - 1)) / k)

    # 정의역: B 특이점 T > 19.37, k 양수 T > 19.13, log 인자 양수 A > P
    Wt[!is.finite(Wt) | temp <= 19.37 | A <= P] <- NA_real_
  }

  # Wt <= 0 은 물리적으로 무의미 (linear 모형은 T >= 38.1 degree C 에서 발생)
  Wt[is.finite(Wt) & Wt <= 0] <- NA_real_
  Wt
}


# 2. 본 모형 ###################################################################

#' 고추 탄저병 시간단위 감염위험 예측
#'
#' @param wth        시간별 기상 data.frame. 시간 오름차순 정렬·결측 시각 없음 가정
#' @param col_temp   기온 컬럼명 (degree C)
#' @param col_wet    엽면습윤 0/1 컬럼명. 있으면 최우선 사용
#' @param col_lwet   엽면습윤 센서값 컬럼명. col_wet 이 없을 때 사용
#' @param lwet_on    센서값이 이 값 **이상**이면 습윤으로 판정.
#'                   thermalAnthrRisk.R 기준값은 1 (수원 센서는 4 를 사용했음)
#' @param col_rh     상대습도(%) 컬럼명. wet/lwet 이 모두 없을 때 사용
#' @param col_rain   시간강우(mm) 컬럼명. 습윤 판정 보조 및 rain_reset_mm 에 사용
#' @param rh_on      RH 기반 습윤 판정 임계 (%). Ahn et al.(2008) 기준 90
#' @param col_datetime POSIXct/문자 일시 컬럼명. 없으면 year/mon/day/hr 조합 탐색
#'
#' @param model      "linear"(기본, thermalAnthrRisk.R 기준) 또는 "nonlinear"
#' @param P          목표 부착기 형성률 (%). 기본 10
#' @param temp_mode  "hourly"  : 해당 시각 기온으로 Wt 계산
#'                               (thermalAnthrRisk.R / 운영 JS 구현체의 방식, 기본값)
#'                   "wet_mean": 현재 습윤기간 동안의 평균기온으로 Wt 계산
#'                               (Kang et al. 2010 원문 서술)
#'
#' @param dry_reset_hours 누적건조시간이 이 값 이상이면 AIR 을 0 으로 초기화. 기본 6
#' @param rain_reset_mm   시간강우가 이 값 이상이면 AIR 을 0 으로 초기화.
#'                        NA (기본) 이면 미적용 -> thermalAnthrRisk.R 과 동일 거동.
#'                        Kang et al.(2010) Eq.7 을 완전히 적용하려면 4 를 지정
#' @param air_threshold   방제 경보 임계 누적감염위험도. 기본 3 (Ahn et al. 2008)
#' @param temp_range      c(min, max) 유효 기온범위. 범위 밖은 IR = 0.
#'                        NULL (기본) 이면 미적용 -> thermalAnthrRisk.R 과 동일 거동.
#'                        실험 설계범위를 따르려면 c(20, 33) 을 지정
#'
#' @return data.frame
#'   datetime, year, mon, day, hr : 시각
#'   temp, wet                    : 입력 요약
#'   BW                           : 요구 엽면습윤지속시간 Wt (시간)
#'   IR                           : 시간별 감염위험도          (Eq.6)
#'   ACCDRH                       : 누적 건조시간 (시간)
#'   ACCIR                        : 누적 감염위험도            (Eq.7)
#'   dailyMaxACCIR                : 해당 일자의 ACCIR 최대값
#'   warning                      : ACCIR > air_threshold 여부
#'   outOfRange                   : Wt 가 정의되지 않은 시각 여부
pepperAnthracnoseRisk <- function(
    wth,
    col_temp        = "temp",
    col_wet         = "wet",
    col_lwet        = "lwet",
    lwet_on         = 1,
    col_rh          = "rh",
    col_rain        = "rain",
    rh_on           = 90,
    col_datetime    = NULL,
    model           = c("linear", "nonlinear"),
    P               = 10,
    temp_mode       = c("hourly", "wet_mean"),
    dry_reset_hours = 6,
    rain_reset_mm   = NA_real_,
    air_threshold   = 3,
    temp_range      = NULL
) {

  model     <- match.arg(model)
  temp_mode <- match.arg(temp_mode)
  stopifnot(is.data.frame(wth), nrow(wth) > 0)

  ## 2.1 기온 --------------------------------------------------------------
  if (!col_temp %in% names(wth))
    stop("기온 컬럼 '", col_temp, "' 을(를) 찾을 수 없습니다.")
  temp <- as.numeric(wth[[col_temp]])
  if (anyNA(temp))
    warning("기온에 결측이 있습니다. 해당 시각의 IR 은 0 으로 처리됩니다.")

  ## 2.2 시각 --------------------------------------------------------------
  tm <- .pa_resolve_time(wth, col_datetime)

  ## 2.3 엽면습윤 판정 -----------------------------------------------------
  # 우선순위: wet(0/1) > lwet(센서) > rain/rh
  # thermalAnthrRisk.R 과 동일한 탐색 순서
  if (col_wet %in% names(wth)) {
    wet    <- as.numeric(wth[[col_wet]])
    wet    <- ifelse(is.na(wet) | wet <= 0, 0, 1)
    wet_by <- "wet"

  } else if (col_lwet %in% names(wth)) {
    lw     <- suppressWarnings(as.numeric(wth[[col_lwet]]))
    wet    <- ifelse(!is.na(lw) & lw >= lwet_on, 1, 0)
    wet_by <- sprintf("lwet >= %s", lwet_on)

  } else if (col_rh %in% names(wth) || col_rain %in% names(wth)) {
    # Ahn et al.(2008): 강우 > 0.1 mm 또는 RH > 90% 이면 습윤
    rh_v   <- if (col_rh   %in% names(wth)) suppressWarnings(as.numeric(wth[[col_rh]]))   else rep(NA_real_, nrow(wth))
    rn_v   <- if (col_rain %in% names(wth)) suppressWarnings(as.numeric(wth[[col_rain]])) else rep(NA_real_, nrow(wth))
    wet    <- ifelse((!is.na(rh_v) & rh_v >= rh_on) | (!is.na(rn_v) & rn_v > 0.1), 1, 0)
    wet_by <- sprintf("rh >= %s | rain > 0.1", rh_on)

  } else {
    stop("엽면습윤을 판정할 컬럼이 없습니다. ",
         "'", col_wet, "', '", col_lwet, "', '", col_rh, "'/'", col_rain,
         "' 중 하나가 필요합니다.")
  }

  ## 2.4 강우 (AIR 초기화용) ----------------------------------------------
  rain <- if (col_rain %in% names(wth)) suppressWarnings(as.numeric(wth[[col_rain]]))
          else rep(NA_real_, nrow(wth))

  if (!is.na(rain_reset_mm) && all(is.na(rain)))
    warning("rain_reset_mm 이 지정되었으나 강우 컬럼 '", col_rain,
            "' 이(가) 없어 강우 초기화 규칙은 적용되지 않습니다.")

  ## 2.5 시간 루프 ---------------------------------------------------------
  n      <- nrow(wth)
  BW     <- rep(NA_real_, n)
  IR     <- numeric(n)
  ACCDRH <- numeric(n)
  ACCIR  <- numeric(n)
  WETHRS <- numeric(n)   # 연속 습윤시간 (temp_mode = "wet_mean" 에서 사용)
  Tuse   <- rep(NA_real_, n)

  wet_sum <- 0   # 현재 습윤기간의 기온 합 (평균기온 계산용)

  for (i in seq_len(n)) {

    ## (a) 연속 습윤시간
    if (wet[i] > 0) {
      WETHRS[i] <- if (i == 1) 1 else WETHRS[i - 1] + 1
      wet_sum   <- if (WETHRS[i] == 1) temp[i] else wet_sum + temp[i]
    } else {
      WETHRS[i] <- 0
      wet_sum   <- 0
    }

    ## (b) Wt 산출에 쓸 기온
    Tuse[i] <- if (temp_mode == "hourly" || WETHRS[i] == 0) {
                 temp[i]
               } else {
                 wet_sum / WETHRS[i]
               }

    ## (c) 요구 엽면습윤지속시간
    BW[i] <- pa_required_wetness(Tuse[i], model = model, P = P)

    ## (d) 시간별 감염위험도 (Eq.6)
    #     thermalAnthrRisk.R: IR = wet / BW  (wet 은 0/1)
    #     -> AIR 은 1/Wt 의 시간 누적이 되며, 이는 Ahn et al.(2008) 의
    #        "accumulating the reciprocal of wetness period required" 서술과 일치
    in_range <- is.finite(BW[i]) &&
                (is.null(temp_range) ||
                 (!is.na(Tuse[i]) && Tuse[i] >= temp_range[1] && Tuse[i] <= temp_range[2]))

    IR[i] <- if (wet[i] > 0 && in_range) wet[i] / BW[i] else 0

    ## (e) 누적 건조시간
    ACCDRH[i] <- if (wet[i] > 0) 0 else (if (i == 1) 1 else ACCDRH[i - 1] + 1)

    ## (f) 누적 감염위험도 (Eq.7)
    reset <- (ACCDRH[i] >= dry_reset_hours) ||
             (!is.na(rain_reset_mm) && !is.na(rain[i]) && rain[i] >= rain_reset_mm)

    ACCIR[i] <- if (reset) 0 else (if (i == 1) IR[i] else ACCIR[i - 1] + IR[i])
  }

  ## 2.6 출력 --------------------------------------------------------------
  out <- data.frame(
    datetime   = tm$datetime,
    year       = tm$year,
    mon        = tm$mon,
    day        = tm$day,
    hr         = tm$hr,
    temp       = temp,
    wet        = wet,
    BW         = BW,
    IR         = IR,
    ACCDRH     = ACCDRH,
    ACCIR      = ACCIR,
    stringsAsFactors = FALSE
  )
  if (temp_mode == "wet_mean") out$wetTavg <- Tuse
  out$outOfRange <- wet > 0 & IR == 0

  # 일 최고 누적감염위험도 (PPT 명세의 DailymaxACCIR)
  key                <- paste(out$year, out$mon, out$day, sep = "-")
  out$dailyMaxACCIR  <- ave(out$ACCIR, key, FUN = max)
  out$warning        <- out$ACCIR > air_threshold

  attr(out, "settings") <- list(
    model = model, P = P, temp_mode = temp_mode, wetness_rule = wet_by,
    dry_reset_hours = dry_reset_hours, rain_reset_mm = rain_reset_mm,
    air_threshold = air_threshold, temp_range = temp_range
  )
  out
}


# 3. 일별 요약 #################################################################

#' 시간별 결과를 일별로 요약
#'
#' @param x  pepperAnthracnoseRisk() 의 반환값
#' @return   date, dailyMaxACCIR, dailySumIR, wetHours, warning 을 갖는 data.frame
summarize_daily_risk <- function(x) {
  key <- paste(x$year,
               formatC(x$mon, width = 2, flag = "0"),
               formatC(x$day, width = 2, flag = "0"), sep = "-")
  agg <- data.frame(
    date           = unique(key),
    dailyMaxACCIR  = tapply(x$ACCIR, key, max)[unique(key)],
    dailySumIR     = tapply(x$IR,    key, sum)[unique(key)],
    wetHours       = tapply(x$wet,   key, sum)[unique(key)],
    warning        = tapply(x$warning, key, any)[unique(key)],
    row.names      = NULL,
    stringsAsFactors = FALSE
  )
  agg
}


# 4. 내부 유틸 #################################################################

.pa_resolve_time <- function(wth, col_datetime) {

  nm <- names(wth)
  pick <- function(cands) { h <- cands[cands %in% nm]; if (length(h)) h[1] else NA_character_ }

  dt_col <- if (!is.null(col_datetime)) col_datetime
            else pick(c("datetime", "date_time", "tm", "DateTime"))

  if (!is.na(dt_col) && dt_col %in% nm) {
    dtt <- wth[[dt_col]]
    if (!inherits(dtt, "POSIXt")) dtt <- as.POSIXct(as.character(dtt), tz = "UTC")
    lt <- as.POSIXlt(dtt)
    return(list(datetime = dtt,
                year = lt$year + 1900, mon = lt$mon + 1, day = lt$mday, hr = lt$hour))
  }

  y_col <- pick(c("year", "yr"))
  m_col <- pick(c("mon", "month"))
  d_col <- pick(c("day", "mday"))
  h_col <- pick(c("hr", "hour", "time"))

  if (any(is.na(c(y_col, m_col, d_col))))
    stop("시각 정보를 찾을 수 없습니다. datetime 컬럼이나 year/mon/day(/hr) 컬럼이 필요합니다.")

  y <- as.integer(wth[[y_col]]); m <- as.integer(wth[[m_col]]); d <- as.integer(wth[[d_col]])
  h <- if (!is.na(h_col)) as.integer(wth[[h_col]]) else rep(NA_integer_, nrow(wth))

  dtt <- if (!is.na(h_col)) {
    as.POSIXct(sprintf("%04d-%02d-%02d %02d:00:00", y, m, d, h), tz = "UTC")
  } else {
    as.POSIXct(sprintf("%04d-%02d-%02d", y, m, d), tz = "UTC")
  }
  list(datetime = dtt, year = y, mon = m, day = d, hr = h)
}


# 5. 사용 예 ###################################################################
# source("pepperAnthracnoseRisk.R")
#
# hwth <- read.csv("Input/hourly_cheongyang_2025.csv")     # year, mon, day, hr, temp, lwet, rain ...
#
# ## (1) thermalAnthrRisk.R 과 동일한 기준 설정
# res <- pepperAnthracnoseRisk(hwth)
#
# ## (2) Kang et al.(2010) Eq.7 의 강우 초기화까지 적용
# res <- pepperAnthracnoseRisk(hwth, rain_reset_mm = 4)
#
# ## (3) 원논문 비선형 감염모형 + 습윤기간 평균기온 + 유효 온도범위 제한
# res <- pepperAnthracnoseRisk(hwth, model = "nonlinear",
#                              temp_mode = "wet_mean", temp_range = c(20, 33))
#
# head(res)
# summarize_daily_risk(res)
# subset(res, warning)$datetime            # 방제 경보 시각
###############################################################################
