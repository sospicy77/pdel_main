# header ######################################################################
# 'pepperAnthracnoseRisk_v4.R'
#
# Title:  고추 탄저병 시간단위 감염위험 + 접종원 가용일 예측모형 (self-contained)
#
# Description:
#   Kang et al.(2010) / Ahn et al.(2008) 의 고추 탄저병 감염모형을 시간 단위로
#   구현하고, 정식일 이후 모형 구동 시작일(접종원 가용일 D_inoc)을 판정하는
#   게이팅 규칙을 더한 최종판.
#
#   ** 이 파일 하나로 모든 기능이 동작한다. ** v1.0~v3.0 의 코드를 그대로 포함하므로
#   pepperAnthracnoseRisk.R / _v2.R / _v3.R 을 같은 폴더에 두거나 source() 할
#   필요가 없다. (이전 판은 세 파일을 자동 source 했다.)
#
# 구성:
#   PART 1  v1.0  Wt, 시간별 IR / ACCIR / 경보            (엔진)
#   PART 2  v2.0  RH 기반 습윤 판정, 노출값(0~1)
#   PART 3  v3.0  기상위험도 AIRs (7/1~8/15)
#   PART 4  v4.0  일별 집계, 접종원 가용일 D_inoc, 살포 경보
#
# 두 산출물은 목적이 다르므로 섞지 않는다:
#   pa_predict()       살포 의사결정 — D_inoc 부터 8/15 까지, AIR > 3 경보
#   pa_weather_risk()  기상위험도(취약성평가) — 고정 7/1~8/15, D_inoc 을 쓰지 않음
#
# 설계 근거 (정립 문서 참조):
#   - 엽면습윤: RH >= 90% 또는 강우 > 0. RH 임계는 ±5% 에서 R2 가 절반으로
#     떨어지는 날카로운 최적점이다.
#   - 6시간 건조 초기화(Kang et al. 2010): 빼면 R2 0.946 -> 0.105 로 붕괴한다.
#   - Wt 는 선형식, 기온은 해당 시각 값, IR 분자는 0/1 — 모두 대안보다 우수했다.
#   - 감염위험 산출부의 강우 모듈: 네 계열을 시험했으나 효과가 없어 넣지 않는다.
#     강우는 접종원 가용일 판정에만 쓴다.
#
# Reference:
#   Kang, W.S., Yun, S.C. and Park, E.W. (2010) Plant Pathol. J. 26(1):17-24
#   Ahn, M.I., Kang, W.S., Park, E.W. and Yun, S.C. (2008) Plant Pathol. J. 24(1):46-51
#
# 의존: 없음 (base R only). 다른 파일 불필요.
#
# Script version: 4.0 (self-contained)
###############################################################################


###############################################################################
## PART 1 - v1.0 엔진 : Wt, 시간별 IR / ACCIR / 경보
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


###############################################################################
## PART 2 - v2.0 : RH 기반 습윤 판정과 노출값
###############################################################################


## 보정 상수 ------------------------------------------------------------------
PA_V2 <- list(
  rh_on          = 90,            # 엽면습윤 판정 상대습도 (%)
  rain_on        = 0,             # 엽면습윤 판정 강우 (mm, 초과)
  temp_range     = c(20, 33),     # 유효 기온범위 (degree C)
  dry_reset      = 6,             # 누적건조 초기화 (시간)
  start          = "05-10",       # 모형 구동 시작 (월-일)
  end            = "08-15",       # 모형 구동 종료 (월-일)
  exposure_thr   = 0.8,           # 노출시간 판정 ACCIR 임계
  link_scale     = 450.187,       # Weibull scale  (s)
  link_shape     = 9.710          # Weibull shape  (k)
)


# 1. 보정 설정으로 시간별 감염위험 산출 ########################################

#' @param wth        시간별 기상 data.frame
#' @param col_temp   기온 컬럼명 (기본 "ta")
#' @param col_rh     상대습도(%) 컬럼명 (기본 "hm")
#' @param col_rain   시간강우(mm) 컬럼명 (기본 "rn_60m")
#' @param col_datetime 일시 컬럼명 (기본 "data_dt_str", YYYYMMDDHHMM 형식 허용)
#' @param ...        v1.0 pepperAnthracnoseRisk() 인자로 그대로 전달 (설정 덮어쓰기)
#'
#' @return v1.0 과 동일한 시간별 결과 data.frame
pepperAnthracnoseRisk2 <- function(wth,
                                   col_temp     = "ta",
                                   col_rh       = "hm",
                                   col_rain     = "rn_60m",
                                   col_datetime = "data_dt_str",
                                   rh_on        = PA_V2$rh_on,
                                   rain_on      = PA_V2$rain_on,
                                   temp_range   = PA_V2$temp_range,
                                   dry_reset_hours = PA_V2$dry_reset,
                                   ...) {

  wth <- .pa_prep_datetime(wth, col_datetime)

  if (!col_temp %in% names(wth)) stop("기온 컬럼 '", col_temp, "' 이(가) 없습니다.")
  rh   <- if (col_rh   %in% names(wth)) suppressWarnings(as.numeric(wth[[col_rh]]))   else rep(NA_real_, nrow(wth))
  rain <- if (col_rain %in% names(wth)) suppressWarnings(as.numeric(wth[[col_rain]])) else rep(NA_real_, nrow(wth))
  if (all(is.na(rh)) && all(is.na(rain)))
    stop("상대습도 또는 강우 컬럼이 필요합니다.")

  # 엽면습윤: RH >= rh_on  또는  강우 > rain_on
  wth$wet <- as.integer((!is.na(rh) & rh >= rh_on) | (!is.na(rain) & rain > rain_on))

  pepperAnthracnoseRisk(
    wth,
    col_temp        = col_temp,
    col_wet         = "wet",
    col_rain        = col_rain,
    temp_range      = temp_range,
    dry_reset_hours = dry_reset_hours,
    ...
  )
}


# 2. 노출값 산출 ###############################################################

#' 시간별 결과 -> 생육기간 노출값(0~1)
#'
#' 노출지표 x = 구동기간 중 ACCIR > exposure_thr 인 시간 수
#' 노출값   y = 1 - exp( -(x / link_scale)^link_shape )
#'
#' @param res    pepperAnthracnoseRisk2() 반환값
#' @param start,end  구동기간 "MM-DD" (기본 05-10 ~ 08-15)
#' @param exposure_thr  노출시간 판정 ACCIR 임계 (기본 0.8)
#' @param link_scale,link_shape  Weibull 링크 모수
#' @param raw    TRUE 면 변환 전 노출시간 x 도 함께 반환
#'
#' @return raw=FALSE 면 노출값(스칼라), TRUE 면 list(exposure, hours, days, period)
pa_exposure <- function(res,
                        start         = PA_V2$start,
                        end           = PA_V2$end,
                        exposure_thr  = PA_V2$exposure_thr,
                        link_scale    = PA_V2$link_scale,
                        link_shape    = PA_V2$link_shape,
                        raw           = FALSE) {

  md  <- sprintf("%02d-%02d", res$mon, res$day)
  sel <- md >= start & md <= end
  if (!any(sel)) stop("구동기간에 해당하는 자료가 없습니다: ", start, " ~ ", end)

  x <- sum(res$ACCIR[sel] > exposure_thr, na.rm = TRUE)
  y <- 1 - exp(-(max(x, 0) / link_scale)^link_shape)

  if (!raw) return(y)
  list(exposure = y, hours = x,
       days = length(unique(paste(res$year[sel], md[sel]))),
       period = paste(start, end, sep = " ~ "))
}


#' 파일 1개 -> 노출값 (편의 함수)
#'
#' @param path  시간별 기상 CSV 경로 (data_dt_str, ta, hm, rn_60m)
pa_exposure_from_csv <- function(path, ..., raw = FALSE) {
  wth <- utils::read.csv(path, stringsAsFactors = FALSE,
                         colClasses = c(data_dt_str = "character"))
  pa_exposure(pepperAnthracnoseRisk2(wth, ...), raw = raw)
}


# 3. 내부 유틸 #################################################################

# YYYYMMDDHHMM 등 문자열 일시를 year/mon/day/hr 컬럼으로 변환
.pa_prep_datetime <- function(wth, col_datetime) {
  if (all(c("year", "mon", "day") %in% names(wth))) return(wth)
  if (is.null(col_datetime) || !col_datetime %in% names(wth))
    stop("일시 컬럼 '", col_datetime, "' 이(가) 없습니다.")

  s <- as.character(wth[[col_datetime]])
  s <- gsub("[^0-9]", "", s)
  if (!all(nchar(s) >= 8)) stop("일시 형식을 해석할 수 없습니다: ", s[1])

  wth$year <- as.integer(substr(s, 1, 4))
  wth$mon  <- as.integer(substr(s, 5, 6))
  wth$day  <- as.integer(substr(s, 7, 8))
  wth$hr   <- ifelse(nchar(s) >= 10, as.integer(substr(s, 9, 10)), 0L)
  wth
}


###############################################################################
## PART 3 - v3.0 : 기상위험도 AIRs
###############################################################################



## 설정 -----------------------------------------------------------------------
PA_V3 <- list(
  # 엔진 (v2.0 과 동일)
  rh_on      = 90,          # 엽면습윤 판정 상대습도 (%)
  rain_on    = 0,           # 엽면습윤 판정 강우 (mm, 초과)
  temp_range = c(20, 33),   # 유효 기온범위 (degree C)
  dry_reset  = 6,           # 누적건조 초기화 (시간)
  # 기상위험도
  start      = "07-01",     # 구동 시작 (월-일)
  end        = "08-15",     # 구동 종료 (월-일)
  ir_thr     = 0.45,        # 이 ACCIR 을 넘는 시각의 IR 만 합산 (0 으로 두지 말 것)
  # 0~1 정규화 (min-max)
  mm_lo      = 0,           # 하한. AIRs = 0 이 '감염위험 없음'이므로 0 으로 고정
  mm_hi      = 44.56,       # 상한. 2025+2026 265 지점-연도의 최댓값 44.5559 를 올림
  # 0~1 변환 (대안. 기존 노출값에 맞춘 Weibull 링크)
  link_scale = 31.459011,   # Weibull scale (s)
  link_shape = 7.900842     # Weibull shape (k)
)


# 1. 시간별 감염위험 ###########################################################

#' 시간별 기상 -> 시간별 감염위험 (v2.0 엔진)
#'
#' @param wth  시간별 기상 data.frame (data_dt_str, ta, hm, rn_60m)
#' @param ...  pepperAnthracnoseRisk2() 인자로 전달 (설정 덮어쓰기)
#' @return v1.0 과 동일한 시간별 결과 data.frame (IR, ACCIR, ACCDRH, ... 포함)
pepperAnthracnoseRisk3 <- function(wth,
                                   rh_on           = PA_V3$rh_on,
                                   rain_on         = PA_V3$rain_on,
                                   temp_range      = PA_V3$temp_range,
                                   dry_reset_hours = PA_V3$dry_reset,
                                   ...) {
  pepperAnthracnoseRisk2(wth,
                         rh_on           = rh_on,
                         rain_on         = rain_on,
                         temp_range      = temp_range,
                         dry_reset_hours = dry_reset_hours,
                         ...)
}


# 2. 기상위험도 AIRs ###########################################################

#' 시간별 결과 -> 생육기 기상위험도
#'
#'   AIRs = sum( IR(t) ),  구동기간 중 ACCIR(t) > ir_thr 인 시각만
#'
#' 무차원이며 값이 클수록 탄저병 감염에 유리한 기상조건을 뜻한다.
#' 척도 변환은 하지 않는다.
#'
#' @param res     pepperAnthracnoseRisk3() 반환값
#' @param start,end  구동기간 "MM-DD" (기본 07-01 ~ 08-15)
#' @param ir_thr  IR 합산 대상 ACCIR 임계 (기본 0.45). 0 이면 6시간 건조
#'                초기화가 무력화되므로 0 으로 두지 않는다.
#' @param raw     TRUE 면 해당 시간 수 등 중간값도 함께 반환
#'
#' @return raw=FALSE 면 AIRs(스칼라),
#'         TRUE 면 list(AIRs, hours, days, period, ir_thr)
pa_weather_risk <- function(res,
                            start  = PA_V3$start,
                            end    = PA_V3$end,
                            ir_thr = PA_V3$ir_thr,
                            raw    = FALSE) {

  if (!all(c("mon", "day", "IR", "ACCIR") %in% names(res)))
    stop("pepperAnthracnoseRisk3() 의 반환값이 아닙니다.")
  if (!is.finite(ir_thr) || ir_thr <= 0)
    stop("ir_thr 은 0 보다 커야 합니다. 0 이면 6시간 건조 초기화가 무력화됩니다.")

  md  <- sprintf("%02d-%02d", res$mon, res$day)
  sel <- md >= start & md <= end
  if (!any(sel)) stop("구동기간에 해당하는 자료가 없습니다: ", start, " ~ ", end)

  hit  <- sel & !is.na(res$ACCIR) & res$ACCIR > ir_thr
  AIRs <- sum(res$IR[hit], na.rm = TRUE)

  if (!raw) return(AIRs)
  list(AIRs   = AIRs,
       hours  = sum(hit),
       days   = length(unique(paste(res$year[sel], md[sel]))),
       period = paste(start, end, sep = " ~ "),
       ir_thr = ir_thr)
}


#' 파일 1개 -> 기상위험도 (편의 함수)
#'
#' @param path  시간별 기상 CSV 경로 (data_dt_str, ta, hm, rn_60m)
pa_weather_risk_from_csv <- function(path, ..., raw = FALSE) {
  wth <- utils::read.csv(path, stringsAsFactors = FALSE,
                         colClasses = c(data_dt_str = "character"))
  pa_weather_risk(pepperAnthracnoseRisk3(wth, ...), raw = raw)
}


# 3. 0~1 정규화 (min-max) ######################################################
# AIRs 를 0~1 로 나타내야 할 때 쓴다. 선형 단조변환이므로 순위·상관·회귀 결과는
# AIRs 를 그대로 쓸 때와 동일하고, 적합한 모수가 없으므로 별도 정당화가 필요없다.
#
# 하한을 관측 최솟값이 아니라 0 으로 고정하는 이유:
#   (1) AIRs = 0 은 '감염위험이 전혀 누적되지 않음'이라는 실질적 의미를 갖는다.
#       관측 최솟값을 빼면 그 기준점이 사라진다.
#   (2) 관측 최솟값은 불안정하다. 265 지점-연도의 최솟값은 1.64 인데, 그 지점
#       하나를 빼면 3.33 으로 2 배 움직인다.
# 상한 44.56 은 2025+2026 의 최댓값 44.5559 를 올린 값이다. 다른 연도·지역에
# 적용할 때는 같은 상한을 쓰거나(연도 간 비교 가능), 새로 정하고 명시한다.
# 고전적인 min-max 는 pa_minmax01(x, lo = min(x), hi = max(x)) 로 쓴다.

#' AIRs -> 0~1 (min-max 정규화)
#'
#' @param AIRs  pa_weather_risk() 값 (벡터 가능)
#' @param lo,hi 정규화 하한·상한 (기본 0, 44.56)
#' @param clip  TRUE 면 결과를 0~1 로 자른다 (상한 밖 자료가 들어온 경우)
pa_minmax01 <- function(AIRs, lo = PA_V3$mm_lo, hi = PA_V3$mm_hi, clip = TRUE) {
  if (!is.finite(lo) || !is.finite(hi) || hi <= lo)
    stop("lo < hi 인 유한한 값이어야 합니다.")
  y <- (AIRs - lo) / (hi - lo)
  if (clip) y <- pmin(pmax(y, 0), 1)
  y
}

#' 시간별 결과 -> 0~1 정규화값 (pa_weather_risk() + pa_minmax01())
pa_exposure3 <- function(res, ..., lo = PA_V3$mm_lo, hi = PA_V3$mm_hi, raw = FALSE) {
  r <- pa_weather_risk(res, ..., raw = TRUE)
  y <- pa_minmax01(r$AIRs, lo = lo, hi = hi)
  if (!raw) return(y)
  c(list(exposure = y), r)
}

pa_exposure3_from_csv <- function(path, ..., raw = FALSE) {
  wth <- utils::read.csv(path, stringsAsFactors = FALSE,
                         colClasses = c(data_dt_str = "character"))
  pa_exposure3(pepperAnthracnoseRisk3(wth, ...), raw = raw)
}


# 3b. (참고) Weibull 링크 ######################################################
# §14 에서 기존 노출값에 맞춰 최소제곱 추정한 포화함수(통합 R2 0.866,
# 5-fold CV R2 0.862). 기존 노출값의 분포를 재현해야 할 때만 쓴다. 모수가
# 자료에 적합된 값이므로 논문에서 지표 정의로 쓰기에는 부적절하다(§15.2).

#' AIRs -> 0~1 (Weibull 형 포화함수)
pa_rescale01 <- function(AIRs,
                         link_scale = PA_V3$link_scale,
                         link_shape = PA_V3$link_shape) {
  1 - exp(-(pmax(AIRs, 0) / link_scale)^link_shape)
}


###############################################################################
## PART 4 - v4.0 : 일별 집계, 접종원 가용일, 살포 경보
###############################################################################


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
# source("pepperAnthracnoseRisk_v4.R")     # 이 파일 하나면 된다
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
