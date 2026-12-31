# header ######################################################################
# 'pepperAnthracnoseRisk_v2.R'
#
# Title:  고추 탄저병 시간단위 감염위험 예측모형 — 노출값 보정판 (v2.0)
#
# Description:
#   v1.0(pepperAnthracnoseRisk.R, thermalAnthrRisk.R 기준 구현)을 그대로 두고,
#   2025년 124개 지점의 관측 노출값(pepperanthracnoseIR.xlsx)에 맞춰
#   보정한 설정과 노출값 산출(aggregation + link) 기능을 추가한 버전.
#
#   v1.0 대비 변경점은 두 가지뿐이며, 모두 '설정'이고 모형 구조는 동일하다.
#     (1) 유효 온도범위 temp_range = c(20, 33) 을 기본값으로 적용
#         -> Kang et al.(2010) 실험 설계범위. 보정에서 가장 큰 기여를 한 항목
#     (2) 엽면습윤 판정을 RH >= 90% 또는 강우 > 0 mm 로 명시
#         -> Ahn et al.(2008) 기준. v1.0 의 강우 기준 0.1 mm 보다 적합도가 높음
#   그 밖의 Wt 산출식(선형), 6시간 건조 초기화, 자정 미초기화, 247h 상한 없음은
#   v1.0 = thermalAnthrRisk.R 과 동일하다.
#
#   노출값(exposure)은 생육기간 동안 '누적감염위험도가 일정 수준을 넘은 시간 수'를
#   세고, 이를 Weibull 형 포화함수로 0~1 로 변환하여 산출한다.
#
# Calibration (2025, 124 지점, 5/10 ~ 8/15):
#   Spearman rho = 0.9693 | R2 = 0.9463 | RMSE = 0.0866
#   5-fold CV R2 = 0.9437 (seed 5회 표준편차 0.0009)
#   |오차| < 0.05 : 74/124 지점,  < 0.10 : 101/124 지점
#
# Dependencies: pepperAnthracnoseRisk.R (같은 폴더), base R only
#
# Script version: 2.0
###############################################################################


## v1.0 엔진 로드 -------------------------------------------------------------
if (!exists("pepperAnthracnoseRisk", mode = "function")) {
  .pa_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)),
                      error = function(e) getwd())
  .pa_f <- file.path(.pa_dir, "pepperAnthracnoseRisk.R")
  if (file.exists(.pa_f)) source(.pa_f) else
    stop("pepperAnthracnoseRisk.R 을 먼저 source() 하십시오.")
  rm(.pa_dir, .pa_f)
}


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


# 4. 사용 예 ###################################################################
# source("pepperAnthracnoseRisk.R")
# source("pepperAnthracnoseRisk_v2.R")
#
# ## 지점 1개
# res <- pepperAnthracnoseRisk2(read.csv("hourly_Y25M004.csv"))
# pa_exposure(res, raw = TRUE)
# #> $exposure 0.5987  $hours 454  $days 98
#
# ## 여러 지점 일괄
# files <- list.files("csv", pattern = "\\.csv$", full.names = TRUE)
# out <- data.frame(
#   ID       = sub("\\.csv$", "", basename(files)),
#   exposure = sapply(files, function(f) pa_exposure_from_csv(f))
# )
#
# ## 시간별 경보(원 모형)도 그대로 사용 가능
# subset(res, warning)$datetime
###############################################################################
