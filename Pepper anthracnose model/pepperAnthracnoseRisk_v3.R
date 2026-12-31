# header ######################################################################
# 'pepperAnthracnoseRisk_v3.R'
#
# Title:  고추 탄저병 시간단위 감염위험 모형 — 기상위험도 산출판 (v3.0)
#
# Description:
#   기상이 고추 탄저병 발생에 미치는 영향을 지점별 단일 값(기상위험도)으로
#   나타내기 위한 버전. 감염위험 계산 엔진은 v2.0 과 완전히 동일하며,
#   바뀐 것은 생육기 지표 산출부뿐이다.
#
#   [엔진 : v2.0 과 동일]
#     wet   = (RH >= 90%) 또는 (강우 > 0 mm)        -- Ahn et al.(2008)
#     Wt    = 25.108 - 0.659 * T  (해당 시각 기온)  -- Ahn et al.(2008)
#     IR    = wet / Wt,  단 T 가 20~33 C 밖이면 0   -- 본 연구 추가
#     ACCIR = 누적, 연속건조 6h 면 0 으로 초기화    -- Kang et al.(2010) Eq.7
#             (자정 초기화 없음, 247h 상한 없음, 강우 4mm 초기화 없음)
#
#   [기상위험도 : v3.0]
#     구동기간  7/1 ~ 8/15   (국내 고추 탄저병 발생기)
#     지표      AIRs = sum( IR(t) ),  단 ACCIR(t) > 0.45 인 시각만
#     척도변환  없음. AIRs 를 그대로 쓴다.
#
#   v2.0 은 5/10~8/15 의 'ACCIR > 0.8 인 시간 수'를 Weibull 함수로 0~1 로
#   변환해 노출값을 만들었다. 그 변환은 기존 노출값에 맞춰 추정한 것이어서
#   논문에서 지표 자체로 제시하기에 부적절하고, 단조변환이라 순위/회귀 결과를
#   바꾸지도 않는다. 따라서 v3.0 은 변환 전 값을 지표로 삼는다.
#   (0~1 변환이 필요하면 pa_rescale01() 참조. 기본 산출물이 아니다.)
#
# 임계 0.45 를 두는 이유:
#   임계 없이 IR 을 전부 더하면 '6시간 건조 초기화'가 계산에서 완전히 무력화된다.
#   초기화는 누적값 ACCIR 만 0 으로 되돌릴 뿐 개별 IR 값을 지우지 않으므로,
#   전체 합은 초기화 유무와 정확히 같다(265행 전수 대조 max|차이| = 0.000e+00).
#   임계값 자체의 선택에는 둔감하다 — 임계 0.4~0.6 으로 산출한 지표들 사이의
#   순위상관 rho >= 0.996, 0.3~0.7 에서도 rho >= 0.979.
#
# 검증 (2025년 124 + 2026년 141 = 265 지점-연도):
#   기존 노출값과의 순위상관  통합 0.9527 (2025 0.9432 / 2026 0.9604)
#   AIRs 범위 1.6 ~ 44.6 (무차원), 중앙값 2025년 29.2 / 2026년 27.0
#
# 인용:
#   주 인용은 Ahn, M.I., Kang, W.S., Park, E.W. and Yun, S.C. (2008)
#     Validation of an Anthracnose Forecaster to Schedule Fungicide Spraying
#     for Pepper. Plant Pathol. J. 24(1):46-51.
#     -> Wt 식, 1/Wt 의 시간별 누적, RH/강우 기반 엽면습윤 판정이 모두 여기 있다.
#   6시간 건조 초기화와 감염모형의 유도는
#     Kang, W.S., Yun, S.C. and Park, E.W. (2010) Plant Pathol. J. 26(1):17-24.
#     -> 단 이 논문은 선형식이 비선형보다 열등하다고 결론하므로, 선형식을 쓰는
#        본 구현의 주 인용으로는 적절하지 않다.
#
# 원 예찰모형에 있으나 적용하지 않은 것:
#   - 강우 4 mm/h 초기화 (Kang et al. 2010)  : 포자 유실 조건, 접종원 양을 다루지 않음
#   - 강우 종료 후 6h 습윤 연장 (Ahn et al. 2008) : 시간별 RH 로 직접 판정 가능
#   - 방제 경보 임계 AIR > 3 (Ahn et al. 2008)    : 본 지표는 방제시기 판정이 아님
#   - 기온은 습윤기간 평균이 아니라 해당 시각 값을 사용
#
# Dependencies: pepperAnthracnoseRisk.R, pepperAnthracnoseRisk_v2.R, base R only
#
# Script version: 3.0
###############################################################################


## v1.0 / v2.0 엔진 로드 ------------------------------------------------------
if (!exists("pepperAnthracnoseRisk2", mode = "function")) {
  .pa_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)),
                      error = function(e) getwd())
  for (.f in c("pepperAnthracnoseRisk.R", "pepperAnthracnoseRisk_v2.R")) {
    .p <- file.path(.pa_dir, .f)
    if (file.exists(.p)) source(.p) else
      stop(.f, " 을 먼저 source() 하십시오.")
  }
  rm(.pa_dir, .f, .p)
}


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
  # 0~1 변환 (선택 기능. 기본 산출물이 아님)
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


# 3. (선택) 0~1 척도 변환 ######################################################
# 기본 산출물이 아니다. 기존 '새노출값' 열을 재현하거나, 0~1 척도가 필요한
# 후속 분석에만 쓴다. 모수는 2025+2026 265 지점-연도의 기존 노출값에 맞춰
# 최소제곱 추정한 값이며(통합 R2 0.866, 5-fold CV R2 0.862), 단조변환이므로
# 순위·회귀 결과는 AIRs 를 쓸 때와 같다.

#' AIRs -> 0~1 (Weibull 형 포화함수)
pa_rescale01 <- function(AIRs,
                         link_scale = PA_V3$link_scale,
                         link_shape = PA_V3$link_shape) {
  1 - exp(-(pmax(AIRs, 0) / link_scale)^link_shape)
}

#' 시간별 결과 -> 0~1 변환값 (pa_weather_risk() + pa_rescale01())
pa_exposure3 <- function(res, ..., raw = FALSE) {
  r <- pa_weather_risk(res, ..., raw = TRUE)
  y <- pa_rescale01(r$AIRs)
  if (!raw) return(y)
  c(list(exposure = y), r)
}

pa_exposure3_from_csv <- function(path, ..., raw = FALSE) {
  wth <- utils::read.csv(path, stringsAsFactors = FALSE,
                         colClasses = c(data_dt_str = "character"))
  pa_exposure3(pepperAnthracnoseRisk3(wth, ...), raw = raw)
}


# 4. 사용 예 ###################################################################
# source("pepperAnthracnoseRisk.R")
# source("pepperAnthracnoseRisk_v2.R")
# source("pepperAnthracnoseRisk_v3.R")
#
# ## 지점 1개
# res <- pepperAnthracnoseRisk3(read.csv("hourly_Y26O001.csv"))
# pa_weather_risk(res)                 #> 15.42   (= AIRs)
# pa_weather_risk(res, raw = TRUE)     #> $AIRs $hours $days $period $ir_thr
#
# ## 여러 지점 일괄
# files <- list.files("csv26", pattern = "\\.csv$", full.names = TRUE)
# out <- data.frame(
#   ID   = sub("\\.csv$", "", basename(files)),
#   AIRs = sapply(files, pa_weather_risk_from_csv)
# )
#
# ## 임계 둔감성 확인
# sapply(c(0.3, 0.4, 0.45, 0.5, 0.6, 0.7),
#        function(t) pa_weather_risk(res, ir_thr = t))
#
# ## 시간별 경보(원 모형, Ahn et al. 2008 의 AIR > 3)도 그대로 사용 가능
# subset(res, warning)$datetime
###############################################################################
