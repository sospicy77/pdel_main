# =============================================================================
#  pepperAnthracnoseRisk_v3.R   --  고추탄저병 노출값 산출 (연도 통합 보정판)
#
#  v2.0 와의 차이는 "노출값 산출부" 뿐이며, 감염위험 계산 엔진은 v2.0 과 동일하다.
#    - 엔진 (v2 와 같음) : wet = (RH >= 90) | (rain > 0)
#                         Wt  = 25.108 - 0.659 * T   (Ahn et al. 2008 선형식)
#                         유효온도 20 ~ 33 C, 연속건조 6h 시 ACCIR 초기화
#    - 노출값 (v3 에서 변경)
#         구동기간 : 7/1 ~ 8/15            (v2: 5/10 ~ 8/15)
#         집계     : ACCIR > 0.45 인 시각의 시간별 IR 합   (v2: ACCIR > 0.8 인 시간 수)
#         링크     : y = 1 - exp( -(x / 31.459011)^7.900842 )
#
#  보정 자료 : 2025년 124개 지점 + 2026년 141개 지점 = 265행 (연도 통합 단일 링크)
#    통합 Spearman 0.9527 | 통합 R2 0.8662 | 5-fold CV R2 0.8619 (sd 0.0030)
#    연도별 R2 : 2025 0.8798 / 2026 0.8543
#    (참고) v2 특징에 통합 링크를 적용하면 R2 0.746 에 그친다.
#
#  의존성 없음 (base R). pepperAnthracnoseRisk.R / _v2.R 를 함께 둔다.
# =============================================================================

if (!exists("pepperAnthracnoseRisk2")) {
  .d <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) ".")
  source(file.path(.d, "pepperAnthracnoseRisk.R"))
  source(file.path(.d, "pepperAnthracnoseRisk_v2.R"))
}

PA_V3 <- list(
  rh_on       = 90,          # 엽면습윤 RH 임계 (%)
  rain_on     = 0,           # 엽면습윤 강우 임계 (mm/h, 초과)
  temp_range  = c(20, 33),   # 유효 온도범위 (C)
  dry_reset   = 6,           # 연속 건조 초기화 (h)
  start       = "07-01",     # 구동 시작 (월-일)
  end         = "08-15",     # 구동 종료 (월-일)
  ir_thr      = 0.45,        # 이 ACCIR 을 넘는 시각의 IR 만 합산
  link_scale  = 31.459011,   # Weibull 척도모수 s
  link_shape  = 7.900842     # Weibull 형상모수 k
)

## 감염위험 시계열 -- v2 엔진 그대로 ------------------------------------------
pepperAnthracnoseRisk3 <- function(wth, ...) pepperAnthracnoseRisk2(wth, ...)

## 노출값 ---------------------------------------------------------------------
##  res   : pepperAnthracnoseRisk3() 의 반환 데이터프레임
##  raw   : TRUE 면 list(exposure, ir_sum, hours, days, period) 반환
pa_exposure3 <- function(res,
                         start      = PA_V3$start,
                         end        = PA_V3$end,
                         ir_thr     = PA_V3$ir_thr,
                         link_scale = PA_V3$link_scale,
                         link_shape = PA_V3$link_shape,
                         raw        = FALSE) {
  if (is.null(res$datetime) || all(is.na(res$datetime)))
    stop("datetime 이 필요합니다. col_datetime 을 지정해 모형을 구동하십시오.")
  md  <- format(res$datetime, "%m-%d")
  sel <- !is.na(md) & md >= start & md <= end
  if (!any(sel)) stop("구동기간에 해당하는 자료가 없습니다: ", start, " ~ ", end)

  ac <- res$ACCIR[sel]
  ir <- res$IR[sel]
  hit <- !is.na(ac) & ac > ir_thr
  x <- sum(ir[hit], na.rm = TRUE)
  y <- 1 - exp(-(max(x, 0) / link_scale)^link_shape)

  if (!raw) return(y)
  list(exposure = y,
       ir_sum   = x,
       hours    = sum(hit),
       days     = length(unique(format(res$datetime[sel], "%Y-%m-%d"))),
       period   = paste(start, "~", end))
}

## CSV 한 지점 바로 처리 -------------------------------------------------------
pa_exposure3_from_csv <- function(path,
                                  col_temp     = "ta",
                                  col_rh       = "hm",
                                  col_rain     = "rn_60m",
                                  col_datetime = "data_dt_str",
                                  raw          = FALSE, ...) {
  wth <- utils::read.csv(path, stringsAsFactors = FALSE)
  res <- pepperAnthracnoseRisk3(wth, col_temp = col_temp, col_rh = col_rh,
                                col_rain = col_rain, col_datetime = col_datetime, ...)
  pa_exposure3(res, raw = raw)
}
