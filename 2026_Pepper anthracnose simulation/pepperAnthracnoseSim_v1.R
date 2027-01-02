# header #######################################################################
# pepperAnthracnoseSim v1.0 — 고추탄저병 시뮬레이션 모형 (병진전곡선)
#
# 목적
#   pepperAnthracnoseRisk (v5) 가 내는 '감염위험'을 감염률(infection rate)로 바꾸고,
#   고추열매 표면적 growth module 과 결합하여 일별 병진전(disease progress) 을
#   시뮬레이션한다. 예측모형(pa_predict, 살포 의사결정)과는 산출물이 다르다.
#
#     예측모형 pa_predict()      : 언제 뿌릴 것인가 (경보일)
#     시뮬레이션 pas_simulate()  : 병이 얼마나 진전하는가 (병진전곡선, 8/15 피해도)
#
# 출처 — 본 스크립트는 새로 만든 식이 거의 없다. 살균제저항성모형의 모듈 이식이다.
#   (1) 감염위험 엔진        : pepperAnthracnoseRisk_v5.R 을 그대로 source 해서 쓴다
#                              (self-contained — v1.0~v3.0 코드 포함). ACCIR 과
#                              접종원 가용일 D_inoc 의 권위 있는 출처.
#                              BW = -0.659*T + 25.108, IR = wet/BW, 6시간 건조 초기화
#   (2) 열시간 변환 + rho    : Scripts/thermalAnthrRisk.R
#                              일 최고 ACCIR -> 도일(dd) 축 -> 로지스틱 relrho
#   (3) 열매 표면적 growth   : Scripts/odeModel_dev2.R 의 dAdt (로지스틱)
#                              Amax=1723.074, b=1074.385, r=0.0129 (per degree-day)
#   (4) 병 상태 전이 ODE     : Scripts/odeModel_dev2.R 의 H/L/I/D 구조
#                              tL, tI 는 getUserInput_dev.R 값
#
# 저항성모형에서 제거한 것 (시뮬레이션 모형에는 불필요)
#   - 살균제 동태 (getFungicideDynamics, v_conc, alpha, beta, halfLife)
#   - 저항성/감수성 균주 분리 (Ls/Is vs Lr/Ir, theta)  -> 단일 개체군 L/I 로 통합
#   - 인공접종 (F0, lambda, area_ai, t_ai)             -> 자연 1차접종원 D_inoc 으로 대체
#
# 저항성모형에서 바꾼 것 (반드시 확인할 것)
#   (A) 시간 원점. 저항성모형은 기상자료 첫날을 t=0 으로 썼다. 시뮬레이션 모형은
#       정식일을 t=0 으로 한다. 열매 growth 가 정식일부터 시작해야 하기 때문이다.
#   (B) 도일(dd) 축 매핑 루프의 연산자 우선순위 버그를 고쳤다. §pas_rho 주석 참조.
#   (C) D_inoc 호출 시 lead = 0 을 명시한다. §pas_inoculum_ready 주석 참조.
#   (C) 엽면습윤 판정. thermalAnthrRisk 는 lwet 컬럼을 썼고, v4 는 RH>=90 또는 강우로
#       판정한다. v4 기준을 따른다.
#
# 캘리브레이션
#   설문조사 O계열의 "Y2 피해도_전체" (8/15 조사) 를 타깃으로 pas_calibrate() 사용.
#   적합 대상 모수는 기본 2개: baserho (최대 감염률), xi0 (1차접종원 크기).
#
# 의존: base R 만. (deSolve, dplyr 불필요 — 고정스텝 RK4 내장)
# v4 가 이미 source 되어 있으면 그 함수를 우선 사용하고, 없으면 내장 엔진을 쓴다.
###############################################################################


## 설정 ------------------------------------------------------------------------
PAS <- list(
  ## --- (1) 감염위험 엔진 : pepperAnthracnoseRisk v5 의 PA_V4 와 동일 -----------
  rh_on      = 90,          # 엽면습윤 판정 상대습도 (%)
  rain_on    = 0,           # 엽면습윤 판정 강우 (mm, 초과)
  temp_range = c(20, 33),   # 유효 기온범위 (C)
  dry_reset  = 6,           # 누적건조 초기화 (시간)

  ## --- (2) 열시간 변환 : thermalAnthrRisk.R 와 동일 ---------------------------
  dd_base    = 11.1,        # 도일 기준온도 (C). 저항성모형 전체가 이 값을 쓴다
  dwnthshd   = 1.0,         # relrho 하한 (ACCIR 이 이하이면 rho = 0)
  uprthshd   = 2.5,         # 로지스틱 변곡점 (= m_rho)
  k_rho      = 1.2,         # 로지스틱 기울기
  rho_form   = "logistic",  # ACCIR -> rho 사상. "logistic" | "power" (§pas_rho_map)
  rho_p      = 1,           # "power" 의 지수.                 ## 캘리브레이션 대상 5
  baserho    = 0.21,        # 최대 감염률 (1/도일).            ## 캘리브레이션 대상 1

  ## --- (3) 열매 표면적 growth : odeModel_dev2.R 의 dAdt -----------------------
  Amax       = 1723.074,    # 최대 열매 표면적 (cm^2/주)
  A_b        = 1074.385,    # 로지스틱 형상모수. A(0) = Amax/(1+b) = 1.60 cm^2
  A_r        = 0.0129,      # 로지스틱 증가율 (1/도일)

  ## --- (4) 병 상태 전이 : getUserInput_dev.R 값 -------------------------------
  tL         = 14 * 8.17,   # 잠복기 길이 (도일). 25C 실험값
  tI         = 14 * 21,     # 전염기 길이 (도일). 25C 실험값

  ## --- 자연 1차접종원 (인공접종 F/area_ai 를 대체) ----------------------------
  xi0        = 0.05,        # D_inoc 이후 상시 공급되는 유효 전염원 면적 (cm^2)
                            #                                   ## 캘리브레이션 대상 2
  xi_decay   = 0.0078495,   # 1차접종원 감쇠율 (1/도일).        ## 캘리브레이션 대상 6
                            #   2026 O계열 22행 적합값 (FINDINGS.md §8).
                            #   반감 ln2/0.00785 = 88 도일 = 7월 기온에서 약 6일.
                            #   0 으로 두면 D_inoc 이후 1차접종원이 계절 내내 같은
                            #   양으로 공급된다는 뜻이 되는데, 그러면 D_inoc 이 이른
                            #   지점이 기상과 무관하게 유리해져 지점 간 순위가 무너진다.
                            #   이 모수를 넣은 것이 적합을 R2 -0.007 -> +0.178 로
                            #   바꾼 유일한 변경이다.
                            #   저항성모형의 lambda=0.7 에 해당하는 자리다.

  ## --- 감쇠 기작 (§.pas_deriv) -------------------------------------------------
  ## turn (과실 회전율) 은 v1.1 에서 제거했다. 병든 면적을 건전 면적으로
  ## 되돌려 병진전곡선을 감소시켰기 때문이다. .pas_deriv 의 주석 참고.
                            #   병든 과실이 낙과·수확되고 새 과실로 대체되는 속도.
                            #   0.01 이면 반감 약 69 도일 (7월 기온에서 약 5일).
  removal    = 0,           # 이환과 즉시제거 추가율 (1/도일). ## 캘리브레이션 대상 4
                            #   설문 '이환과_즉시제거' = 1 인 지점에만 더해진다.

  ## --- 접종원 가용일 D_inoc : PA_V4 와 동일 (v4 §19.2) ------------------------
  gdd_base   = 10,          # D_inoc 판정용 열시간 기준온도 (C). dd_base 와 다름에 주의
  gdd_req    = 560,         # 정식후 누적 열시간 임계 (C-day)
  rain_mm    = 10,          # 강우 사건 일강우 하한 (mm)
  rain_n     = 2,           # 필요한 강우 사건 수
  rain_win   = 14,          # 강우 사건 이동창 (일). 14 로 확정 — PA_V4 설정값 및
                            #   설명서 세 곳과 일치. v5 본문 주석만 21 을 주장하고
                            #   그 근거("21로 넓혀도 달라지지 않는다")는 이 자료에서
                            #   성립하지 않는다 (22행 중 10행 상이). FINDINGS.md §7

  ## --- 산출 -------------------------------------------------------------------
  obs_date   = "08-15",     # 병조사일 (Y2 피해도_전체 관측 시점)
  ## 병진전곡선으로 '무엇' 을 보고하는가. 기본은 누적이어야 한다.
  ##   "cum" : 누적 발병면적률 Cinf/(A+Aout). 단조증가 — 필드 병진전곡선.
  ##   "now" : 현재 발병면적률 (L+I+D)/A. 감쇠가 있으면 감소하므로 진단용.
  report     = "cum",
  link       = "s2i",       # severity -> incidence 변환. "s2i" | "identity"
                            #   "s2i"      severityToIncidence.R 의 공식 변환식
                            #   "identity" 변환 없이 severity 를 그대로 (진단용)
  sev_alpha  = 0.559,       # severityToIncidence.R 의 alpha
  sev_beta   = 0.109,       # severityToIncidence.R 의 beta
  dt         = 1.0,         # ODE 적분 스텝 (도일). 0.25~1.0 에서 결과가 소수 4째
                            #   자리까지 같음을 확인했다 (RK4).

  ## --- 컬럼명 (v4 PA_V2 기본값) ------------------------------------------------
  col_time   = "data_dt_str",
  col_temp   = "ta",
  col_rh     = "hm",
  col_rain   = "rn_60m"
)


# 0. 위험도 예측모형 자동 로드 #################################################
#
# pepperAnthracnoseRisk_v5.R 은 self-contained 다 (v1.0~v3.0 코드를 그대로 포함).
# 같은 폴더에 있으면 자동으로 source 해서 그 엔진을 쓴다. 이 파일이 ACCIR 과
# 접종원 가용일 D_inoc 의 권위 있는 출처이므로, 내장 구현보다 항상 우선한다.
#
# §이전 판과의 차이 — v4 는 단독 source 가 불가능했다 (v1~v3 를 자동 source 하도록
#   되어 있어 네 파일이 모두 필요했고, v4 파일만으로는 오류가 났다). 그래서 앞선
#   판의 시뮬레이션은 같은 규칙을 내장 구현으로 다시 쓰고 두 경로가 같은 값을
#   내는지 대조하는 방식을 썼다. v5 가 self-contained 가 되면서 그 우회가 필요
#   없어졌고, 이제 정식 엔진을 직접 호출한다. 내장 구현은 파일이 없을 때를 위한
#   대체 경로로만 남긴다 (pas_hourly 의 use_v4 = FALSE).
PAS_ENGINE_FILE <- NA_character_      # 실제로 읽은 위험도모형 파일 (없으면 NA)
local({
  if (exists("pepperAnthracnoseRisk4") && exists("pa_inoculum_ready")) {
    PAS_ENGINE_FILE <<- "(이미 로드되어 있던 엔진)"
    return(invisible())
  }
  d <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) ".")
  for (f in c("pepperAnthracnoseRisk_v5.R", "pepperAnthracnoseRisk_v4.R")) {
    pth <- file.path(d, f)
    if (file.exists(pth)) {
      source(pth, local = FALSE)
      PAS_ENGINE_FILE <<- f
      break
    }
  }
})


# 1. 시간별 감염위험 엔진 ######################################################

#' 시간별 기상 -> 시간별 ACCIR + 누적도일
#'
#' v4 의 pepperAnthracnoseRisk4() 가 환경에 있으면 그것을 쓰고(권장), 없으면
#' 동일 규칙을 내장 구현으로 계산한다. 어느 쪽이든 반환 컬럼은 같다.
#'
#' @return data.frame(datetime, temp, rain, wet, IR, ACCIR, dd)
pas_hourly <- function(wth,
                       rh_on      = PAS$rh_on,
                       rain_on    = PAS$rain_on,
                       temp_range = PAS$temp_range,
                       dry_reset  = PAS$dry_reset,
                       dd_base    = PAS$dd_base,
                       col_time   = PAS$col_time,
                       col_temp   = PAS$col_temp,
                       col_rh     = PAS$col_rh,
                       col_rain   = PAS$col_rain,
                       use_v4     = exists("pepperAnthracnoseRisk4")) {

  rain <- if (col_rain %in% names(wth)) suppressWarnings(as.numeric(wth[[col_rain]]))
          else rep(0, nrow(wth))
  rain[is.na(rain)] <- 0

  if (use_v4) {
    ## ---- v4 엔진 사용 (ACCIR 의 권위 있는 출처) ------------------------------
    res  <- pepperAnthracnoseRisk4(wth, rh_on = rh_on, rain_on = rain_on,
                                   temp_range = temp_range,
                                   dry_reset_hours = dry_reset)
    dtm  <- res$datetime
    temp <- as.numeric(res$temp)
    ir   <- if ("IR" %in% names(res)) as.numeric(res$IR) else NA_real_
    accir <- as.numeric(res$ACCIR)
    wet  <- if ("wet" %in% names(res)) as.numeric(res$wet) else NA_real_
  } else {
    ## ---- 내장 엔진 (thermalAnthrRisk.R 루프 + v4 습윤판정) -------------------
    if (!all(c(col_time, col_temp, col_rh) %in% names(wth)))
      stop("기상자료에 '", col_time, "', '", col_temp, "', '", col_rh, "' 컬럼이 필요합니다.")
    dtm  <- as.POSIXct(wth[[col_time]], format = "%Y%m%d%H%M", tz = "UTC")
    if (all(is.na(dtm)))
      dtm <- as.POSIXct(wth[[col_time]], tz = "UTC")
    if (all(is.na(dtm))) stop("'", col_time, "' 을 시각으로 해석하지 못했습니다.")
    temp <- suppressWarnings(as.numeric(wth[[col_temp]]))
    rh   <- suppressWarnings(as.numeric(wth[[col_rh]]))

    n   <- length(temp)
    wet <- as.numeric((!is.na(rh) & rh >= rh_on) | rain > rain_on)

    ## BW = -0.659*T + 25.108  (Ahn et al. 2008) ; IR = wet/BW
    BW <- -0.659 * temp + 25.108
    inrange <- !is.na(temp) & temp >= temp_range[1] & temp <= temp_range[2]
    ir <- ifelse(wet > 0 & inrange & !is.na(BW) & BW > 0, wet / BW, 0)
    ir[is.na(ir)] <- 0

    ## 누적건조 dry_reset 시간 연속 -> ACCIR 초기화
    accir <- numeric(n); drh <- numeric(n)
    for (i in seq_len(n)) {
      drh[i]   <- if (wet[i] > 0) 0 else (if (i == 1L) 1 else drh[i - 1L] + 1)
      accir[i] <- if (drh[i] >= dry_reset) 0
                  else if (i == 1L) ir[i] else accir[i - 1L] + ir[i]
    }
  }

  ## 누적도일용 시간별 도일 (thermalAnthrRisk.R 와 동일: (T - base)/24)
  dd <- ifelse(!is.na(temp) & temp >= dd_base, (temp - dd_base) / 24, 0)

  data.frame(datetime = dtm, temp = temp, rain = rain,
             wet = wet, IR = ir, ACCIR = accir, dd = dd,
             stringsAsFactors = FALSE)
}


#' 시간별 -> 일별 요약 (v4 pa_daily 와 같은 역할 + 일 도일)
pas_daily <- function(hr) {
  d  <- as.Date(hr$datetime)
  ud <- sort(unique(d))
  f  <- factor(d, ud)
  data.frame(
    date     = ud,
    doy      = as.integer(format(ud, "%j")),
    tmean    = as.numeric(tapply(hr$temp,  f, mean, na.rm = TRUE)),
    rain     = as.numeric(tapply(hr$rain,  f, sum,  na.rm = TRUE)),
    maxACCIR = as.numeric(tapply(hr$ACCIR, f, max,  na.rm = TRUE)),
    dd_day   = as.numeric(tapply(hr$dd,    f, sum,  na.rm = TRUE)),
    stringsAsFactors = FALSE
  )
}


#' 정식일이 기상자료 시작일보다 이를 때 앞 구간을 메운다
#'
#' 2026 자료의 시간기상은 5/1 (DOY 121) 부터인데 O계열 정식일은 117~131 이라
#' 일부 지점은 정식일이 기상자료보다 최대 4일 이르다. 열매 growth 의 원점은
#' 정식일이어야 하므로, 빠진 날을 앞에 붙여 원점을 정식일로 맞춘다.
#'
#'   tmean  = 기상자료 첫 n_ref 일의 평균기온       (도일 누적을 잇기 위해)
#'   dd_day = 그 평균기온으로 계산한 일 도일
#'   rain   = 0,  maxACCIR = 0                      (보수적: D_inoc 을 늦춘다)
#'
#' 메운 구간에는 감염이 일어나지 않는다. 이 시기 열매 표면적은 A(40도일) =
#' 2.7 cm^2 수준이라 병 발생에 실질적 영향이 없다.
pas_backfill <- function(dly, planting_doy, n_ref = 3, dd_base = PAS$dd_base) {
  if (is.na(planting_doy) || planting_doy >= dly$doy[1]) return(dly)
  miss <- dly$doy[1] - planting_doy
  tref <- mean(head(dly$tmean, n_ref), na.rm = TRUE)
  pre  <- data.frame(
    date     = dly$date[1] - rev(seq_len(miss)),
    doy      = planting_doy + seq_len(miss) - 1L,
    tmean    = tref,
    rain     = 0,
    maxACCIR = 0,
    dd_day   = max(tref - dd_base, 0),
    stringsAsFactors = FALSE)
  rbind(pre, dly)
}


# 2. 접종원 가용일 D_inoc ######################################################

#' 접종원 가용일 (v4 pa_inoculum_ready 와 동일 규칙)
#'
#' v4 가 환경에 있으면 그 함수를 호출한다. 없으면 같은 규칙을 내장 구현한다.
#'   (a) 정식일 이후 누적 열시간(기준 gdd_base) >= gdd_req
#'   (b) 최근 rain_win 일에 일강우 >= rain_mm 인 날이 rain_n 회 이상
#'
#' @return 충족 첫날의 DOY (정수). 미충족이면 NA.
pas_inoculum_ready <- function(dly, planting_doy = NA,
                               gdd_base = PAS$gdd_base,
                               gdd_req  = PAS$gdd_req,
                               rain_mm  = PAS$rain_mm,
                               rain_n   = PAS$rain_n,
                               rain_win = PAS$rain_win) {

  if (exists("pa_inoculum_ready"))
    ## §lead 는 반드시 0 으로 고정한다.
    ##   v5 의 pa_inoculum_ready(raw = FALSE) 는 D_inoc 이 아니라
    ##   D_start = D_inoc - lead 를 돌려준다. lead 는 보호살균제를 며칠 앞서
    ##   뿌릴지를 정하는 '살포 일정의 안전여유'이지 접종원이 실제로 준비되는
    ##   날이 아니다. 설명서도 lead = 7 을 운용상 선택지로 제시한다.
    ##   시뮬레이션은 실제 병 진전을 재현하므로 여기에 안전여유를 넣으면
    ##   유행이 실제보다 그만큼 일찍 시작해 버린다. PA_V4$lead 가 나중에
    ##   바뀌어도 영향을 받지 않도록 호출할 때마다 0 을 명시한다.
    return(pa_inoculum_ready(dly[, c("doy", "date", "tmean", "rain")],
                             planting_doy = planting_doy,
                             gdd_base = gdd_base, gdd_req = gdd_req,
                             rain_mm = rain_mm, rain_n = rain_n,
                             rain_win = rain_win, lead = 0))

  n    <- nrow(dly)
  from <- if (is.na(planting_doy)) dly$doy[1] else max(planting_doy, dly$doy[1])
  on   <- dly$doy >= from

  dd <- ifelse(on, pmax(dly$tmean - gdd_base, 0), 0); dd[is.na(dd)] <- 0
  ok_t <- cumsum(dd) >= gdd_req

  ev  <- as.integer(on & !is.na(dly$rain) & dly$rain >= rain_mm)
  cnt <- integer(n)
  for (j in seq_len(n)) cnt[j] <- sum(ev[max(1L, j - rain_win + 1L):j])
  ok_r <- cnt >= rain_n

  i <- which(ok_t & ok_r)[1]
  if (length(i) && !is.na(i)) dly$doy[i] else NA_integer_
}


# 3. 열시간 축 감염률 rho ######################################################

#' 일별 ACCIR -> 도일 축 rho (thermalAnthrRisk.R 이식)
#'
#' 정식일을 t = 0 으로 하여 정수 도일 격자 0..max 에 rho 를 채운다.
#'
#' relrho = baserho / (1 + exp(-k_rho*(ACCIR - uprthshd))),  ACCIR <= dwnthshd 이면 0
#'
#' §버그 수정 — thermalAnthrRisk.R 의 매핑 루프는
#'     floor(acdd[i-1]) + 1 : floor(acdd[i])
#'   인데 R 에서 ':' 가 '+' 보다 우선하므로 이는
#'     (prev + 1) : (prev + cur)
#'   로 평가되어 의도한 (prev+1):cur 범위가 아니다. 예: prev=10, cur=25 -> 11:35.
#'   여기서는 "누적도일이 j 에 처음 도달한 날" 을 직접 찾는 방식으로 고쳤다.
#'   => 저항성모형 결과도 이 버그의 영향을 받으므로 별도 확인이 필요하다.
#'
#' @param dly          pas_daily() 결과
#' @param planting_doy 정식일 DOY. 이 날부터 도일을 누적한다 (t=0).
#' @return list(rho = 길이 N+1 벡터(t=0..N), dd_of_day, n_dd, day_of_dd)
pas_rho <- function(dly, planting_doy = NA,
                    baserho  = PAS$baserho,
                    dwnthshd = PAS$dwnthshd,
                    uprthshd = PAS$uprthshd,
                    k_rho    = PAS$k_rho,
                    rho_form = PAS$rho_form,
                    rho_p    = PAS$rho_p) {

  from <- if (is.na(planting_doy)) dly$doy[1] else max(planting_doy, dly$doy[1])
  on   <- dly$doy >= from
  if (!any(on)) stop("정식일 이후 기상자료가 없습니다.")

  sub  <- dly[on, , drop = FALSE]
  acdd <- cumsum(ifelse(is.na(sub$dd_day), 0, sub$dd_day))   # 정식일부터 누적도일
  n_dd <- floor(max(acdd))
  if (n_dd < 1) stop("정식일 이후 누적도일이 1 미만입니다.")

  ## 정수 도일 j (1..n_dd) 가 속하는 달력일 = 누적도일이 j 에 처음 도달한 날
  j         <- seq_len(n_dd)
  day_of_dd <- findInterval(j, acdd, left.open = TRUE) + 1L
  day_of_dd[day_of_dd > nrow(sub)] <- nrow(sub)

  ## 일 최고 ACCIR -> rho
  accir_dd <- sub$maxACCIR[day_of_dd]
  accir_dd[is.na(accir_dd)] <- 0
  rho <- pas_rho_map(accir_dd, baserho = baserho, dwnthshd = dwnthshd,
                     uprthshd = uprthshd, k_rho = k_rho,
                     rho_form = rho_form, rho_p = rho_p)

  list(rho       = c(0, rho),            # index 1 = t=0, index j+1 = t=j
       n_dd      = n_dd,
       acdd      = acdd,
       date      = sub$date,
       doy       = sub$doy,
       day_of_dd = day_of_dd,
       accir_dd  = accir_dd)
}


#' 일 최고 ACCIR -> 감염률 rho 의 사상(mapping)
#'
#' §왜 두 형태가 필요한가 — 포화가 peak 정보를 지운다
#'
#'   thermalAnthrRisk.R 의 로지스틱은 uprthshd(2.5) 를 변곡점으로 baserho 에서
#'   포화한다. 그 결과 ACCIR 4 이상은 사실상 구분되지 않는다.
#'
#'     ACCIR  3.6 -> 0.789*baserho     ACCIR  5.2 -> 0.962*baserho
#'     ACCIR  4.3 -> 0.897*baserho     ACCIR 10.96 -> 1.000*baserho
#'
#'   O계열 지점별 계절 최고 ACCIR 은 1.00~10.96 로 11배 차이가 나는데, 로지스틱을
#'   거치면 그 차이가 거의 사라진다. 그리고 O계열 22행에서 8/15 Y2 피해도_전체와
#'   가장 잘 맞는 기상 요약은 계절 적분 노출(rho_sum, r=+0.153)이 아니라
#'   계절 최고 ACCIR(accir_max, r=+0.270, Spearman +0.665) 이다.
#'   즉 자료는 "가장 위험했던 날이 얼마나 셌는가" 를 보라고 말하는데 현재 사상이
#'   그 정보를 버리고 있다.
#'
#' @param rho_form
#'   "logistic"  thermalAnthrRisk.R 와 동일. baserho 에서 포화.
#'                 rho = baserho / (1 + exp(-k_rho*(ACCIR - uprthshd))),
#'                 ACCIR <= dwnthshd 이면 0
#'   "power"     포화 없음. 큰 날이 지배한다.
#'                 e   = max(ACCIR - dwnthshd, 0) / (uprthshd - dwnthshd)
#'                 rho = baserho * e^rho_p
#'               이는 thermalAnthrRisk.R 이 계산해 놓고 쓰지 않는 effir 변수
#'                 effir = clamp(ACCIR - dwnthshd, 0, uprthshd - dwnthshd)
#'               에서 상한 clamp 를 없애고 지수를 붙인 것이다. rho_p = 1 이면
#'               effir 에 비례(선형), rho_p > 1 이면 볼록해서 peak 가 더 지배한다.
#'               e = 1 (ACCIR = uprthshd) 에서 rho = baserho 로 두 형태가 만난다.
#'
#' @param rho_p "power" 의 지수. 1 = 선형, >1 = peak 강조, <1 = 완만.
pas_rho_map <- function(accir,
                        baserho  = PAS$baserho,
                        dwnthshd = PAS$dwnthshd,
                        uprthshd = PAS$uprthshd,
                        k_rho    = PAS$k_rho,
                        rho_form = PAS$rho_form,
                        rho_p    = PAS$rho_p) {
  switch(rho_form,
         logistic = {
           v <- baserho / (1 + exp(-k_rho * (accir - uprthshd)))
           v[accir <= dwnthshd] <- 0
           v
         },
         power = {
           e <- pmax(accir - dwnthshd, 0) / (uprthshd - dwnthshd)
           baserho * e^rho_p
         },
         stop("rho_form 은 'logistic' 또는 'power' 여야 합니다."))
}


#' 달력일 -> 정식일 기준 도일 (dateToDegreeDay.R 의 역할)
pas_dd_of_date <- function(rh, target_date) {
  td <- as.Date(target_date)
  i  <- match(td, rh$date)
  if (is.na(i)) return(NA_integer_)
  as.integer(floor(rh$acdd[i]))
}

pas_dd_of_doy <- function(rh, doy) {
  i <- match(doy, rh$doy)
  if (is.na(i)) return(NA_integer_)
  as.integer(floor(rh$acdd[i]))
}


# 4. 열매 표면적 growth module #################################################

#' 고추열매 표면적 (odeModel_dev2.R 의 dAdt 이식, 원점 = 정식일)
#'
#'   A(t)     = Amax / (1 + b*exp(-r*t))
#'   dA/dt    = Amax*b*r*exp(-r*t) / (1 + b*exp(-r*t))^2
#'   A(0)     = Amax/(1+b) = 1723.074/1075.385 = 1.60 cm^2
#'   반수 도달 = ln(b)/r = ln(1074.385)/0.0129 = 540 도일
#'
#' @param t 도일 (정식일 = 0). 벡터 가능
pas_area     <- function(t, Amax = PAS$Amax, b = PAS$A_b, r = PAS$A_r)
  Amax / (1 + b * exp(-r * t))

pas_area_rate <- function(t, Amax = PAS$Amax, b = PAS$A_b, r = PAS$A_r)
  Amax * b * r * exp(-r * t) / (1 + b * exp(-r * t))^2


# 5. 병진전 시뮬레이션 #########################################################

#' ODE 우변 (odeModel_dev2.R 에서 살균제/저항성/인공접종 제거,
#'           1차접종원 + 이환과 제거 추가)
#'
#'   dA/dt = g(t)
#'   dH/dt = g(t) - inf
#'   dL/dt =        inf - L/tL
#'   dI/dt = L/tL - I/tI - rem*I
#'   dD/dt = I/tI        - rem*D
#'   dR/dt =               rem*(I + D)
#'
#'     inf   = rho(t)*(I + xi(t))*(H/A)
#'     xi(t) = xi0*exp(-xi_decay*(t - t_inoc)),  t >= t_inoc 이면. 아니면 0.
#'       저항성모형의 F = F0*exp(-lambda*(t-t_ai+1)) 와 같은 형태이며,
#'       xi_decay = 0 이면 D_inoc 이후 상시 공급되는 월동/토양 접종원을 뜻한다.
#'
#' §병든 면적은 흡수상태다 — v1.1 에서 바로잡은 구조
#'
#'   v1.0 에는 과실 회전율 turn 이 있어 병든 면적(L, I, D)을 건전 면적 H 로
#'   되돌렸다. 그 결과 병진전곡선이 정점을 찍고 내려갔다. 필드에서는 있을 수
#'   없는 모양이다 — 한 번 탄저병에 걸린 과실이 다시 건전해지지는 않는다.
#'   turn 을 없애고 H 로 돌아가는 경로를 모두 끊었다.
#'
#'   turn 이 풀려던 문제(전부-아니면-전무)는 자가촉매가 강할 때의 증상인데,
#'   적합된 모형은 baserho 가 탐색 하한에 붙은 사실상 단환 모형이라 애초에
#'   그 문제가 없다. 진단 기록은 FINDINGS.md §5 와 §11 에 있다.
#'
#'   rem   이환과 즉시제거율 (1/도일). 농가가 병반이 보이는 과실을 따내는
#'         것이므로 가시 병반인 I 와 D 에만 적용한다. 잠복기 L 은 눈에 보이지
#'         않으므로 제외한다. 설문의 '이환과_즉시제거' 가 1 인 지점에만.
#'         따낸 면적은 H 가 아니라 R 로 간다 — 포자는 더 내지 않지만 그 해에
#'         병든 과실이었다는 사실은 남으므로 누적 피해에는 계속 포함된다.
#'
#' §보존과 단조성
#'
#'   A = H + L + I + D + R 이 정확히 보존된다.
#'   누적 발병면적은 A - H 이고, 그 도함수는 정확히 inf >= 0 이므로
#'   누적 발병면적은 수학적으로 절대 감소하지 않는다. 보고값
#'   sev_cum = (A - H)/A 는 A 가 로지스틱으로 포화한 뒤에는 단조증가한다.
.pas_deriv <- function(t, y, p) {
  A <- y[1]; H <- y[2]; L <- y[3]; I <- y[4]; D <- y[5]; R <- y[6]
  idx <- min(length(p$rho), max(1L, floor(t) + 1L))
  rho <- p$rho[idx]
  xi  <- if (!is.na(p$t_inoc) && t >= p$t_inoc)
           p$xi0 * exp(-p$xi_decay * (t - p$t_inoc)) else 0
  g   <- pas_area_rate(t, p$Amax, p$A_b, p$A_r)
  ## 감염은 건전 면적에서만 일어난다. 전염원은 포자를 내는 I 와 1차접종원 xi.
  inf <- if (A > 0) rho * (I + xi) * (H / A) else 0
  inf <- max(0, min(inf, H / p$dt))      # H 를 음수로 만들지 않도록 제한

  ## §이환과 제거 — 병든 면적을 '전염원에서' 덜어낼 뿐, 건전 면적으로 되돌리지
  ## 않는다. 따낸 과실은 포자를 내지 않지만 그 해에 병든 과실이었다는 사실은
  ## 남는다. 그래서 R 로 옮겨 적고 누적 피해에는 계속 포함한다.
  out_I <- p$rem * I
  out_D <- p$rem * D

  ## §병든 면적은 흡수상태다 — H 로 돌아가는 경로가 없다.
  ##
  ## 이것이 v1.1 에서 바로잡은 핵심이다. v1.0 의 감쇠(turn)는 병든 면적을 H 로
  ## 되돌렸는데, 그러면 '병든 과실이 다시 건전해진다' 는 뜻이 되어 병진전곡선이
  ## 정점을 찍고 내려갔다. 필드에서는 있을 수 없는 모양이다. 감쇠가 풀려고 한
  ## 문제(전부-아니면-전무)는 자가촉매가 강할 때의 증상인데, 적합된 모형은
  ## baserho 가 하한에 붙은 사실상 단환 모형이라 애초에 그 문제가 없다.
  ##
  ## 보존: A = H + L + I + D + R 이고, 누적 발병면적 A - H 의 도함수는 정확히
  ## inf >= 0 이므로 누적 발병면적은 수학적으로 절대 감소하지 않는다.
  c(g,                              # dA/dt   — 열매면적 로지스틱 성장
    g - inf,                        # dH/dt   — 새 면적은 건전하게 태어난다
    inf - L / p$tL,                 # dL/dt   — 잠복
    L / p$tL - I / p$tI - out_I,    # dI/dt   — 전염
    I / p$tI - out_D,               # dD/dt   — 전염력 소실 후 병반
    out_I + out_D,                  # dR/dt   — 제거된 병든 면적 (피해는 남는다)
    inf)                            # dCinf/dt — 누적 감염면적 (보존 점검용)
}


#' 병진전 시뮬레이션
#'
#' @param wth          시간별 기상 data.frame
#' @param planting_doy 정식일 DOY (t=0)
#' @param t_inoc_doy   1차접종원 개시 DOY. NA 면 pas_inoculum_ready() 로 결정
#' @param removal       이환과 즉시제거 추가율 (1/도일)
#' @param removal_flag  이 지점에 제거 관행이 있으면 1, 없으면 0
#' @param gdd_base,gdd_req,rain_mm,rain_n,rain_win
#'   접종원 가용일 D_inoc 판정 모수. 호출마다 바꿀 수 있도록 인자로 뺐다.
#'   §이전 판에서는 PAS 전역값만 보았기 때문에 pas_simulate(gdd_req = ...) 가
#'   조용히 무시되었다 (pas_hourly 로 흘러가 버림). gdd_req = 560 은 설명서가
#'   "본 자료에서 역산한 값, 다른 지역·품종에서는 재확인이 필요" 라고 밝힌
#'   모수이므로 적합 대상이 될 수 있어야 한다.
#' @param ...          PAS 모수 덮어쓰기 (baserho, xi0, tL, tI, ...)
#'
#' @return list(
#'   D_inoc, D_inoc_date, t_inoc_dd,      # 접종 개시
#'   obs_date, sev_obs, incid_obs,        # 병조사일(8/15) 면적비율과 피해도(%)
#'   daily,                               # 일별 병진전곡선
#'   dd                                   # 도일별 원자료
#' )
pas_simulate <- function(wth, planting_doy = NA, t_inoc_doy = NA,
                         gdd_base = PAS$gdd_base,
                         gdd_req  = PAS$gdd_req,
                         rain_mm  = PAS$rain_mm,
                         rain_n   = PAS$rain_n,
                         rain_win = PAS$rain_win,
                         baserho  = PAS$baserho,
                         xi0      = PAS$xi0,
                         xi_decay = PAS$xi_decay,
                         removal  = PAS$removal,
                         removal_flag = 0,
                         tL       = PAS$tL,
                         tI       = PAS$tI,
                         Amax     = PAS$Amax,
                         A_b      = PAS$A_b,
                         A_r      = PAS$A_r,
                         dwnthshd = PAS$dwnthshd,
                         uprthshd = PAS$uprthshd,
                         k_rho    = PAS$k_rho,
                         rho_form = PAS$rho_form,
                         rho_p    = PAS$rho_p,
                         obs_date  = PAS$obs_date,
                         report    = PAS$report,
                         link      = PAS$link,
                         sev_alpha = PAS$sev_alpha,
                         sev_beta  = PAS$sev_beta,
                         dt        = PAS$dt,
                         hourly    = NULL,
                         ...) {

  ## §v1.0 의 turn 을 넘기는 오래된 호출을 조용히 무시하지 않는다. '...' 이
  ## 있으므로 가드가 없으면 삼켜져 없는 감쇠가 걸린 줄 알게 된다.
  if ("turn" %in% names(list(...)))
    stop("turn 은 v1.1 에서 제거되었습니다 (병든 면적을 건전 면적으로 되돌려 ",
         "병진전곡선을 감소시켰습니다). 이환과 제거는 removal 로 지정하세요.")

  hr  <- if (is.null(hourly)) pas_hourly(wth, ...) else hourly
  dly <- pas_backfill(pas_daily(hr), planting_doy)

  ## --- 접종원 가용일 --------------------------------------------------------
  D <- if (is.na(t_inoc_doy))
         pas_inoculum_ready(dly, planting_doy = planting_doy,
                            gdd_base = gdd_base, gdd_req = gdd_req,
                            rain_mm  = rain_mm,  rain_n  = rain_n,
                            rain_win = rain_win) else t_inoc_doy

  ## --- 도일 축 rho ----------------------------------------------------------
  rh <- pas_rho(dly, planting_doy = planting_doy, baserho = baserho,
                dwnthshd = dwnthshd, uprthshd = uprthshd, k_rho = k_rho,
                rho_form = rho_form, rho_p = rho_p)

  t_inoc <- if (is.na(D)) NA_real_ else pas_dd_of_doy(rh, D)

  ## --- 적분 구간: 정식일 ~ 병조사일 -----------------------------------------
  yr   <- as.integer(format(rh$date[1], "%Y"))
  odate <- as.Date(sprintf("%d-%s", yr, obs_date))
  t_end <- pas_dd_of_date(rh, odate)
  if (is.na(t_end)) t_end <- rh$n_dd      # 조사일이 자료 밖이면 마지막까지

  p <- list(rho = rh$rho, t_inoc = t_inoc, xi0 = xi0, xi_decay = xi_decay,
            tL = tL, tI = tI, Amax = Amax, A_b = A_b, A_r = A_r, dt = dt,
            rem  = removal * (if (is.na(removal_flag)) 0 else removal_flag))

  ## --- 고정스텝 RK4 (rho 는 단위 도일 내 상수) --------------------------------
  nstep <- max(1L, as.integer(ceiling(t_end / dt)))
  Y  <- matrix(NA_real_, nstep + 1L, 7,
               dimnames = list(NULL, c("A", "H", "L", "I", "D", "R", "Cinf")))
  y  <- c(pas_area(0, Amax, A_b, A_r), pas_area(0, Amax, A_b, A_r), 0, 0, 0, 0, 0)
  Y[1, ] <- y
  tt <- numeric(nstep + 1L)
  for (s in seq_len(nstep)) {
    t0 <- (s - 1) * dt
    k1 <- .pas_deriv(t0,          y,               p)
    k2 <- .pas_deriv(t0 + dt / 2, y + dt / 2 * k1, p)
    k3 <- .pas_deriv(t0 + dt / 2, y + dt / 2 * k2, p)
    k4 <- .pas_deriv(t0 + dt,     y + dt * k3,     p)
    y  <- y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    y[2:7] <- pmax(y[2:7], 0)        # 누적량 R, Cinf 도 수치오차로 음수가 되지 않게
    tt[s + 1L] <- t0 + dt
    Y[s + 1L, ] <- y
  }

  ddf <- data.frame(t = tt, Y, check.names = FALSE)
  ## 누적 발병면적 = A - H. 도함수가 정확히 inf >= 0 이므로 절대 감소하지 않는다.
  ddf$cum      <- ddf$A - ddf$H                      # 누적 발병면적 (cm^2)
  ddf$standing <- ddf$L + ddf$I + ddf$D              # 지금 남아 있는 병반 면적

  ## §보고값의 분모는 Amax 다 — A(t) 가 아니라.
  ##
  ## cum/A(t) 로 하면 감염이 없는 날에도 A 가 자라서 비율이 내려간다. 실제로
  ## 22개 지점 전부에서 감소가 남았다 (최대 -0.0062/일, Y26O002 에서 DOY
  ## 192~198 에 0.178 -> 0.156). 성장 희석 자체는 실재하지만, 피해도는 그
  ## 해 생산된 열매 전체에 대한 비율로 판정하는 값이므로 분모가 시점마다
  ## 달라질 이유가 없다.
  ##
  ## cum/Amax 는 cum 이 단조이고 Amax 가 상수이므로 수학적으로 단조다.
  ## 그러면서 8/15 값은 사실상 바뀌지 않는다 — 조사일에 A(8/15)/Amax 가
  ## 0.99942~0.99999 라서 두 정의의 차이가 최대 0.058%, 상관 1.000000 이다.
  ## 즉 적합 결과에는 영향이 없고 곡선 모양만 바로잡힌다.
  ##
  ## 뜻: "그 해 고추열매 표면적 가운데 탄저병에 걸린 면적의 비율".
  ddf$sev_cum  <- ddf$cum / Amax
  ## 현재 시점 발병면적률 — 진단용 (제거가 있으면 이 값은 감소할 수 있다).
  ddf$sev_now  <- ifelse(ddf$A > 0, ddf$standing / ddf$A, 0)
  ddf$sev      <- if (identical(report, "now")) ddf$sev_now else ddf$sev_cum
  ddf$diseased <- if (identical(report, "now")) ddf$standing else ddf$cum
  ddf$incid    <- pas_link(ddf$sev, link, sev_alpha, sev_beta)  # 병든 열매 비율 0~1
  ddf$rho      <- p$rho[pmin(length(p$rho), floor(ddf$t) + 1L)]

  ## --- 일별 병진전곡선 ------------------------------------------------------
  dd_day <- floor(rh$acdd)
  pick   <- findInterval(dd_day, ddf$t)
  pick[pick < 1] <- 1
  daily  <- data.frame(
    date     = rh$date,
    doy      = rh$doy,
    dd       = dd_day,
    maxACCIR = dly$maxACCIR[match(rh$date, dly$date)],
    rho      = ddf$rho[pick],
    A        = ddf$A[pick],
    H        = ddf$H[pick],
    L        = ddf$L[pick],
    I        = ddf$I[pick],
    Dead     = ddf$D[pick],
    R        = ddf$R[pick],
    cum      = ddf$cum[pick],
    diseased = ddf$diseased[pick],
    sev      = ddf$sev[pick],
    sev_now  = ddf$sev_now[pick],
    sev_cum  = ddf$sev_cum[pick],
    incid    = ddf$incid[pick],
    stringsAsFactors = FALSE
  )
  daily <- daily[dd_day <= t_end, , drop = FALSE]

  i_obs <- which(daily$date == odate)
  list(D_inoc      = D,
       D_inoc_date = if (is.na(D)) as.Date(NA) else rh$date[match(D, rh$doy)],
       t_inoc_dd   = t_inoc,
       t_end_dd    = t_end,
       obs_date    = odate,
       sev_obs     = if (length(i_obs)) daily$sev[i_obs]   else tail(daily$sev, 1),
       incid_obs   = if (length(i_obs)) daily$incid[i_obs] else tail(daily$incid, 1),
       daily       = daily,
       dd          = ddf)
}


#' severity (병반 면적비율) -> incidence (병든 열매 비율)
#'
#' 모형은 병반 '면적' 을 계산하므로 severity 를 내지만, 설문조사의
#' "Y2 피해도_전체" 는 병든 열매의 '비율' 이므로 incidence 이다.
#' 두 값의 관계는 severityToIncidence.R 의 공식 변환식을 그대로 쓴다.
#'
#'   sqrt(severity) = alpha + beta * log(-log(1 - incidence))
#'   => incidence   = 1 - exp(-exp((sqrt(severity) - alpha)/beta))
#'
#' 단위: severity, incidence 모두 0~1 비율이다 (% 아님).
#'
#' §주의 — 원 코드의 바닥값. severity <= 0.001 이면 incidence 를 0.01 로 둔다.
#'   따라서 모형이 severity 0 을 내도 incidence 는 0 이 아니라 0.01 이 된다.
#'   관측 0 인 지점(O계열 6개)에서는 이 0.01 이 없앨 수 없는 잔차가 된다.
#'   원 코드를 고치지 않고 그대로 쓴다 — 대신 보고할 때 이 점을 명시할 것.
pas_link <- function(sev, link = PAS$link,
                     alpha = PAS$sev_alpha, beta = PAS$sev_beta) {
  switch(link,
         s2i      = convert_severity_to_incidence(sev, alpha = alpha, beta = beta),
         identity = sev,
         stop("link 는 's2i' 또는 'identity' 여야 합니다."))
}

## severityToIncidence.R 이 source 되지 않았으면 같은 식을 여기서 정의한다.
## (원본 파일이 있으면 그쪽 정의가 우선한다 — 먼저 source 할 것)
if (!exists("convert_severity_to_incidence")) {
  convert_severity_to_incidence <- function(severity, alpha = 0.559, beta = 0.109) {
    severity      <- pmax(severity, 1e-5)
    sqrt_sev      <- sqrt(severity)
    cll_incidence <- (sqrt_sev - alpha) / beta
    incidence     <- 1 - exp(-exp(cll_incidence))
    incidence     <- pmin(pmax(incidence, 1e-5), 1 - 1e-5)
    incidence[severity <= 0.001] <- 0.01
    incidence
  }
}
if (!exists("convert_incidence_to_severity")) {
  convert_incidence_to_severity <- function(incidence, alpha = 0.559, beta = 0.109) {
    incidence     <- pmin(pmax(incidence, 1e-5), 1 - 1e-5)
    cll_incidence <- log(-log(1 - incidence))
    sqrt_sev      <- pmax(alpha + beta * cll_incidence, 0)
    pmax(sqrt_sev^2, 0)
  }
}


# 6. 캘리브레이션 (O계열 "Y2 피해도_전체") #####################################

#' 여러 지점을 한 번에 돌려 8/15 피해도를 낸다
#'
#' @param sites list. 각 원소는 list(id, wth, planting_doy, obs, removal_flag) 형태.
#'              obs 는 "Y2 피해도_전체" (0~1 비율) 관측값. 없으면 NA.
#'              removal_flag 는 설문 '이환과_즉시제거' (1/0). 없으면 0 으로 본다.
#'              key 를 주면 같은 key 끼리 모의를 한 번만 돌린다. 부계통(-1, -2)은
#'              기상·정식일·제거관행이 같아 예측이 동일하므로, key 에
#'              paste(wth_id, planting_doy, removal_flag) 를 넣으면 22회가 13회로
#'              줄어 적합 탐색이 그만큼 빨라진다. 손실함수는 전 행을 그대로 쓴다.
pas_run_sites <- function(sites, ..., hourly_cache = NULL) {
  memo <- new.env(parent = emptyenv())
  do.call(rbind, lapply(seq_along(sites), function(i) {
    s  <- sites[[i]]
    hh <- if (!is.null(hourly_cache)) hourly_cache[[i]] else NULL
    rf <- if (is.null(s$removal_flag) || is.na(s$removal_flag)) 0 else s$removal_flag
    k  <- if (is.null(s$key)) NULL else as.character(s$key)
    r  <- if (!is.null(k) && !is.null(memo[[k]])) memo[[k]] else {
      v <- tryCatch(pas_simulate(s$wth, planting_doy = s$planting_doy,
                                 hourly = hh, removal_flag = rf, ...),
                    error = function(e) NULL)
      if (!is.null(k)) assign(k, if (is.null(v)) NA else v, envir = memo)
      v
    }
    if (length(r) == 1L && is.na(r[[1]][1])) r <- NULL
    data.frame(
      id        = if (is.null(s$id)) i else s$id,
      planting  = s$planting_doy,
      D_inoc    = if (is.null(r)) NA_integer_ else r$D_inoc,
      t_inoc_dd = if (is.null(r)) NA_real_    else r$t_inoc_dd,
      sim       = if (is.null(r)) NA_real_    else r$incid_obs,
      sim_sev   = if (is.null(r)) NA_real_    else r$sev_obs,
      obs       = if (is.null(s$obs)) NA_real_ else s$obs,
      stringsAsFactors = FALSE)
  }))
}

#' O계열 "Y2 피해도_전체" 에 적합
#'
#' §재매개화 — (baserho, xi0) 를 그대로 적합하면 식별되지 않는다.
#'   감염 유입은  inf = rho*(I + xi)*(H/A)  이고 rho = baserho*(로지스틱) 이므로
#'   1차접종원 항은 baserho*xi0 의 곱으로만 들어간다. 따라서 baserho -> 0,
#'   xi0 -> inf 로 곱을 유지하는 능선이 존재하며, 실제로 Nelder-Mead 가
#'   baserho ~ 0, xi0 ~ 9e9 로 달아났다 (= 2차전염 없는 단환 모형).
#'   그래서 다음 두 모수를 적합한다. 둘은 서로 독립이다.
#'
#'     prim    = baserho * xi0   1차접종원 유입계수 (단환 성분의 크기)
#'     baserho                   2차전염률          (다환 증폭의 세기)
#'
#'   내부적으로 xi0 = prim / baserho 로 되돌려 모형에 넘긴다.
#'   baserho 가 작게 적합되면 "이 자료에서는 다환 증폭의 근거가 약하다" 는 뜻이다.
#'
#' 관측이 지점당 1개(8/15)뿐이므로 모수는 전 지점 공통으로 적합한다.
#'
#' 적합 가능한 모수는 네 개이며, par0 에 넣은 것만 적합하고 나머지는 PAS 기본값
#' (또는 fixed) 을 쓴다.
#'
#'     baserho  2차전염률 (다환 증폭)
#'     prim     1차접종원 유입계수 = baserho * xi0 (단환 성분)
#'     removal  이환과 즉시제거 추가율 (감쇠, removal_flag=1 인 지점에만)
#'     rho_p    ACCIR -> rho 사상의 지수 (rho_form = "power" 일 때만 뜻이 있다)
#'     xi_decay 1차접종원 감쇠율. 유행 구간을 D_inoc 근처로 좁힌다
#'     gdd_req  D_inoc 열시간 임계. 유행 시작을 늦춘다
#'
#' @param sites  pas_run_sites() 와 같은 형식. obs 필수.
#' @param par0   적합할 모수의 초기값. 이름 있는 벡터.
#'               예) c(baserho = 0.21, prim = 0.01, xi_decay = 0.02)
#' @param fixed  고정할 모수 (list). par0 에 없는 것만 뜻이 있다.
#' @param loss   "sse" | "rmse" | "sse_sqrt" (제곱근 변환 후 SSE; 분산안정화)
#' @param bounds list. 모수별 c(하한, 상한). 주지 않으면 .pas_bounds 기본값.
#' @param fit_space 어느 공간에서 잔차를 재는가.
#'   "severity"  (기본) 관측 incidence 를 convert_incidence_to_severity() 로
#'               되돌려 모형의 severity 와 직접 비교한다. 권장.
#'   "incidence" 모형 severity 를 incidence 로 바꿔 관측과 비교한다.
#'
#'   §왜 severity 공간이 기본인가 — severityToIncidence.R 은 severity <= 0.001 을
#'   incidence 0.01 로 깔아버린다. 유행이 약한 구간에서는 모든 지점이 이 바닥에
#'   붙어 목적함수가 완전히 평평해지고, Nelder-Mead 가 시작값에서 한 발도
#'   움직이지 못한다 (실제로 3·4모수 적합이 그렇게 멈췄다). severity 공간에는
#'   바닥이 없고, 관측 0 은 역변환에서도 0 으로 가므로 이 문제가 없다.
#' @param starts list. 다중 시작점. 평평한 고원을 벗어나기 위해 쓴다.
#' @return list(par, fit, loss, conv, result)
.pas_bounds <- list(baserho = c(1e-4, 1.0),
                    prim    = c(1e-8, 1e3),
                    removal = c(0,    0.5),
                    rho_p   = c(0.2,  6),
                    ## 유행 구간의 '모양'을 정하는 두 모수 (§식별성 선별)
                    xi_decay = c(0,   0.5),   # 1차접종원 감쇠율 (1/도일)
                    gdd_req  = c(250, 780))   # D_inoc 열시간 임계 (C-day)
                    ## gdd_req 상한 780 — 기상기록이 8/19 에 끝나므로 그 이상에서는
                    ##   일부 지점이 끝까지 조건을 못 채워 D_inoc 이 NA 가 된다.

pas_calibrate <- function(sites,
                          par0   = c(baserho = PAS$baserho,
                                     prim    = PAS$baserho * PAS$xi0),
                          loss   = "sse_sqrt", fixed = list(), trace = FALSE,
                          cache  = NULL,
                          bounds = NULL,
                          fit_space = "severity",
                          starts = NULL) {

  nm <- names(par0)
  if (is.null(nm) || !all(nzchar(nm)))
    stop("par0 에는 이름이 있어야 합니다 (baserho, prim, xi_decay, removal).")
  if (!all(nm %in% names(.pas_bounds)))
    stop("적합 가능한 모수는 ", paste(names(.pas_bounds), collapse = ", "), " 뿐입니다.")
  bnd <- modifyList(.pas_bounds, if (is.null(bounds)) list() else bounds)

  ## 시간별 엔진 결과는 모수와 무관하므로 한 번만 계산해 캐시한다 (속도).
  ## 부계통이 기상을 공유하면 호출부에서 만든 캐시를 넘기는 편이 빠르다.
  if (is.null(cache)) cache <- lapply(sites, function(s) pas_hourly(s$wth))

  obs_inc <- vapply(sites, function(s) as.numeric(s$obs), numeric(1))
  if (anyNA(obs_inc)) stop("모든 지점에 obs ('Y2 피해도_전체') 가 있어야 합니다.")
  obs <- switch(fit_space,
                severity  = convert_incidence_to_severity(obs_inc),
                incidence = obs_inc,
                stop("fit_space 는 'severity' 또는 'incidence' 여야 합니다."))

  ## removal 은 0 을 포함하므로 로그가 아니라 logit 같은 변환이 필요하다.
  ## 간단하게: 탐색은 실수축에서 하고, 경계 안으로 접은(clamp) 값을 쓰되
  ## 접힌 거리만큼 벌점을 주어 경계 밖으로 달아나지 못하게 한다.
  ## baserho, prim 은 양수이고 스케일 차가 크므로 로그축에서 탐색한다.
  logpar <- c("baserho", "prim")
  enc <- function(v, k) if (k %in% logpar) log(v) else v
  dec <- function(z, k) if (k %in% logpar) exp(z) else z

  unpack <- function(z) {
    raw <- setNames(vapply(seq_along(nm), function(j) dec(z[j], nm[j]), numeric(1)), nm)
    cl  <- setNames(vapply(nm, function(k)
             min(max(raw[[k]], bnd[[k]][1]), bnd[[k]][2]), numeric(1)), nm)
    list(raw = raw, par = cl,
         pen = sum(vapply(nm, function(k) {
           d <- raw[[k]] - cl[[k]]
           sc <- max(abs(bnd[[k]]), 1e-8)
           (d / sc)^2
         }, numeric(1))))
  }

  ## 적합 모수 -> pas_run_sites 인자. prim 은 xi0 으로 되돌린다.
  to_args <- function(par) {
    a <- list()
    br <- if ("baserho" %in% nm) par[["baserho"]]
          else if (!is.null(fixed$baserho)) fixed$baserho else PAS$baserho
    a$baserho <- br
    if ("prim" %in% nm) a$xi0 <- par[["prim"]] / br
    if ("removal" %in% nm) a$removal <- par[["removal"]]
    if ("rho_p" %in% nm)   a$rho_p   <- par[["rho_p"]]
    if ("xi_decay" %in% nm) a$xi_decay <- par[["xi_decay"]]
    if ("gdd_req" %in% nm)  a$gdd_req  <- par[["gdd_req"]]
    c(a, fixed[setdiff(names(fixed), names(a))])
  }

  objective <- function(z) {
    u <- unpack(z)
    rr  <- do.call(pas_run_sites,
                   c(list(sites = sites, hourly_cache = cache), to_args(u$par)))
    sim <- if (fit_space == "severity") rr$sim_sev else rr$sim
    if (anyNA(sim)) return(1e12)
    v <- switch(loss,
                sse      = sum((sim - obs)^2),
                rmse     = sqrt(mean((sim - obs)^2)),
                sse_sqrt = sum((sqrt(pmax(sim, 0)) - sqrt(pmax(obs, 0)))^2),
                stop("loss 값이 잘못되었습니다."))
    if (trace) cat(sprintf("%s loss=%.6f\n",
                           paste(sprintf("%s=%.5g", nm, u$par), collapse = " "), v))
    v + u$pen
  }

  mk <- function(v) vapply(seq_along(nm), function(j) enc(unname(v[j]), nm[j]), numeric(1))
  z_list <- c(list(mk(par0)), lapply(starts, function(v) mk(v[nm])))
  op <- NULL
  for (z0 in z_list) {
    o <- if (length(nm) == 1L)
           optim(z0, objective, method = "BFGS", control = list(maxit = 200))
         else
           optim(z0, objective, method = "Nelder-Mead",
                 control = list(maxit = 1000, reltol = 1e-10))
    ## 고원에서 한 발도 못 움직였으면 한 번 더 흔들어 본다
    if (isTRUE(all.equal(o$par, z0))) {
      o2 <- optim(z0 + 0.5, objective, method = "Nelder-Mead",
                  control = list(maxit = 1000, reltol = 1e-10))
      if (o2$value < o$value) o <- o2
    }
    if (is.null(op) || o$value < op$value) op <- o
  }

  par <- unpack(op$par)$par
  ## §버그 수정 — baserho 를 적합하지 않고 fixed 로 넘길 때(하한에 붙는 것이
  ##   확인되어 고정하는 경우) 여기서 par[["baserho"]] 가 없어 오류가 났다.
  ##   to_args() 와 같은 순서로 해소한다: 적합값 > fixed > PAS 기본값.
  if ("prim" %in% nm) {
    br <- if ("baserho" %in% nm) par[["baserho"]]
          else if (!is.null(fixed$baserho)) fixed$baserho else PAS$baserho
    par <- c(par, xi0 = unname(par[["prim"]] / br))
  }
  res <- do.call(pas_run_sites,
                 c(list(sites = sites, hourly_cache = cache),
                   to_args(unpack(op$par)$par)))
  res$obs_sev <- convert_incidence_to_severity(res$obs)
  list(par   = par,
       fit       = pas_gof(res$sim, res$obs),
       fit_sev   = pas_gof(res$sim_sev, res$obs_sev),
       fit_space = fit_space,
       loss  = op$value,
       conv  = op$convergence,
       result = res)
}

#' 적합도 지표
pas_gof <- function(sim, obs) {
  ok <- !is.na(sim) & !is.na(obs); sim <- sim[ok]; obs <- obs[ok]
  c(n    = length(sim),
    RMSE = sqrt(mean((sim - obs)^2)),
    MAE  = mean(abs(sim - obs)),
    bias = mean(sim - obs),
    r    = if (length(sim) > 2 && sd(sim) > 0 && sd(obs) > 0)
             cor(sim, obs) else NA_real_,
    R2   = if (length(sim) > 2)
             1 - sum((sim - obs)^2) / sum((obs - mean(obs))^2) else NA_real_)
}


# 7. 작도 #####################################################################

#' 병진전곡선 작도 (base graphics)
#'
#' @param r    pas_simulate() 결과
#' @param obs  관측 Y2 피해도_전체 (0~1 비율). 8/15 시점에 점으로 찍는다
pas_plot <- function(r, obs = NA, main = "", ...) {
  d <- r$daily
  op <- par(mar = c(4, 4, 3, 4)); on.exit(par(op))
  plot(d$date, d$incid, type = "l", lwd = 2, col = "firebrick",
       ylim = c(0, max(0.05, max(d$incid, obs, na.rm = TRUE) * 1.15)),
       xlab = "", ylab = "발병과율 (incidence, 0~1)", main = main, ...)
  ## 감염률 rho 를 배경에 (우축)
  par(new = TRUE)
  plot(d$date, d$rho, type = "h", col = "#4682b460", axes = FALSE,
       xlab = "", ylab = "", ylim = c(0, max(d$rho, 1e-6) * 3))
  axis(4, col = "steelblue", col.axis = "steelblue")
  mtext("rho (1/도일)", side = 4, line = 2.3, col = "steelblue", cex = 0.9)
  if (!is.na(r$D_inoc_date))
    abline(v = r$D_inoc_date, lty = 2, col = "darkgreen")
  if (!is.na(obs))
    points(r$obs_date, obs * max(d$rho, 1e-6) * 3 /
             max(0.05, max(d$incid, obs, na.rm = TRUE) * 1.15),
           pch = 19, col = "black", cex = 1.4)
  legend("topleft", bty = "n", cex = 0.85,
         legend = c("모의 발병과율", "rho", "D_inoc", "관측 Y2 피해도_전체"),
         col = c("firebrick", "#4682b4", "darkgreen", "black"),
         lty = c(1, 1, 2, NA), pch = c(NA, NA, NA, 19), lwd = c(2, 3, 1, NA))
}


# 8. 사용 예 ###################################################################
# source("pepperAnthracnoseRisk_v4.R")        # (선택) 있으면 v4 엔진을 쓴다
# source("pepperAnthracnoseSim_v1.R")
#
# ## (1) 단일 지점 병진전곡선
# w <- read.csv("hourly_Y26O001.csv")
# r <- pas_simulate(w, planting_doy = 117)     # 4/27 정식
# r$D_inoc        #> 접종원 가용일 DOY
# r$incid_obs     #> 8/15 발병과율 (0~1)
# plot(r$daily$date, r$daily$incid, type = "l",
#      xlab = "", ylab = "발병과율")
#
# ## (2) O계열 캘리브레이션
# pl <- read.csv("O_survey.csv")               # ID, planting_doy, Y2_damage_total
# sites <- lapply(seq_len(nrow(pl)), function(i) list(
#   id = pl$ID[i], planting_doy = pl$planting_doy[i], obs = pl$Y2_damage_total[i],
#   wth = read.csv(file.path("csv26", paste0(pl$ID[i], ".csv")))))
# cal <- pas_calibrate(sites)
# cal$par         #> baserho, xi0
# cal$fit         #> RMSE, bias, r, R2
# plot(cal$result$obs, cal$result$sim, xlab = "관측 Y2 피해도", ylab = "모의 피해도")
# abline(0, 1)
###############################################################################
