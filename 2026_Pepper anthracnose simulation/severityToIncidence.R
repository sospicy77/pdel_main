# =====================================================================
# severityToIncidence.R  (FIXED)  -- 문제 D 패치
# 수정자 주석: Colletotrichum scovillei fungicide resistance model
# 변경점 요약
#   [D-1] convert_incidence_to_severity: 제곱 전에 pmax(...,0)로 음수 절단
#         -> 기존에는 (alpha+beta*cll)가 음수일 때 제곱하면서 부호가 뒤집혀
#            발생률 0 이 심각도 0.484 라는 허위 바닥값을 만들었음.
#   [D-2] alpha/beta 를 함수 인자로 실제 사용 (하드코딩 재할당 제거).
#         호출부에서 지역/보정값을 넘길 수 있도록 함.
# 주의: 이 파일의 두 함수를 "실제로" 쓰려면 development script 안의
#       동일 이름 local 재정의(가림)를 삭제해야 함 (main 패치 참조).
# =====================================================================

convert_severity_to_incidence = function(severity, alpha = 0.559, beta = 0.109) {
  severity      <- pmax(severity, 1e-5)             # 너무 작은 값 방지
  sqrt_sev      <- sqrt(severity)                   # sqrt 변환 (severity>=0 이므로 안전)
  cll_incidence <- (sqrt_sev - alpha) / beta        # 역변환식 적용
  incidence     <- 1 - exp(-exp(cll_incidence))     # exp 변환
  incidence     <- pmin(pmax(incidence, 1e-5), 1 - 1e-5)  # 안정화
  incidence[severity <= 0.001] <- 0.01              # 최소 incidence 설정
  return(incidence)
}

convert_incidence_to_severity = function(incidence, alpha = 0.559, beta = 0.109) {
  incidence     <- pmin(pmax(incidence, 1e-5), 1 - 1e-5)  # 0, 1 회피
  cll_incidence <- log(-log(1 - incidence))         # complementary log-log 변환
  sqrt_sev      <- alpha + beta * cll_incidence     # sqrt(severity) 복원
  sqrt_sev      <- pmax(sqrt_sev, 0)                 # [D-1] 제곱 전 음수 절단 (부호뒤집힘 방지)
  severity      <- pmax(sqrt_sev^2, 0)         # 극단값 안정화
  return(severity)
}

