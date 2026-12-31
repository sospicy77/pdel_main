# -*- coding: utf-8 -*-
import json, io, html
import numpy as np

D = json.load(open('chart2.json'))
T, AIR, CNT, DAILY = D['t'], D['air'], D['counted'], D['daily']
N = len(T)

# ---- SVG 좌표 ----
W, H = 880, 280
L, R, TOP, BOT = 58, 72, 18, 56
pw, ph = W-L-R, H-TOP-BOT
ymax = 9.0
fx = lambda i: L + pw*i/(N-1)
fy = lambda v: TOP + ph*(1 - v/ymax)

pts = " ".join("%.1f,%.1f" % (fx(i), fy(AIR[i])) for i in range(N))

# x 눈금: 2일 간격
ticks = []
for i, s in enumerate(T):
    if s[8:10] == '00' and int(s[6:8]) % 2 == 0:
        ticks.append((i, "%s/%s" % (int(s[4:6]), int(s[6:8]))))

grid = "".join(
    '<line class="grid" x1="%d" y1="%.1f" x2="%d" y2="%.1f"/>'
    '<text class="ytick" x="%d" y="%.1f">%d</text>' % (L, fy(v), W-R, fy(v), L-8, fy(v)+4, v)
    for v in (0, 3, 6, 9))
xt = "".join(
    '<line class="grid" x1="%.1f" y1="%d" x2="%.1f" y2="%d"/>'
    '<text class="xtick" x="%.1f" y="%d">%s</text>' % (fx(i), TOP, fx(i), TOP+ph, fx(i), TOP+ph+18, lab)
    for i, lab in ticks)

# 집계 대상 시각 스트립
sy = TOP+ph+26
bands, run = [], None
for i in range(N):
    if CNT[i] and run is None: run = i
    if (not CNT[i] or i == N-1) and run is not None:
        bands.append((run, i if not CNT[i] else i+1)); run = None
strip = "".join('<rect class="cnt" x="%.1f" y="%d" width="%.2f" height="7" rx="1.5"/>'
                % (fx(a), sy, max(1.2, fx(b)-fx(a)), ) for a, b in bands)

thr = fy(0.45)

TBL = "".join(
    '<tr><td>%s</td><td class="n">%.3f</td><td class="n">%d</td><td class="n">%d</td><td class="n">%.3f</td></tr>'
    % (r['date'], r['airmax'], r['wet'], r['hours'], r['irsum']) for r in DAILY)

EPISODE = [
 ("2025-07-19 20:00",24.4,95,0.0,1,9.028,0.1108,0,6.643,True),
 ("2025-07-19 23:00",23.8,98,3.7,1,9.424,0.1061,0,6.965,True),
 ("2025-07-20 03:00",23.5,98,49.5,1,9.621,0.1039,0,7.386,True),
 ("2025-07-20 09:00",24.1,98,0.0,1,9.226,0.1084,0,8.011,True),
 ("2025-07-20 10:00",25.5,94,0.0,1,8.303,0.1204,0,8.131,True),
 ("2025-07-20 11:00",27.5,84,0.0,0,6.985,0.0,1,8.131,True),
 ("2025-07-20 13:00",29.6,68,0.0,0,5.602,0.0,3,8.131,True),
 ("2025-07-20 15:00",30.9,66,0.0,0,4.745,0.0,5,8.131,True),
 ("2025-07-20 16:00",31.5,61,0.0,0,4.349,0.0,6,0.0,False),
 ("2025-07-20 17:00",31.2,60,0.0,0,4.547,0.0,7,0.0,False),
]
EP = "".join(
 '<tr%s><td class="mono">%s</td><td class="n">%.1f</td><td class="n">%.0f</td><td class="n">%.1f</td>'
 '<td class="n">%d</td><td class="n">%.3f</td><td class="n">%.4f</td><td class="n">%d</td>'
 '<td class="n b">%.3f</td><td class="n">%s</td></tr>'
 % (' class="reset"' if r[7]==6 else '', r[0],r[1],r[2],r[3],r[4],r[5],r[6],r[7],r[8],
    '<span class="yes">O</span>' if r[9] else '<span class="no">·</span>')
 for r in EPISODE)

COLS = [
 ("datetime","POSIXct","일시",""),
 ("year, mon, day, hr","정수","연·월·일·시","구동기간 선택에 사용"),
 ("temp","°C","해당 시각 기온","Wt 계산 입력"),
 ("wet","0/1","엽면습윤 판정","RH ≥ 90 % 또는 강우 &gt; 0"),
 ("BW","시간","요구 습윤시간 <i>Wt</i>","25.108 − 0.659·T"),
 ("IR","무차원","<b>시간별 감염위험</b>","wet / Wt. 습윤이면 0.08~0.14"),
 ("ACCDRH","시간","연속 건조시간","6 도달 시 초기화 발동"),
 ("ACCIR","무차원","<b>누적 감염위험 (AIR)</b>","6시간 건조 시 0 으로 초기화"),
 ("dailyMaxACCIR","무차원","그날의 AIR 최댓값","일별 요약용"),
 ("warning","TRUE/FALSE","방제 경보","AIR &gt; 3 (Ahn et al. 2008 검증 임계)"),
 ("outOfRange","TRUE/FALSE","유효 온도범위 밖","습윤이나 T ∉ [20, 33] 이라 IR = 0 처리"),
]
COLROWS = "".join(
 '<tr><td class="mono">%s</td><td class="u">%s</td><td>%s</td><td class="d">%s</td></tr>' % c
 for c in COLS)

PAR = [
 ("rh_on","90 %","엽면습윤 판정 상대습도 임계","Ahn et al. (2008) 의 RH &gt; 90 % 기준"),
 ("rain_on","0 mm","강우 기반 습윤 판정","강우가 있으면 습윤으로 간주"),
 ("temp_range","20 ~ 33 °C","유효 온도범위","Kang et al. (2010) 실험 온도범위. <b>본 연구의 추가</b>"),
 ("dry_reset","6 시간","연속 건조 초기화","Kang et al. (2010) Eq. 7"),
 ("start, end","07-01 ~ 08-15","AIRs 구동기간","국내 발병 시기. <b>본 연구의 설정</b>"),
 ("ir_thr","0.45","AIRs 합산 대상 AIR 임계","<b>본 연구의 설정.</b> 0 이면 건조 초기화가 무력화됨"),
 ("mm_hi","44.56","0~1 정규화 상한","265 지점-연도 관측 최댓값 올림"),
]
PARROWS = "".join(
 '<tr><td class="mono">%s</td><td class="n b">%s</td><td>%s</td><td class="d">%s</td></tr>' % p
 for p in PAR)

DATA_JSON = json.dumps({"t": T, "air": AIR, "cnt": CNT}, separators=(',', ':'))

doc = u"""<!DOCTYPE html>
<html lang="ko">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>pepperAnthracnoseRisk v3.0 출력 설명서</title>
<style>
  :root{
    color-scheme: light;
    --surface-0:#fafafa; --surface-1:#ffffff; --line:#e4e4e4; --line-2:#efefef;
    --text-primary:#191919; --text-secondary:#666666;
    --series-1:#257de0; --series-2:#f47230;
    --accent-bg:#f3f7fd; --warn-bg:#fdf4ee;
  }
  @media (prefers-color-scheme: dark){
    :root:where(:not([data-theme="light"])){
      color-scheme: dark;
      --surface-0:#111111; --surface-1:#191919; --line:#2f2f2f; --line-2:#262626;
      --text-primary:#efefef; --text-secondary:#9c9c9c;
      --series-1:#338ced; --series-2:#e76624;
      --accent-bg:#17212e; --warn-bg:#2a1f16;
    }
  }
  *{box-sizing:border-box}
  body{margin:0;background:var(--surface-0);color:var(--text-primary);
    font-family:-apple-system,BlinkMacSystemFont,"Apple SD Gothic Neo","Noto Sans KR","Malgun Gothic",sans-serif;
    font-size:15px;line-height:1.75;-webkit-font-smoothing:antialiased}
  .wrap{max-width:980px;margin:0 auto;padding:48px 28px 96px}
  header{border-bottom:1px solid var(--line);padding-bottom:22px;margin-bottom:38px}
  h1{font-size:27px;line-height:1.35;margin:0 0 8px;letter-spacing:-.01em}
  .sub{color:var(--text-secondary);font-size:14px;margin:0}
  h2{font-size:19px;margin:52px 0 14px;letter-spacing:-.01em;
     padding-top:16px;border-top:1px solid var(--line-2)}
  h2:first-of-type{border-top:none}
  h3{font-size:15.5px;margin:28px 0 8px}
  p{margin:0 0 12px}
  code,.mono{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:13px}
  code{background:var(--line-2);padding:1px 5px;border-radius:4px}
  pre{background:var(--surface-1);border:1px solid var(--line);border-radius:9px;
      padding:15px 17px;overflow-x:auto;margin:14px 0;font-size:13px;line-height:1.65}
  pre code{background:none;padding:0}
  table{border-collapse:collapse;width:100%;margin:14px 0;font-size:13.5px;
        background:var(--surface-1);border:1px solid var(--line);border-radius:9px;overflow:hidden}
  th{text-align:left;font-weight:600;font-size:12.5px;color:var(--text-secondary);
     padding:9px 11px;border-bottom:1px solid var(--line);white-space:nowrap}
  td{padding:8px 11px;border-bottom:1px solid var(--line-2);vertical-align:top}
  tr:last-child td{border-bottom:none}
  td.n{text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}
  td.u{color:var(--text-secondary);white-space:nowrap;font-size:12.5px}
  td.d{color:var(--text-secondary);font-size:12.5px}
  td.b{font-weight:650}
  tr.reset td{background:var(--warn-bg)}
  .yes{color:var(--series-2);font-weight:700}
  .no{color:var(--text-secondary)}
  .note{background:var(--accent-bg);border-left:3px solid var(--series-1);
        padding:13px 16px;border-radius:0 7px 7px 0;margin:16px 0;font-size:14px}
  .note strong{font-weight:650}
  .warnbox{background:var(--warn-bg);border-left:3px solid var(--series-2);
        padding:13px 16px;border-radius:0 7px 7px 0;margin:16px 0;font-size:14px}
  .flow{background:var(--surface-1);border:1px solid var(--line);border-radius:10px;
        padding:20px;margin:18px 0;font-size:13.5px;line-height:2.0}
  .flow .step{display:flex;gap:12px;align-items:baseline}
  .flow .k{font-family:ui-monospace,Menlo,monospace;font-size:12.5px;color:var(--series-1);
           min-width:148px;font-weight:650}
  .flow .arrow{color:var(--text-secondary);padding-left:8px;font-size:12px}
  figure{margin:18px 0;background:var(--surface-1);border:1px solid var(--line);
         border-radius:10px;padding:16px 10px 10px}
  figcaption{color:var(--text-secondary);font-size:12.5px;padding:2px 8px 8px;line-height:1.6}
  svg{display:block;width:100%;height:auto;overflow:visible}
  .grid{stroke:var(--line);stroke-width:1}
  .ytick,.xtick{fill:var(--text-secondary);font-size:11px;font-family:inherit}
  .ytick{text-anchor:end}.xtick{text-anchor:middle}
  .airline{fill:none;stroke:var(--series-1);stroke-width:2;stroke-linejoin:round}
  .thrline{stroke:var(--text-secondary);stroke-width:1;stroke-dasharray:3 3;opacity:.75}
  .cnt{fill:var(--series-2)}
  .lbl{font-size:12px;font-weight:600;font-family:inherit}
  .lbl.a{fill:var(--series-1)}.lbl.b{fill:var(--series-2)}
  .thrlbl{fill:var(--text-secondary);font-size:11px}
  .cross{stroke:var(--text-secondary);stroke-width:1;opacity:.5}
  .dot{fill:var(--series-1);stroke:var(--surface-1);stroke-width:2}
  .tip{position:absolute;pointer-events:none;background:var(--surface-1);
       border:1px solid var(--line);border-radius:7px;padding:7px 10px;font-size:12.5px;
       box-shadow:0 3px 14px rgba(0,0,0,.14);white-space:nowrap;opacity:0;transition:opacity .08s}
  .chartbox{position:relative}
  details{margin:12px 0;font-size:14px}
  summary{cursor:pointer;color:var(--series-1);font-size:13.5px;font-weight:600;padding:4px 0}
  footer{margin-top:64px;padding-top:20px;border-top:1px solid var(--line);
         color:var(--text-secondary);font-size:12.5px;line-height:1.8}
  @media print{
    body{background:#fff} .wrap{padding:0;max-width:none}
    h2{page-break-after:avoid} table,figure{page-break-inside:avoid}
    details{display:block} details summary{display:none}
    details>*{display:block !important}
  }
</style>
</head>
<body>
<div class="wrap">

<header>
  <h1>pepperAnthracnoseRisk v3.0 &mdash; 출력 설명서</h1>
  <p class="sub">고추탄저병 기상위험도 모형의 산출물 구조 · 열 정의 · 계산 예시<br>
  Ahn <i>et al.</i> (2008) 예찰모형 기반 · 2026-12-31</p>
</header>

<h2>1. 요약 &mdash; 출력은 두 개다</h2>
<p>이 모형은 성격이 전혀 다른 두 가지 결과를 만든다. 함수도 서로 다르므로, 한 번의 호출로
둘이 같이 나오지는 않는다.</p>

<table>
<tr><th style="width:28%"></th><th style="width:36%">① 시간별 감염위험</th><th style="width:36%">② 생육기 기상위험도</th></tr>
<tr><td class="b">함수</td><td class="mono">pepperAnthracnoseRisk3()</td><td class="mono">pa_weather_risk()</td></tr>
<tr><td class="b">형태</td><td>data.frame (2,664행 × 14열)</td><td>스칼라 1개</td></tr>
<tr><td class="b">핵심 값</td><td><code>IR</code>, <code>ACCIR</code>(= AIR)</td><td><code>AIRs</code></td></tr>
<tr><td class="b">시간 해상도</td><td>1시간</td><td>지점·연도당 1개</td></tr>
<tr><td class="b">용도</td><td>방제 타이밍 판정</td><td>지점 간 기상위험 비교</td></tr>
<tr><td class="b">임계</td><td><code>AIR &gt; 3</code> (포장검증값)</td><td><code>AIR &gt; 0.45</code> (지표 산출용)</td></tr>
<tr><td class="b">출처</td><td>Ahn <i>et al.</i> (2008) 원 모형</td><td>본 연구의 신규 지표</td></tr>
</table>

<div class="warnbox"><strong>AIR 과 AIRs 는 다른 값이다.</strong> AIR 은 매시 갱신되는 <em>시계열</em>로
6시간 건조마다 0 으로 초기화되므로 계절 전체로 쌓이지 않는다(아래 예시 지점에서 한 시즌 51회 초기화,
최댓값 8.13). AIRs 는 그 AIR 을 <em>게이트로만</em> 써서 IR 을 합산한 계절 요약값이다
(같은 지점 33.37). 더해지는 것은 IR 이며, AIR 값 자체는 합산되지 않는다.</div>

<h2>2. 산출 흐름</h2>
<div class="flow">
  <div class="step"><span class="k">입력</span><span>시간별 기온 <code>ta</code> · 상대습도 <code>hm</code> · 강우 <code>rn_60m</code></span></div>
  <div class="arrow">↓</div>
  <div class="step"><span class="k">wet</span><span>엽면습윤 판정 &mdash; RH ≥ 90 % 또는 강우 &gt; 0 → 1, 아니면 0</span></div>
  <div class="arrow">↓</div>
  <div class="step"><span class="k">BW = Wt</span><span>요구 습윤시간 = 25.108 − 0.659 · T</span></div>
  <div class="arrow">↓</div>
  <div class="step"><span class="k">IR</span><span>시간별 감염위험 = wet / Wt &nbsp;(단, T ∉ [20, 33] 이면 0)</span></div>
  <div class="arrow">↓</div>
  <div class="step"><span class="k">ACCIR = AIR</span><span>누적 &mdash; 연속 건조 6시간이면 0 으로 초기화</span></div>
  <div class="arrow">↓</div>
  <div class="step"><span class="k">AIRs</span><span>AIR &gt; 0.45 인 시각의 IR 합 (07/01 ~ 08/15)</span></div>
  <div class="arrow">↓</div>
  <div class="step"><span class="k">(선택) 0~1</span><span>AIRs / 44.56 &mdash; min-max 정규화</span></div>
</div>
<p>①은 <code>IR</code>·<code>ACCIR</code> 단계까지를, ②는 <code>AIRs</code> 단계를 담당한다.</p>

<h2>3. 출력 ① &mdash; 시간별 결과표</h2>
<p><code>pepperAnthracnoseRisk3(wth)</code> 가 돌려주는 data.frame 의 열이다.</p>
<table>
<tr><th>열 이름</th><th>단위</th><th>내용</th><th>비고</th></tr>
@@COLROWS@@
</table>
<p><code>temp_mode = "wet_mean"</code> 로 두면 습윤기간 평균기온 <code>wetTavg</code> 열이 추가된다
(기본값은 해당 시각 기온).</p>

<h3>일별 요약</h3>
<p><code>summarize_daily_risk(res)</code> 는 같은 결과를 일 단위로 접는다 &mdash;
<code>date</code>, <code>dailyMaxACCIR</code>, <code>dailySumIR</code>, <code>wetHours</code>, <code>warning</code>.</p>

<h2>4. 출력 ② &mdash; 기상위험도 AIRs</h2>
<pre><code>AIRs = Σ IR(t),  단 AIR(t) &gt; 0.45 인 시각만,  07/01 ~ 08/15</code></pre>
<p>무차원이며 값이 클수록 탄저병 감염에 유리한 기상조건을 뜻한다. 2025 ~ 2026년 265 지점-연도에서
<strong>1.64 ~ 44.56</strong> 범위였다(중앙값 2025년 29.19 / 2026년 26.99).</p>
<pre><code>pa_weather_risk(res)              # 33.373
pa_weather_risk(res, raw = TRUE)  # $AIRs $hours $days $period $ir_thr</code></pre>

<div class="note"><strong>임계 0.45 를 0 으로 두면 안 된다.</strong> 임계가 없으면 모든 IR 이 합산되어
AIR 을 거치지 않게 되고, 그 결과 <strong>6시간 건조 초기화가 계산에서 완전히 사라진다</strong>
(265 지점 전수 대조에서 초기화 유무에 따른 차이가 정확히 0). 즉 임계는 Kang <i>et al.</i> (2010) 의
핵심 규칙을 지표에 살려 두는 장치이며, 함수는 <code>ir_thr = 0</code> 을 오류로 거부한다.
임계값 자체에는 둔감하다 &mdash; 0.4 ~ 0.6 사이 값들의 순위상관은 ρ ≥ 0.996 이다.</div>

<h2>5. 계산 예시 &mdash; 실제 자료</h2>
<p>2025년 Y25O004 지점의 7월 19 ~ 20일. 강우를 동반한 습윤이 이어지며 AIR 이 8.131 까지 쌓이다가,
비가 그친 뒤 <strong>연속 건조 6시간째에 0 으로 초기화</strong>되는 구간이다.</p>
<table>
<tr><th>일시</th><th>기온</th><th>RH</th><th>강우</th><th>wet</th><th>BW (Wt)</th><th>IR</th><th>건조h</th><th>AIR</th><th>집계</th></tr>
@@EP@@
</table>
<figcaption>단위 &mdash; 기온 °C, RH %, 강우 mm, BW·건조h 시간. 주황색 행은 초기화가 일어난 시각(건조 6시간 도달).
「집계」는 그 시각의 IR 이 AIRs 에 더해지는지 여부(AIR &gt; 0.45).
중간 행은 지면상 생략했다.</figcaption>

<div class="note">읽는 법 &mdash; 11시부터 습윤이 끝나 <code>IR = 0</code> 이 되지만 <strong>AIR 은 8.131 을
그대로 유지</strong>한다. 건조시간이 6에 도달하는 16시에 비로소 0 이 된다. 즉 건조가 시작되자마자
지워지는 것이 아니라, 6시간을 버틴 뒤에 초기화된다.</div>

<h2>6. AIR 궤적 &mdash; 반복되는 초기화</h2>
<figure>
  <div class="chartbox">
  <svg viewBox="0 0 @@W@@ @@H@@" role="img" aria-label="AIR 시계열과 집계 대상 시각">
    @@grid@@
    @@xt@@
    <line class="thrline" x1="@@L@@" y1="@@thr@@" x2="@@XR@@" y2="@@thr@@"/>
    <text class="thrlbl" x="@@XRL@@" y="@@thrc@@" text-anchor="start">임계 0.45</text>
    <polyline class="airline" points="@@pts@@"/>
    @@strip@@
    <text class="lbl a" x="@@lx@@" y="@@ly@@" text-anchor="start">AIR</text>
    <text class="lbl b" x="@@L@@" y="@@sy2@@">집계 대상 시각</text>
    <g id="hover" style="display:none">
      <line class="cross" id="hx" y1="@@TOP@@" y2="@@YB@@"/>
      <circle class="dot" id="hd" r="4"/>
    </g>
    <rect id="hit" x="@@L@@" y="@@TOP@@" width="@@pw@@" height="@@ph@@" fill="transparent"/>
  </svg>
  <div class="tip" id="tip"></div>
  </div>
  <figcaption>Y25O004, 2025-07-20 ~ 08-05 (408시간). 세로축 AIR(무차원).
  이 17일 동안만 <strong>17회 초기화</strong>되어, AIR 이 계절 누적값이 아님을 보여준다.
  아래 주황색 띠는 IR 이 AIRs 에 합산되는 시각(AIR &gt; 0.45)이다.</figcaption>
</figure>

<details>
  <summary>표로 보기 (일별 요약)</summary>
  <table>
  <tr><th>날짜</th><th>AIR 최댓값</th><th>습윤시간</th><th>집계 시간</th><th>IR 합</th></tr>
  @@TBL@@
  </table>
  <figcaption>이 17일 구간의 집계 시간 합계 159시간, IR 합계 9.095.
  같은 지점의 07/01 ~ 08/15 전체 AIRs 는 33.373 이다.</figcaption>
</details>

<h2>7. 파라미터</h2>
<table>
<tr><th>인자</th><th>기본값</th><th>내용</th><th>근거</th></tr>
@@PARROWS@@
</table>
<div class="note"><strong>원 모형과 다른 점.</strong> 유효 온도범위, 구동기간, 합산 임계, 정규화 상한은
본 연구에서 추가·설정한 값이다. 반대로 원 모형의 요소 중 <strong>강우 4 mm 초기화</strong>
(Kang <i>et al.</i> 2010), <strong>강우 후 6시간 습윤 연장</strong>(Ahn <i>et al.</i> 2008),
<strong>방제 임계 AIR &gt; 3</strong> 은 AIRs 산출에 쓰지 않는다. 논문 Methods 에 명시가 필요하다.</div>

<h2>8. 사용법</h2>
<pre><code>source("pepperAnthracnoseRisk_v3.R")

# 입력: data_dt_str(YYYYMMDDHHMM), ta, hm, rn_60m 열을 가진 data.frame
w   &lt;- read.csv("hourly_Y25O004.csv")
res &lt;- pepperAnthracnoseRisk3(w)        # ① 시간별 (2,664행 × 14열)

res$ACCIR                                # AIR 시계열
res$warning                              # AIR &gt; 3 경보
summarize_daily_risk(res)                    # 일별 요약

pa_weather_risk(res)                     # ② AIRs           -> 33.373
pa_minmax01(pa_weather_risk(res))        #   0~1 정규화      -> 0.74895
pa_exposure3(res)                        #   위 두 줄을 한 번에

pa_weather_risk_from_csv("hourly_Y25O004.csv")   # 파일에서 바로</code></pre>

<h2>9. 주의사항</h2>
<ul>
<li><strong>두 임계를 섞지 말 것.</strong> <code>warning</code> 의 AIR &gt; 3 은 Ahn <i>et al.</i> (2008) 이
포장시험으로 검증한 방제 경보 임계이고, AIRs 의 0.45 는 지표 산출용 게이트다. AIRs 집계에 임계 3 을 쓰면
통합 결정계수가 0.48 떨어진다.</li>
<li><strong>엽면습윤은 실측이 아니다.</strong> RH ≥ 90 % 를 대리변수로 쓴다. Ahn <i>et al.</i> (2008) 자신도
초록에서 포장 습윤기간 측정의 개선이 필요하다고 지적했다.</li>
<li><strong>0~1 값은 기존 노출값과 분포가 다르다.</strong> min-max 는 선형 변환이라 기존 지표의
양끝 포화 형태를 재현하지 않는다. 두 열을 같은 척도로 비교하거나 바꿔 끼우면 안 된다.</li>
<li><strong>정규화 상한 44.56 은 두 해 공통으로 유지해야 한다.</strong> 연도별 min-max 를 쓰면
연도 간 비교가 불가능해진다.</li>
<li><strong>실제 발병률 예측력은 제한적이다.</strong> 265 지점-연도에서 AIRs 와 관측 피해도의
순위상관은 +0.133, 발생 여부 판별 AUC 는 0.585 ~ 0.610 이다. 발병 여부에는 약한 정보를 갖지만
발병 포장 내 심각도에 대해서는 정보가 없다.</li>
</ul>

<h2>10. 인용</h2>
<p>주 인용은 <strong>Ahn <i>et al.</i> (2008)</strong> 이다. 선형 감염모형
<code>Wt = 25.108 − 0.659 T</code>, 시간별 역수 누적, RH 기반 습윤 판정이 모두 이 논문에 명시되어 있다.
6시간 건조 초기화와 모형의 유도 과정은 <strong>Kang <i>et al.</i> (2010)</strong> 이다.
Kang 논문은 결론에서 선형모형이 비선형보다 열등하다고 보고하므로, 선형식을 쓰는 이 모형의
주 인용으로는 적절하지 않다.</p>
<ul>
<li>Ahn, M.-I., Kang, W.S., Park, E.W., Yun, S.-C. (2008) Validation of an anthracnose forecaster
to schedule fungicide spraying for pepper. <i>Plant Pathology Journal</i> 24(1):46&ndash;51.</li>
<li>Kang, W.S., Yun, S.C., Park, E.W. (2010) Nonlinear regression analysis to determine infection
models of <i>Colletotrichum acutatum</i> causing anthracnose of chili pepper using logistic equation.
<i>Plant Pathology Journal</i> 26(1):17&ndash;24.</li>
</ul>

<footer>
pepperAnthracnoseRisk v3.0 · 의존성 없는 base R 구현 · R 4.3.3 에서 검증<br>
상세 유도·검증 과정은 저장소의 <span class="mono">고추탄저병_예측모형_정립.md</span> 참조.
</footer>

</div>

<script>
(function(){
  var D = @@DATA@@;
  var svg = document.querySelector('svg'), hit = document.getElementById('hit'),
      g = document.getElementById('hover'), hx = document.getElementById('hx'),
      hd = document.getElementById('hd'), tip = document.getElementById('tip');
  if(!svg||!hit) return;
  var L=@@L@@, PW=@@pw@@, TOP=@@TOP@@, PH=@@ph@@, N=D.t.length, YMAX=@@ymax@@;
  function fx(i){ return L + PW*i/(N-1); }
  function fy(v){ return TOP + PH*(1 - v/YMAX); }
  function fmt(s){ return s.slice(4,6)+'/'+s.slice(6,8)+' '+s.slice(8,10)+':00'; }
  function move(ev){
    var r = svg.getBoundingClientRect(), sx = @@W@@ / r.width;
    var px = (ev.clientX - r.left) * sx;
    var i = Math.round((px - L) / PW * (N-1));
    if(i<0) i=0; if(i>N-1) i=N-1;
    g.style.display='';
    hx.setAttribute('x1', fx(i)); hx.setAttribute('x2', fx(i));
    hd.setAttribute('cx', fx(i)); hd.setAttribute('cy', fy(D.air[i]));
    tip.style.opacity=1;
    tip.innerHTML = '<b>'+fmt(D.t[i])+'</b><br>AIR '+D.air[i].toFixed(3)+
                    '<br>'+(D.cnt[i] ? '집계 대상' : '집계 제외');
    var box = tip.getBoundingClientRect();
    var lx = (fx(i)/sx) + 14;
    if(lx + box.width > r.width) lx = (fx(i)/sx) - box.width - 14;
    tip.style.left = lx + 'px';
    tip.style.top  = Math.max(0, (fy(D.air[i])/sx) - 10) + 'px';
  }
  hit.addEventListener('mousemove', move);
  hit.addEventListener('touchmove', function(e){ move(e.touches[0]); e.preventDefault(); }, {passive:false});
  hit.addEventListener('mouseleave', function(){ g.style.display='none'; tip.style.opacity=0; });
})();
</script>
</body>
</html>"""

vals = dict(COLROWS=COLROWS, EP=EP, TBL=TBL, PARROWS=PARROWS,
            W=W, H=H, L=L, TOP=TOP, pw=pw, ph=ph, XR=W-R, YB=TOP+ph,
            grid=grid, xt=xt, pts=pts, strip=strip,
            thr="%.1f" % thr, thrc="%.1f" % (thr+4), XRL=W-R+8,
            lx="%.1f" % (fx(int(np.argmax(AIR)))+11), ly="%.1f" % (fy(max(AIR))+4),
            sy2=sy+21, ymax=ymax, DATA=DATA_JSON)
for k, v in vals.items():
    doc = doc.replace('@@%s@@' % k, str(v))
import re as _re
assert '@@' not in doc, _re.findall(r'@@\w+@@', doc)


io.open('/home/user/pdel_main/Pepper anthracnose model/pepperAnthracnoseRisk_v3_출력설명서.html',
        'w', encoding='utf-8').write(doc)
print('written', len(doc), 'chars')
