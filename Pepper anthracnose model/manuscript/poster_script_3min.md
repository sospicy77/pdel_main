# 3-Minute Poster Script
**Starting fungicide protection when inoculum arrives, not when the calendar says**

*Spoken text ≈ 460 words. At 150–160 words/min this runs 2:55–3:05.*
*Bracketed lines are delivery notes, not spoken. 괄호는 말하지 않는 지시문입니다.*

---

### [0:00] Open — the puzzle *(제목 옆에 서서, 포스터를 아직 가리키지 말 것)*

A Korean pepper grower sprays for anthracnose **eight times before mid-August**,
and keeps going into September. They start in **May**. The disease doesn't
appear until **July**.

So why May? Because nobody has told them when to start. When you don't know,
you start early.

---

### [0:20] What we did *(Fig. 1A 쪽으로 손을 옮기며)*

We asked what if protection began when the weather said inoculum had arrived.

So we added **one rule** to an hourly infection model. Don't start until two
things are true: **560 degree-days** accumulated since transplanting, **and**
two rains of **ten millimetres or more** within a fortnight.

Heat builds the inoculum. Rain splashes it onto the fruit.

We derived it on **eighteen unsprayed plots** — that turns out to matter.

---

### [0:50] Result 1 — half the sprays *(Fig. 2 를 손바닥으로 짚으며)*

Then we applied it, **unchanged**, to 179 commercial farms over two seasons —
fourteen hundred and twenty sprays recorded up to mid-August.

**Seven hundred and thirty-seven of them fell before the rule's start date** —
half the recorded programme. The median farm drops from eight to under four.

And look where they come from. *(월별 막대를 왼쪽부터 쓸어 가리키며)*
Every single May spray. Ninety-eight percent of June. Almost nothing in July.

---

### [1:20] Result 2 — they were doing nothing *(Fig. 3)*

The obvious objection is that those sprays were protecting something.

They weren't. We checked three ways, in each season separately. Farms that
sprayed more early had **no less disease**, **no later onset**, and **no lower
chance** of getting it. The pooled correlation with severity is zero.

Five farms sprayed nothing before July. One got anthracnose.

---

### [1:50] Result 3 — why not just pick a date? *(Fig. 1B 곡선을 따라 손가락을 내리며)*

Second objection — why not simply say "start the first of July"?

Because you can always save more by starting later. The question is what you're
risking. So we **fixed the risk** — the worst-case margin at any farm — and
compared.

At the model's own safety level, the best possible calendar avoids **634**
applications. The model avoids **737**. A hundred more, at the same risk.

Why? A calendar gives every farm **one** date, so it must be pulled back for the
earliest farm in the worst season. Everyone pays for that farm. The model reads
**each farm's own** weather.

---

### [2:30] The twist — rainfall is the whole thing *(Fig. 1B 의 보라색 마커를 짚으며)*

One more result, and it surprised us. Remove the rainfall term and the advantage
nearly **vanishes**.

2026 was warmer and drier. The full rule started **eight days later**, matching
the later disease. A heat-only rule started **two days earlier** — wrong
direction.

And the twist: had we derived this on **sprayed** farms, the screen would have
chosen exactly that failing rule. Fungicide delays observed onset, so the
rainfall term stops earning its place.

---

### [2:50] Close *(한 걸음 물러서며, 청중과 눈 맞춤)*

The rule never started late. Ninety-five farm-seasons, **zero** failures.

Half the sprays, no more disease, and a start date that moves with the season.

---
---

## 30-second version *(복도에서 붙잡혔을 때)*

Korean pepper growers spray eight times a season and start in May, but
anthracnose doesn't arrive until July. We added one rule to an infection model —
wait for 560 degree-days **and** two 10-mm rains in a fortnight. On 179 farms
that removes **737 sprays — half of everything recorded to mid-August**, almost
all of it May and June — and those sprays had no measurable effect on disease.
At the same safety level the best fixed calendar date avoids only 634, and the
rule never started late.

---

## Likely questions *(예상 질문)*

**"Aren't those May–June sprays for other diseases?"**
Probably some are — *Phytophthora* and bacterial spot are sprayed in the same
window, and protectants are multi-purpose. Our survey has no month × mode-of-action
cross-tab, so we cannot separate them. That is why we report the 737 as
*anthracnose-attributable opportunity*, not a net saving. **이건 먼저 인정하고 들어가세요.**

**"Only 18 plots to derive the rule?"**
Yes, and that is the main limitation. But the 179 validation farms share **no**
farm with the derivation set, and the rule was never re-tuned. The plateau was
40 near-equivalent rules wide, so we took an interpretable one rather than the
single best.

**"Your worst-case margin is 3 days — shorter than the incubation period."**
Correct. Two answers. *D*~inoc~ uses only accumulated temperature and past
rainfall, so it can be issued from a **seven-day forecast** — the grower's
preparation time is longer than the margin. And if you want more margin, take it
as **lead time**, not by re-tuning: a 7-day lead still beats the calendar by 6.1
points, whereas re-tuning to the same margin drops to 1.4 and reverses the
seasonal response.

**"But Colletotrichum latently infects leaves in May–June and moves to fruit in July."**
That pathway is real — quiescent infection of young chilli leaves, activated at
senescence, is described for *C. truncatum* (Ranathunge et al. 2012; De Silva et
al. 2017). We are not contradicting it. We tested its **operational prediction**:
if early sprays protect those leaves, farms spraying more in May–June should have
less fruit disease in August. Across 179 farms, no relationship at all. Either
foliar latency contributes little relative to splash from soil and debris, or the
sprays did not reach the tissue — many growers use **curative systemics** here,
believing the expensive product protects better. We cannot separate those without
tissue assays. **이 질문이 제일 날카로우니 준비해 두세요.**

**"Did richer farms spray more?" / confounding**
We tested early spraying against continuous cropping, previous-season
anthracnose, weed mat, seasonal weather risk, transplanting date and cultivar
resistance. All *P* ≥ 0.11. One association was real: farms with an earlier
*D*~inoc~ sprayed more — risk, not wealth, and it runs *against* our null result.

**"Your season stops on 15 August — growers spray into September."**
Correct, and it matters for the percentage, not the count. The survey closed
with the disease assessment, so the August figure covers 15 days. Every avoided
application falls in late June or early July, well inside the window, so **737 is
complete**; 51.9% is an upper bound and would be nearer a third against a full
season. That is why the calendar comparison is given in applications — 737
against 634 — which the truncation does not touch. **이 질문도 먼저 인정하세요.**

**"Will this work in a wet year?"**
Unknown, and we say so. 2025 and 2026 were wet and dry relative to each other,
but a third season — wetter than 2025 — is where the rainfall term would be
tested hardest.
