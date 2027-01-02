"""투고용 Word 파일 생성.

앞선 Plant Disease 투고본(Soil moisture device manuscript)의 서식을 따른다:
A4, 연속 줄번호(countBy=1), 쪽 머리글. APS 체크리스트에 맞춰 Arial 12 pt,
더블 스페이스.

  build_docx.py  ->  Pepper_anthracnose_manuscript_v1.docx
                     Pepper_anthracnose_eXtras_v1.docx
                     Pepper_anthracnose_covering_letter_v1.docx
"""
import re, io, os
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.enum.section import WD_SECTION
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

HERE = os.path.dirname(os.path.abspath(__file__))
FIRST_AUTHOR = "Jeong"          # 제1저자 Wonjae Jeong
JOURNAL = "Plant Disease"


# ── 문서 기본 틀 ───────────────────────────────────────────────────────────
def new_doc(line_numbers=True, double=True, header=True):
    d = Document()
    st = d.styles['Normal']
    st.font.name = 'Arial'
    st.font.size = Pt(12)
    st.element.rPr.rFonts.set(qn('w:eastAsia'), 'Arial')
    pf = st.paragraph_format
    pf.space_after = Pt(0)
    if double:
        pf.line_spacing_rule = WD_LINE_SPACING.DOUBLE

    sec = d.sections[0]
    sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)      # A4
    for m in ('top_margin', 'bottom_margin', 'left_margin', 'right_margin'):
        setattr(sec, m, Cm(2.5))

    if line_numbers:
        ln = OxmlElement('w:lnNumType')
        ln.set(qn('w:countBy'), '1')
        ln.set(qn('w:restart'), 'continuous')
        sec._sectPr.append(ln)

    if header:
        p = sec.header.paragraphs[0]
        p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
        r = p.add_run('%s   ' % FIRST_AUTHOR)
        r.font.name, r.font.size = 'Arial', Pt(10)
        fld = OxmlElement('w:fldSimple')            # 쪽번호
        fld.set(qn('w:instr'), 'PAGE')
        p._p.append(fld)
        r2 = p.add_run('   %s' % JOURNAL)
        r2.font.name, r2.font.size = 'Arial', Pt(10)
    return d


# ── 인라인 마크업: **굵게** *기울임* ^위첨자^ ~아래첨자~ ───────────────────
TOKEN = re.compile(r'(\*\*.+?\*\*|\*.+?\*|\^[^^\s]+\^|~[^~\s]+~)')


def add_runs(p, text):
    for tok in TOKEN.split(text):
        if not tok:
            continue
        if tok.startswith('**') and tok.endswith('**'):
            r = p.add_run(tok[2:-2]); r.bold = True
        elif tok.startswith('*') and tok.endswith('*') and len(tok) > 2:
            r = p.add_run(tok[1:-1]); r.italic = True
        elif tok.startswith('^') and tok.endswith('^'):
            r = p.add_run(tok[1:-1]); r.font.superscript = True
        elif tok.startswith('~') and tok.endswith('~'):
            r = p.add_run(tok[1:-1]); r.font.subscript = True
        else:
            p.add_run(tok.replace('\\*', '*'))


def para(d, text, *, bold=False, size=12, align=None, space_after=0,
         double=True, italic=False):
    p = d.add_paragraph()
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.line_spacing_rule = (
        WD_LINE_SPACING.DOUBLE if double else WD_LINE_SPACING.SINGLE)
    if align is not None:
        p.alignment = align
    add_runs(p, text)
    for r in p.runs:
        r.font.name, r.font.size = 'Arial', Pt(size)
        if bold:
            r.bold = True
        if italic:
            r.italic = True
    return p


def add_table(d, rows):
    """rows: 파이프 표의 행 리스트 (구분선 제외). 첫 행이 머리."""
    cols = len(rows[0])
    t = d.add_table(rows=0, cols=cols)
    t.style = 'Table Grid'
    for i, row in enumerate(rows):
        cells = t.add_row().cells
        for c, txt in zip(cells, row):
            c.paragraphs[0].text = ''
            pp = c.paragraphs[0]
            pp.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
            pp.paragraph_format.space_after = Pt(0)
            add_runs(pp, txt)
            for r in pp.runs:
                r.font.name, r.font.size = 'Arial', Pt(10)
                if i == 0:
                    r.bold = True
    d.add_paragraph()


# ── 본문 원고 ──────────────────────────────────────────────────────────────
def build_manuscript():
    src = io.open(os.path.join(HERE, 'manuscript_draft.md'),
                  encoding='utf-8').read()
    d = new_doc()
    lines = src.split('\n')
    i, tbuf = 0, []

    def flush_table():
        nonlocal tbuf
        if tbuf:
            rows = [[c.strip() for c in r.strip().strip('|').split('|')]
                    for r in tbuf
                    if not re.match(r'^\s*\|[\s:|-]+\|\s*$', r)]
            rows = [r for r in rows if any(c for c in r)]
            if rows:
                add_table(d, rows)
            tbuf = []

    while i < len(lines):
        ln = lines[i]
        if ln.lstrip().startswith('|'):
            tbuf.append(ln); i += 1; continue
        flush_table()

        if ln.startswith('# '):
            para(d, ln[2:], bold=True, size=14, space_after=12)
        elif ln.startswith('### '):
            para(d, ln[4:], bold=True, space_after=6)
        elif ln.startswith('## '):
            h = ln[3:]
            if h in ('Literature Cited', 'Tables', 'Figure captions'):
                d.add_page_break()
            para(d, h, bold=True, size=13, space_after=6)
        elif ln.strip() == '---':
            pass
        elif ln.strip():
            para(d, ln.strip(), space_after=0)
        i += 1
    flush_table()

    # 그림 — 초기 투고용으로 끝에 붙인다
    d.add_page_break()
    para(d, 'Figures', bold=True, size=13, space_after=6)
    for n in (1, 2, 3):
        p = d.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.add_run().add_picture(os.path.join(HERE, 'Fig%d.png' % n),
                                width=Cm(16))
        para(d, 'Fig. %d.' % n, bold=True, align=WD_ALIGN_PARAGRAPH.CENTER,
             space_after=12)

    out = os.path.join(HERE, 'Pepper_anthracnose_manuscript_v1.docx')
    d.save(out)
    return out


# ── e-Xtra (보충자료) ──────────────────────────────────────────────────────
HEAD = [
    'Deferring the Start of the Spray Season for Pepper Anthracnose: '
    'An Inoculum-Availability Rule, Its Safety Margin, and the Applications It Removes',
    '',
    'Wonjae Jeong^1^, Noh-Hyun Lee^1^, Jeong-Hyeon Byeon^1^, Dong-been Cho^1^, Hana Cho^1^, '
    'Juhyeong Han^1^, Min Son^1^, Eun-Taek Hwang^1^, Kwang-Hyung Kim^1,2,3,4^*',
    '^1^ Department of Agricultural Biotechnology, Seoul National University, Seoul, '
    'Republic of Korea',
    '^2^ Department of Agricultural Biology and Chemistry, Seoul National University, '
    'Seoul, Republic of Korea',
    '^3^ Research Institute of Agriculture and Life Sciences, Seoul National University, '
    'Seoul, Republic of Korea',
    '^4^ Plant Health Center, Seoul National University, Seoul 08826, Republic of Korea',
    '',
    '*Corresponding author: Kwang-Hyung Kim',
    'Phone: +82-2-880-4672; E-mail: sospicy77@snu.ac.kr',
]

S1 = [['Applications assumed after 15 August', 'Season total', 'Avoided', 'Saving (%)'],
      ['0 (as recorded)', '1,420', '737', '51.9'],
      ['194 (a second half-August)', '1,614', '737', '45.7'],
      ['400', '1,820', '737', '40.5'],
      ['600', '2,020', '737', '36.5'],
      ['800 (July rate to end September)', '2,220', '737', '33.2']]

S2 = [['Assumed reporting delay (d)', 'Failures', 'Failure rate (%)',
       'Minimum margin (d)', 'Median margin (d)'],
      ['0', '0', '0.0', '+3', '+25'],
      ['1', '0', '0.0', '+2', '+24'],
      ['2', '0', '0.0', '+1', '+23'],
      ['3', '0', '0.0', '0', '+22'],
      ['4', '1', '1.1', '−1', '+21'],
      ['5', '1', '1.1', '−2', '+20'],
      ['6', '1', '1.1', '−3', '+19'],
      ['7', '6', '6.3', '−4', '+18']]


def build_extras():
    d = new_doc(line_numbers=False)
    para(d, HEAD[0], bold=True, size=14, space_after=12)
    for ln in HEAD[2:]:
        para(d, ln, space_after=0, double=False)
    d.add_paragraph()

    para(d, 'Supplementary Table S1. Sensitivity of the saving to applications made '
            'after the survey closed. The survey recorded applications only to 15 '
            'August, whereas growers commonly spray into September. The number of '
            'applications avoided is unaffected, because every avoided application '
            'falls before *D*~inoc~ in late June or July; only the percentage changes.',
         space_after=6, double=False)
    add_table(d, S1)

    para(d, 'Supplementary Table S2. Safety margin of *D*~inoc~ under assumed reporting '
            'delay, 95 farm-seasons with a recorded onset date. Survey onset dates '
            'record when a lesion was found rather than when it appeared; each row '
            'shifts the assumed true onset earlier by the stated number of days. A '
            'failure is a farm-season at which *D*~inoc~ falls on or after onset.',
         space_after=6, double=False)
    add_table(d, S2)

    out = os.path.join(HERE, 'Pepper_anthracnose_eXtras_v1.docx')
    d.save(out)
    return out


# ── 커버레터 ───────────────────────────────────────────────────────────────
LETTER = """Manuscript Submission to Plant Disease

[date]

Dear Editor,

We are pleased to submit our manuscript entitled "Deferring the Start of the Spray Season for Pepper Anthracnose: An Inoculum-Availability Rule, Its Safety Margin, and the Applications It Removes" for consideration as a Research Article in Plant Disease.

Weather-driven forecasters for pepper anthracnose tell growers when conditions favour infection, but not when the spray season should begin. Korean growers start within weeks of transplanting, and a forecaster switched on at that point inherits the problem, because early-season weather is frequently conducive before inoculum has been delivered to a crop that as yet carries no fruit. We therefore asked what is gained by deferring the start of protection to a weather-derived date, and added a single gating rule to an hourly infection model: the season begins when accumulated heat since transplanting reaches 560 degree-days and two daily rainfalls of at least 10 mm have fallen within the preceding 14 days.

The rule was derived on 18 unsprayed observation plots, with no sprayed farm and no application count entering the derivation, and was then applied unchanged to 179 commercial farms surveyed in 2025 and 2026. Beginning protection at the inoculum-availability date would have removed 737 of the 1,420 applications recorded to the survey's close on 15 August, and the date preceded observed onset at all 95 farm-seasons with an onset record. Three independent tests found no association between May and June application number and fruit severity, onset date or disease occurrence, so the removed applications show no measurable benefit. At matched safety margin the rule avoided 737 applications against 634 for the best fixed calendar date, and the advantage rests entirely on the rainfall term: a thermal-only rule, indistinguishable on the derivation plots, moved earlier rather than later in the drier season.

We believe this manuscript is well suited to Plant Disease because it addresses the practical scheduling of disease control. The rule asks a grower to delay starting rather than to act on a day they would not otherwise have acted, which is an unusually low barrier to adoption, and it can be evaluated against a grower's own records. We also report, as a caution for others building rules of this kind, that buying safety margin by re-tuning a conjunctive rule's thresholds destroys the seasonal response that distinguishes it from a calendar, whereas applying a fixed lead time does not.

This manuscript has not been published elsewhere and is not under consideration by any other journal. All authors have approved the submission and declare no conflicts of interest.

Thank you for your consideration.

Sincerely,

Kwang-Hyung Kim
Seoul National University
1 Gwanak-ro, Gwanak-gu, Seoul 08826, Republic of Korea
Phone: +82-2-880-4672
E-mail: sospicy77@snu.ac.kr"""


def build_letter():
    d = new_doc(line_numbers=False, double=False, header=False)
    for i, ln in enumerate(LETTER.split('\n')):
        if i == 0:
            para(d, ln, bold=True, size=13, align=WD_ALIGN_PARAGRAPH.CENTER,
                 space_after=12, double=False)
        else:
            para(d, ln, space_after=10, double=False)
    out = os.path.join(HERE, 'Pepper_anthracnose_covering_letter_v1.docx')
    d.save(out)
    return out


if __name__ == '__main__':
    for fn in (build_manuscript, build_extras, build_letter):
        p = fn()
        print('%-46s %6.1f KB' % (os.path.basename(p),
                                  os.path.getsize(p) / 1024))
