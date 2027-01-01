#!/usr/bin/env python3
"""Build submission-template.docx, the --reference-doc used by build.sh.

Starts from pandoc's own default reference document and applies the manuscript
formatting a review copy is normally expected to use: A4, 2.5 cm margins,
Times New Roman 12 pt, double line spacing, continuous line numbering and
page numbers centred in the footer.

Regenerate with:  python3 make-template.py
Change a setting by editing the constants below, not the .docx.
"""
import re, shutil, subprocess, sys, tempfile, zipfile
from pathlib import Path

FONT = "Times New Roman"
SIZE_HALF_POINTS = "24"   # 12 pt
LINE_TWIPS = "480"        # 240 = single, 480 = double
PAGE_W, PAGE_H = "11906", "16838"   # A4 portrait, twips
MARGIN = "1418"           # 2.5 cm, twips

HERE = Path(__file__).resolve().parent
OUT = HERE / "submission-template.docx"

SECTPR = (
    '<w:sectPr>'
    '<w:footerReference w:type="default" r:id="rIdFooter1"/>'
    f'<w:pgSz w:w="{PAGE_W}" w:h="{PAGE_H}"/>'
    f'<w:pgMar w:top="{MARGIN}" w:right="{MARGIN}" w:bottom="{MARGIN}" w:left="{MARGIN}"'
    ' w:header="708" w:footer="708" w:gutter="0"/>'
    '<w:lnNumType w:countBy="1" w:restart="continuous" w:distance="360"/>'
    '</w:sectPr>'
)

FOOTER = (
    '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
    '<w:ftr xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
    '<w:p><w:pPr><w:jc w:val="center"/><w:spacing w:after="0" w:line="240"'
    ' w:lineRule="auto"/></w:pPr>'
    '<w:r><w:fldChar w:fldCharType="begin"/></w:r>'
    '<w:r><w:instrText xml:space="preserve"> PAGE </w:instrText></w:r>'
    '<w:r><w:fldChar w:fldCharType="separate"/></w:r>'
    '<w:r><w:t>1</w:t></w:r>'
    '<w:r><w:fldChar w:fldCharType="end"/></w:r>'
    '</w:p></w:ftr>'
)

RFONTS = f'<w:rFonts w:ascii="{FONT}" w:hAnsi="{FONT}" w:eastAsia="{FONT}" w:cs="{FONT}"/>'


def main() -> int:
    base = subprocess.run(
        ["pandoc", "--print-default-data-file", "reference.docx"],
        capture_output=True, check=True).stdout
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "base.docx"
        src.write_bytes(base)
        with zipfile.ZipFile(src) as z:
            parts = {n: z.read(n) for n in z.namelist()}

    # Fonts and spacing: every rFonts element becomes the chosen font, and the
    # document defaults carry the size and the double line spacing.
    styles = parts["word/styles.xml"].decode("utf-8")
    styles = re.sub(r"<w:rFonts\b[^>]*/>", RFONTS, styles)
    styles = styles.replace(
        '<w:sz w:val="24" />', f'<w:sz w:val="{SIZE_HALF_POINTS}" />', 1)
    styles = styles.replace(
        '<w:szCs w:val="24" />', f'<w:szCs w:val="{SIZE_HALF_POINTS}" />', 1)
    styles = styles.replace(
        '<w:pPr>\n        <w:spacing w:after="200" />\n      </w:pPr>',
        f'<w:pPr><w:spacing w:after="0" w:line="{LINE_TWIPS}"'
        ' w:lineRule="auto"/></w:pPr>')
    if f'w:line="{LINE_TWIPS}"' not in styles:
        print("error: could not set the default line spacing", file=sys.stderr)
        return 1
    parts["word/styles.xml"] = styles.encode("utf-8")

    # Page setup, line numbering and the footer reference.
    doc = parts["word/document.xml"].decode("utf-8")
    if "<w:sectPr />" not in doc:
        print("error: no empty sectPr to replace", file=sys.stderr)
        return 1
    parts["word/document.xml"] = doc.replace("<w:sectPr />", SECTPR).encode("utf-8")

    parts["word/footer1.xml"] = FOOTER.encode("utf-8")
    rels = parts["word/_rels/document.xml.rels"].decode("utf-8")
    parts["word/_rels/document.xml.rels"] = rels.replace(
        "</Relationships>",
        '<Relationship Id="rIdFooter1" Target="footer1.xml" Type='
        '"http://schemas.openxmlformats.org/officeDocument/2006/relationships/footer"'
        "/></Relationships>").encode("utf-8")
    ct = parts["[Content_Types].xml"].decode("utf-8")
    parts["[Content_Types].xml"] = ct.replace(
        "</Types>",
        '<Override PartName="/word/footer1.xml" ContentType="application/vnd.'
        'openxmlformats-officedocument.wordprocessingml.footer+xml"/></Types>'
    ).encode("utf-8")

    with zipfile.ZipFile(OUT, "w", zipfile.ZIP_DEFLATED) as z:
        for name, data in parts.items():
            z.writestr(name, data)
    print(f"built: {OUT.name}  ({FONT} {int(SIZE_HALF_POINTS)//2} pt, "
          f"line {LINE_TWIPS}, A4, margins {MARGIN} twips, line numbers on)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
