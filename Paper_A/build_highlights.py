"""build_highlights.py — 从 manuscript.md 的 Highlights 节生成 AS 投稿要求的独立文件。

用法：python build_highlights.py [src.md] [out.docx]
Agricultural Systems：Highlights 须作为单独的可编辑文件上传，3–5 条、每条 ≤85 字符（含空格）。
"""
import os
import sys
import re
from docx import Document
from docx.shared import Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH

HERE = os.path.dirname(os.path.abspath(__file__))
src = os.path.join(HERE, sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, "manuscript.md")
out = os.path.join(HERE, sys.argv[2]) if len(sys.argv) > 2 else os.path.join(HERE, "Highlights.docx")

t = open(src, encoding="utf-8").read()
sec = t.split("## Highlights")[1].split("## Abstract")[0]
bullets = [l[2:].strip() for l in sec.strip().split("\n") if l.strip().startswith("- ")]
assert 3 <= len(bullets) <= 5, f"Highlights 应为 3–5 条，当前 {len(bullets)} 条"
for b in bullets:
    assert len(b) <= 85, f"超过 85 字符（{len(b)}）：{b}"

d = Document()
st = d.styles["Normal"]
st.font.name = "Times New Roman"
st.font.size = Pt(11)

h = d.add_paragraph()
r = h.add_run("Highlights")
r.bold = True
r.font.size = Pt(13)

for b in bullets:
    p = d.add_paragraph(style="List Bullet")
    p.add_run(b)

d.save(out)
print(f"saved {out}: {len(bullets)} bullets, max {max(len(b) for b in bullets)} chars")
