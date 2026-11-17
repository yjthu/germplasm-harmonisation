"""build_docx.py — 把 manuscript.md 转成投稿用的 .docx（含图表）。

用法：
    python build_docx.py                          # manuscript.md -> Manuscript_A.docx（含图）
    python build_docx.py <src.md> <out.docx>      # 任意 md -> docx；无 "## Figure captions" 段则不插图
"""
import os
import sys
import io
import re
import docx
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, 'manuscript.md')
OUT = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.join(HERE, 'Manuscript_A.docx')
FIGS = ['Fig1_valley.png', 'Fig2_channels.png', 'Fig3_robust.png',
        'Fig4_map.png', 'Fig5_sequencing.png', 'Fig6_cost.png']
FIGDIR = os.path.dirname(HERE)

doc = docx.Document()
for s in doc.sections:
    s.top_margin = s.bottom_margin = Inches(1.0)
    s.left_margin = s.right_margin = Inches(1.0)

st = doc.styles['Normal']
st.font.name = 'Times New Roman'
st.font.size = Pt(11)
st.paragraph_format.space_after = Pt(6)
st.paragraph_format.line_spacing = 1.35


PROT = '\x00'   # 转义星号 \* 先换成哨兵，避免被当成斜体定界符

# 数学上下标：X_{abc} / X^{abc} 带花括号；X_ab / X^ab 取 1–3 个字母数字希腊字符。
# 代码名（run_A.py 等）一律在反引号里，由上方 token 分支拦截，不会走到这里。
SCRIPT = re.compile(r'_\{([^{}]*)\}|\^\{([^{}]*)\}'
                    r'|_([A-Za-z0-9α-ωΑ-Ωϕ]{1,3})(?![A-Za-z0-9α-ωΑ-Ωϕ])'
                    r'|\^([A-Za-z0-9]{1,2})(?![A-Za-z0-9])')


def _emit(p, s, bold=False, italic=False):
    """把含 _/^ 记号的纯文本写成 base + 真上下标 run。"""
    pos = 0
    for m in SCRIPT.finditer(s):
        if m.start() > pos:
            r = p.add_run(s[pos:m.start()])
            r.bold, r.italic = bold, italic
        content = m.group(1) or m.group(2) or m.group(3) or m.group(4)
        r = p.add_run(content)
        r.bold, r.italic = bold, italic
        r.font.subscript = bool(m.group(1) or m.group(3))
        r.font.superscript = bool(m.group(2) or m.group(4))
        pos = m.end()
    if pos < len(s):
        r = p.add_run(s[pos:])
        r.bold, r.italic = bold, italic


def add_runs(p, text):
    """处理 **bold**、*italic*、^sup^、`code`、X_sub / X^sup 与转义的 \\*。"""
    text = text.replace('\\*', PROT)
    tokens = re.split(r'(\*\*[^*]+\*\*|(?<!\w)\*[^*\n]{1,600}\*(?!\w)'
                      r'|\^[^^\s_]{1,12}\^|`[^`]+`)', text)
    for tk in tokens:
        if not tk:
            continue
        if tk.startswith('**') and tk.endswith('**') and len(tk) > 4:
            _emit(p, tk[2:-2].replace(PROT, '*'), bold=True)
        elif tk.startswith('`') and tk.endswith('`') and len(tk) > 2:
            r = p.add_run(tk[1:-1].replace(PROT, '*'))
            r.font.name = 'Courier New'
            r.font.size = Pt(9.5)
        elif tk.startswith('*') and tk.endswith('*') and len(tk) > 2:
            _emit(p, tk[1:-1].replace(PROT, '*'), italic=True)
        elif tk.startswith('^') and tk.endswith('^') and len(tk) > 2:
            r = p.add_run(tk[1:-1].replace(PROT, '*'))
            r.font.superscript = True
        else:
            _emit(p, tk.replace(PROT, '*'))


def _rule(tag, sz):
    """一条表格线；sz = 0 表示无线（单位 1/8 pt）。"""
    el = OxmlElement('w:' + tag)
    el.set(qn('w:val'), 'single' if sz else 'none')
    el.set(qn('w:sz'), str(sz))
    el.set(qn('w:space'), '0')
    el.set(qn('w:color'), '000000')
    return el


def _three_line(t):
    """三线表：顶线、表头下线、底线，去掉全部竖线与内部横线。"""
    tblPr = t._tbl.tblPr
    for old in tblPr.findall(qn('w:tblBorders')):
        tblPr.remove(old)
    b = OxmlElement('w:tblBorders')
    for tag, sz in (('top', 14), ('left', 0), ('bottom', 14),
                    ('right', 0), ('insideH', 0), ('insideV', 0)):
        b.append(_rule(tag, sz))
    tblPr.append(b)
    for c in t.rows[0].cells:
        tcPr = c._tc.get_or_add_tcPr()
        for old in tcPr.findall(qn('w:tcBorders')):
            tcPr.remove(old)
        tb = OxmlElement('w:tcBorders')
        tb.append(_rule('bottom', 7))
        tcPr.append(tb)


def flush_table(rows):
    if not rows:
        return
    ncol = max(len(r) for r in rows)
    t = doc.add_table(rows=len(rows), cols=ncol)
    t.style = doc.styles['Table Grid']
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    t.autofit = True
    for i, row in enumerate(rows):
        for j in range(ncol):
            cell = t.cell(i, j)
            cell.text = ''
            para = cell.paragraphs[0]
            para.paragraph_format.space_before = Pt(2)
            para.paragraph_format.space_after = Pt(2)
            para.paragraph_format.line_spacing = 1.0
            add_runs(para, row[j] if j < len(row) else '')
            for r in para.runs:
                r.font.size = Pt(8.5)
                if i == 0:
                    r.bold = True
    _three_line(t)
    # 表头跨页重复，行内不断页
    for i, row in enumerate(t.rows):
        trPr = row._tr.get_or_add_trPr()
        cant = OxmlElement('w:cantSplit')
        trPr.append(cant)
        if i == 0:
            hdr = OxmlElement('w:tblHeader')
            trPr.append(hdr)
    doc.add_paragraph()


# 图注从源 md 的 "## Figure captions" 段读取，并在正文锚点处直接插入图片与图注
_raw = io.open(SRC, encoding='utf-8').read()
CAPS = []
if '## Figure captions' in _raw:
    _blk = _raw.split('## Figure captions')[1]
    CAPS = [' '.join(b.split()) for b in _blk.split('\n\n')
            if b.strip().startswith('**Fig.')]
    assert len(CAPS) == len(FIGS), (len(CAPS), len(FIGS))

INSERTED = []


def add_figure(n):
    """在当前文字流里插入第 n 张图与其图注。"""
    path = os.path.join(FIGDIR, FIGS[n - 1])
    assert os.path.exists(path), path
    doc.add_picture(path, width=Inches(6.3))
    pic = doc.paragraphs[-1]
    pic.alignment = WD_ALIGN_PARAGRAPH.CENTER
    pic.paragraph_format.space_before = Pt(10)
    pic.paragraph_format.space_after = Pt(4)
    pic.paragraph_format.keep_with_next = True   # 图与图注不分页
    p = doc.add_paragraph()
    p.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p.paragraph_format.space_after = Pt(16)
    add_runs(p, CAPS[n - 1])
    for rr in p.runs:
        rr.font.size = Pt(9)
    INSERTED.append(n)


lines = open(SRC, encoding='utf-8').read().split('\n')
buf, tbl = [], []


def flush_par():
    global buf
    if not buf:
        return
    items = [x.strip() for x in buf]
    buf = []
    # 逐条列表（Highlights）：每行一条，不合并成一段
    if len(items) > 1 and all(x.startswith('- ') for x in items):
        for it in items:
            p = doc.add_paragraph(style='List Bullet')
            p.paragraph_format.space_after = Pt(2)
            add_runs(p, it[2:].strip())
        return
    text = ' '.join(items).strip()
    if not text:
        return
    p = doc.add_paragraph()
    p.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    add_runs(p, text)


for ln in lines:
    s = ln.rstrip()
    m = re.match(r'^<!--FIG (\d)-->$', s.strip())
    if m:
        flush_par()
        if tbl:
            flush_table(tbl)
            tbl = []
        add_figure(int(m.group(1)))
        continue
    # 末尾的 "Figure captions" 清单本身不进 docx：图注已随图插入正文
    if s.startswith('## Figure captions'):
        flush_par()
        if tbl:
            flush_table(tbl)
            tbl = []
        break
    # Markdown 水平线不进 docx（标题已经分隔了章节，留着只会变成一行 "---"）
    if s.strip() in ('---', '***', '___'):
        flush_par()
        continue
    if s.startswith('|'):
        flush_par()
        cells = [c.strip() for c in s.strip('|').split('|')]
        if all(re.fullmatch(r':?-{2,}:?', c) for c in cells if c):
            continue
        tbl.append(cells)
        continue
    if tbl:
        flush_table(tbl)
        tbl = []
    if not s.strip():
        flush_par()
        continue
    m = re.match(r'^(#{1,3})\s+(.*)$', s)
    if m:
        flush_par()
        lvl, txt = len(m.group(1)), m.group(2)
        if lvl == 1:
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(10)
            r = p.add_run(txt); r.bold = True; r.font.size = Pt(16)
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        else:
            h = doc.add_heading(level=1 if lvl == 2 else 2)
            h.paragraph_format.space_before = Pt(12)
            h.paragraph_format.space_after = Pt(4)
            r = h.add_run(txt)
            r.font.size = Pt(12 if lvl == 2 else 10.5)
            r.font.color.rgb = RGBColor(0, 0, 0)
            r.bold = True
        continue
    buf.append(s)

flush_par()
if tbl:
    flush_table(tbl)

if CAPS:
    assert len(INSERTED) == len(FIGS), ('figures inserted', INSERTED)
doc.save(OUT)
print('saved', OUT, 'figures inline:', INSERTED)
