from __future__ import annotations

import re
from pathlib import Path

from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.style import WD_STYLE_TYPE
from docx.enum.table import WD_ALIGN_VERTICAL, WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK, WD_LINE_SPACING
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "组会" / "20261123_PE超薄膜实验推进方案.md"
OUTPUT = ROOT / "组会" / "20261123_PE超薄膜实验推进方案_合并优化版.docx"

NAVY = "17365D"
BLUE = "2F5597"
LIGHT_BLUE = "D9EAF7"
PALE_BLUE = "EEF4F9"
LIGHT_GRAY = "F2F2F2"
MID_GRAY = "B7C3D0"
TEXT = RGBColor(31, 31, 31)


def set_cell_shading(cell, fill: str) -> None:
    tc_pr = cell._tc.get_or_add_tcPr()
    shd = tc_pr.find(qn("w:shd"))
    if shd is None:
        shd = OxmlElement("w:shd")
        tc_pr.append(shd)
    shd.set(qn("w:fill"), fill)


def set_cell_margins(cell, top=90, start=90, bottom=90, end=90) -> None:
    tc = cell._tc
    tc_pr = tc.get_or_add_tcPr()
    tc_mar = tc_pr.first_child_found_in("w:tcMar")
    if tc_mar is None:
        tc_mar = OxmlElement("w:tcMar")
        tc_pr.append(tc_mar)
    for name, value in (("top", top), ("start", start), ("bottom", bottom), ("end", end)):
        node = tc_mar.find(qn(f"w:{name}"))
        if node is None:
            node = OxmlElement(f"w:{name}")
            tc_mar.append(node)
        node.set(qn("w:w"), str(value))
        node.set(qn("w:type"), "dxa")


def set_repeat_table_header(row) -> None:
    tr_pr = row._tr.get_or_add_trPr()
    tbl_header = OxmlElement("w:tblHeader")
    tbl_header.set(qn("w:val"), "true")
    tr_pr.append(tbl_header)


def keep_row_together(row) -> None:
    tr_pr = row._tr.get_or_add_trPr()
    cant_split = OxmlElement("w:cantSplit")
    tr_pr.append(cant_split)


def set_table_borders(table, color=MID_GRAY, size="6") -> None:
    tbl_pr = table._tbl.tblPr
    borders = tbl_pr.first_child_found_in("w:tblBorders")
    if borders is None:
        borders = OxmlElement("w:tblBorders")
        tbl_pr.append(borders)
    for edge in ("top", "left", "bottom", "right", "insideH", "insideV"):
        tag = qn(f"w:{edge}")
        node = borders.find(tag)
        if node is None:
            node = OxmlElement(f"w:{edge}")
            borders.append(node)
        node.set(qn("w:val"), "single")
        node.set(qn("w:sz"), size)
        node.set(qn("w:color"), color)


def set_run_font(run, name: str, size: float, bold=None, color=None) -> None:
    run.font.name = name
    run._element.rPr.rFonts.set(qn("w:eastAsia"), name)
    run.font.size = Pt(size)
    if bold is not None:
        run.bold = bold
    if color is not None:
        run.font.color.rgb = color


def add_field(paragraph, field_code: str) -> None:
    begin_run = OxmlElement("w:r")
    begin = OxmlElement("w:fldChar")
    begin.set(qn("w:fldCharType"), "begin")
    begin_run.append(begin)

    instr_run = OxmlElement("w:r")
    instr = OxmlElement("w:instrText")
    instr.set(qn("xml:space"), "preserve")
    instr.text = field_code
    instr_run.append(instr)

    separate_run = OxmlElement("w:r")
    separate = OxmlElement("w:fldChar")
    separate.set(qn("w:fldCharType"), "separate")
    separate_run.append(separate)

    result_run = OxmlElement("w:r")
    text = OxmlElement("w:t")
    text.text = "1"
    result_run.append(text)

    end_run = OxmlElement("w:r")
    end = OxmlElement("w:fldChar")
    end.set(qn("w:fldCharType"), "end")
    end_run.append(end)

    for node in (begin_run, instr_run, separate_run, result_run, end_run):
        paragraph._p.append(node)


def configure_styles(doc: Document) -> None:
    styles = doc.styles
    normal = styles["Normal"]
    normal.font.name = "宋体"
    normal._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
    normal.font.size = Pt(10.5)
    normal.font.color.rgb = TEXT
    normal.paragraph_format.line_spacing = 1.22
    normal.paragraph_format.space_after = Pt(5)

    title = styles["Title"]
    title.font.name = "微软雅黑"
    title._element.rPr.rFonts.set(qn("w:eastAsia"), "微软雅黑")
    title.font.size = Pt(24)
    title.font.bold = True
    title.font.color.rgb = RGBColor.from_string(NAVY)
    title.paragraph_format.space_after = Pt(12)

    for level, size, color in ((1, 17, NAVY), (2, 14, BLUE), (3, 12, BLUE), (4, 11, NAVY)):
        style = styles[f"Heading {level}"]
        style.font.name = "微软雅黑"
        style._element.rPr.rFonts.set(qn("w:eastAsia"), "微软雅黑")
        style.font.size = Pt(size)
        style.font.bold = True
        style.font.color.rgb = RGBColor.from_string(color)
        style.paragraph_format.keep_with_next = True
        style.paragraph_format.space_before = Pt(14 if level <= 2 else 10)
        style.paragraph_format.space_after = Pt(5)

    if "Quote Box" not in styles:
        quote = styles.add_style("Quote Box", WD_STYLE_TYPE.PARAGRAPH)
        quote.base_style = styles["Normal"]
    quote = styles["Quote Box"]
    quote.font.name = "宋体"
    quote._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
    quote.font.size = Pt(10)
    quote.font.color.rgb = RGBColor.from_string(NAVY)
    quote.paragraph_format.left_indent = Cm(0.7)
    quote.paragraph_format.right_indent = Cm(0.4)
    quote.paragraph_format.space_before = Pt(5)
    quote.paragraph_format.space_after = Pt(8)


def configure_page(doc: Document) -> None:
    section = doc.sections[0]
    section.page_width = Cm(21.0)
    section.page_height = Cm(29.7)
    section.top_margin = Cm(1.8)
    section.bottom_margin = Cm(1.7)
    section.left_margin = Cm(1.8)
    section.right_margin = Cm(1.8)
    section.header_distance = Cm(0.8)
    section.footer_distance = Cm(0.8)

    header = section.header
    p = header.paragraphs[0]
    p.text = "PE超薄膜实验推进方案  |  合并优化版"
    p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    set_run_font(p.runs[0], "微软雅黑", 8.5, color=RGBColor(100, 100, 100))

    footer = section.footer
    p = footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = p.add_run("第 ")
    set_run_font(r, "宋体", 8.5, color=RGBColor(100, 100, 100))
    add_field(p, "PAGE")
    r = p.add_run(" 页 / 共 ")
    set_run_font(r, "宋体", 8.5, color=RGBColor(100, 100, 100))
    add_field(p, "NUMPAGES")
    r = p.add_run(" 页")
    set_run_font(r, "宋体", 8.5, color=RGBColor(100, 100, 100))


INLINE_RE = re.compile(r"(\*\*.*?\*\*|`.*?`)")


def add_inline(paragraph, text: str, size: float | None = None) -> None:
    pos = 0
    for match in INLINE_RE.finditer(text):
        if match.start() > pos:
            run = paragraph.add_run(text[pos : match.start()])
            if size:
                set_run_font(run, "宋体", size)
        token = match.group(0)
        if token.startswith("**"):
            run = paragraph.add_run(token[2:-2])
            set_run_font(run, "宋体", size or 10.5, bold=True, color=RGBColor.from_string(NAVY))
        else:
            run = paragraph.add_run(token[1:-1])
            set_run_font(run, "Consolas", size or 9.5, color=RGBColor.from_string(BLUE))
        pos = match.end()
    if pos < len(text):
        run = paragraph.add_run(text[pos:])
        if size:
            set_run_font(run, "宋体", size)


def parse_table(lines: list[str], start: int) -> tuple[list[list[str]], int]:
    rows = []
    i = start
    while i < len(lines) and lines[i].strip().startswith("|"):
        cells = [cell.strip() for cell in lines[i].strip().strip("|").split("|")]
        if not all(re.fullmatch(r":?-{3,}:?", cell) for cell in cells):
            rows.append(cells)
        i += 1
    return rows, i


def table_widths(col_count: int) -> list[float]:
    total = 17.4
    presets = {
        2: [4.2, 13.2],
        3: [4.0, 4.4, 9.0],
        4: [3.4, 3.2, 3.2, 7.6],
        5: [4.8, 2.3, 2.3, 2.3, 5.7],
    }
    return presets.get(col_count, [total / col_count] * col_count)


def add_table(doc: Document, rows: list[list[str]]) -> None:
    if not rows:
        return
    col_count = max(len(row) for row in rows)
    table = doc.add_table(rows=len(rows), cols=col_count)
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    set_table_borders(table)
    widths = table_widths(col_count)

    for r_idx, values in enumerate(rows):
        row = table.rows[r_idx]
        keep_row_together(row)
        for c_idx in range(col_count):
            cell = row.cells[c_idx]
            cell.width = Cm(widths[c_idx])
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            set_cell_margins(cell)
            cell.text = ""
            p = cell.paragraphs[0]
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.line_spacing = 1.05
            value = values[c_idx] if c_idx < len(values) else ""
            add_inline(p, value, size=8.3 if col_count >= 5 else 8.8)
            if r_idx == 0:
                set_cell_shading(cell, NAVY)
                p.paragraph_format.keep_with_next = True
                for run in p.runs:
                    run.font.color.rgb = RGBColor(255, 255, 255)
                    run.bold = True
                    run.font.name = "微软雅黑"
                    run._element.rPr.rFonts.set(qn("w:eastAsia"), "微软雅黑")
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            elif r_idx % 2 == 0:
                set_cell_shading(cell, PALE_BLUE)
        if r_idx == 0:
            set_repeat_table_header(row)

    doc.add_paragraph().paragraph_format.space_after = Pt(0)


def shade_paragraph(paragraph, fill: str, border_color: str = BLUE) -> None:
    p_pr = paragraph._p.get_or_add_pPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:fill"), fill)
    p_pr.append(shd)
    borders = OxmlElement("w:pBdr")
    left = OxmlElement("w:left")
    left.set(qn("w:val"), "single")
    left.set(qn("w:sz"), "18")
    left.set(qn("w:color"), border_color)
    left.set(qn("w:space"), "8")
    borders.append(left)
    p_pr.append(borders)


def build_document() -> Document:
    lines = SOURCE.read_text(encoding="utf-8").splitlines()
    doc = Document()
    configure_styles(doc)
    configure_page(doc)

    # Compact cover; the first Markdown H1 is represented here and skipped below.
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(65)
    p.paragraph_format.space_after = Pt(8)
    r = p.add_run("实验执行方案")
    set_run_font(r, "微软雅黑", 11, bold=True, color=RGBColor.from_string(BLUE))

    p = doc.add_paragraph(style="Title")
    p.add_run("PE超薄膜界面荷电、\n离子选择性与盐输运")

    p = doc.add_paragraph()
    r = p.add_run("滤盐 → 荷电 → 小分子吸附")
    set_run_font(r, "微软雅黑", 15, bold=True, color=RGBColor.from_string(BLUE))

    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(20)
    p.paragraph_format.space_after = Pt(12)
    r = p.add_run("合并优化版  |  2026-11-23")
    set_run_font(r, "微软雅黑", 10.5, color=RGBColor(90, 90, 90))

    p = doc.add_paragraph(style="Quote Box")
    add_inline(p, "起步规模：9次盐H池 + 三档pH 7 ζ + 7次尿素试点。扩展实验只由前序结果触发。", 10.5)
    shade_paragraph(p, PALE_BLUE)

    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(35)
    p.add_run("用途：组会讨论、实验排程、送样与现场记录\n")
    p.add_run("边界：不修改Gemini源文件；不把试点结果写成已验证结论")
    for run in p.runs:
        set_run_font(run, "宋体", 10, color=RGBColor(90, 90, 90))
    p.add_run().add_break(WD_BREAK.PAGE)

    i = 0
    skipped_source_title = False
    while i < len(lines):
        raw = lines[i]
        line = raw.strip()
        if not line:
            i += 1
            continue

        if line.startswith("|") and i + 1 < len(lines) and lines[i + 1].strip().startswith("|"):
            rows, i = parse_table(lines, i)
            add_table(doc, rows)
            continue

        heading = re.match(r"^(#{1,4})\s+(.*)$", line)
        if heading:
            level = len(heading.group(1))
            text = heading.group(2)
            if level == 1 and not skipped_source_title:
                skipped_source_title = True
                i += 1
                continue
            p = doc.add_paragraph(style=f"Heading {level}")
            add_inline(p, text)
            i += 1
            continue

        ordered = re.match(r"^(\d+)\.\s+(.*)$", line)
        if ordered:
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Cm(0.65)
            p.paragraph_format.first_line_indent = Cm(-0.45)
            number_run = p.add_run(f"{ordered.group(1)}. ")
            set_run_font(number_run, "宋体", 10.5, bold=True, color=RGBColor.from_string(NAVY))
            add_inline(p, ordered.group(2))
            i += 1
            continue

        bullet = re.match(r"^-\s+(.*)$", line)
        if bullet:
            p = doc.add_paragraph(style="List Bullet")
            p.paragraph_format.left_indent = Cm(0.65)
            p.paragraph_format.first_line_indent = Cm(-0.35)
            add_inline(p, bullet.group(1))
            i += 1
            continue

        if line.startswith(">"):
            p = doc.add_paragraph(style="Quote Box")
            add_inline(p, line.lstrip("> "))
            shade_paragraph(p, PALE_BLUE)
            i += 1
            continue

        p = doc.add_paragraph()
        add_inline(p, line)
        i += 1

    props = doc.core_properties
    props.title = "PE超薄膜实验推进方案（合并优化版）"
    props.subject = "滤盐、荷电与小分子吸附实验执行方案"
    props.author = "赵珈绮"
    props.keywords = "PE超薄膜, H池, ζ电位, 尿素, 小分子吸附"
    props.comments = "由项目Markdown生成；Gemini源Word未修改。"
    return doc


if __name__ == "__main__":
    document = build_document()
    document.save(OUTPUT)
    print(OUTPUT)
