from pathlib import Path

from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Inches, Pt, RGBColor


ROOT = Path(__file__).resolve().parents[2]
OUTPUT = ROOT / "组会" / "20261123_PE超薄膜近期实验安排_发师兄版.docx"

NAVY = "1F4E78"
PALE_BLUE = "EAF2F8"
BORDER = "D9D9D9"
BLACK = RGBColor(0, 0, 0)


def set_font(run, name="微软雅黑", size=11, bold=False, color=BLACK):
    run.font.name = name
    run._element.get_or_add_rPr().rFonts.set(qn("w:eastAsia"), name)
    run._element.get_or_add_rPr().rFonts.set(qn("w:ascii"), name)
    run._element.get_or_add_rPr().rFonts.set(qn("w:hAnsi"), name)
    run.font.size = Pt(size)
    run.bold = bold
    run.font.color.rgb = color


def shade_cell(cell, fill):
    tc_pr = cell._tc.get_or_add_tcPr()
    shd = tc_pr.find(qn("w:shd"))
    if shd is None:
        shd = OxmlElement("w:shd")
        tc_pr.append(shd)
    shd.set(qn("w:fill"), fill)


def set_cell_margins(cell, top=100, start=110, bottom=100, end=110):
    tc_pr = cell._tc.get_or_add_tcPr()
    tc_mar = tc_pr.first_child_found_in("w:tcMar")
    if tc_mar is None:
        tc_mar = OxmlElement("w:tcMar")
        tc_pr.append(tc_mar)
    for edge, value in (("top", top), ("start", start), ("bottom", bottom), ("end", end)):
        node = tc_mar.find(qn(f"w:{edge}"))
        if node is None:
            node = OxmlElement(f"w:{edge}")
            tc_mar.append(node)
        node.set(qn("w:w"), str(value))
        node.set(qn("w:type"), "dxa")


def set_table_borders(table):
    tbl_pr = table._tbl.tblPr
    borders = tbl_pr.first_child_found_in("w:tblBorders")
    if borders is None:
        borders = OxmlElement("w:tblBorders")
        tbl_pr.append(borders)
    for edge in ("top", "left", "bottom", "right", "insideH", "insideV"):
        node = OxmlElement(f"w:{edge}")
        node.set(qn("w:val"), "single")
        node.set(qn("w:sz"), "6")
        node.set(qn("w:color"), BORDER)
        borders.append(node)


def keep_row_together(row):
    tr_pr = row._tr.get_or_add_trPr()
    cant_split = OxmlElement("w:cantSplit")
    tr_pr.append(cant_split)


def repeat_header(row):
    tr_pr = row._tr.get_or_add_trPr()
    header = OxmlElement("w:tblHeader")
    header.set(qn("w:val"), "true")
    tr_pr.append(header)


def set_cell_text(cell, text, *, bold=False, size=9.3, color=BLACK, align=None):
    cell.text = ""
    p = cell.paragraphs[0]
    p.paragraph_format.space_after = Pt(0)
    p.paragraph_format.line_spacing = 1.08
    if align is not None:
        p.alignment = align
    r = p.add_run(text)
    set_font(r, size=size, bold=bold, color=color)


def add_table(doc, headers, rows, widths):
    table = doc.add_table(rows=1, cols=len(headers))
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    set_table_borders(table)
    header_row = table.rows[0]
    repeat_header(header_row)
    keep_row_together(header_row)

    for idx, header in enumerate(headers):
        cell = header_row.cells[idx]
        cell.width = Cm(widths[idx])
        cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
        set_cell_margins(cell)
        shade_cell(cell, NAVY)
        set_cell_text(
            cell,
            header,
            bold=True,
            size=9.2,
            color=RGBColor(255, 255, 255),
            align=WD_ALIGN_PARAGRAPH.CENTER,
        )
        cell.paragraphs[0].paragraph_format.keep_with_next = True

    for row_index, values in enumerate(rows, start=1):
        row = table.add_row()
        keep_row_together(row)
        for col_index, value in enumerate(values):
            cell = row.cells[col_index]
            cell.width = Cm(widths[col_index])
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            set_cell_margins(cell)
            if row_index % 2 == 0:
                shade_cell(cell, PALE_BLUE)
            align = WD_ALIGN_PARAGRAPH.CENTER if col_index == 0 else WD_ALIGN_PARAGRAPH.LEFT
            set_cell_text(cell, value, bold=(col_index == 0), size=9.1, align=align)
    return table


def add_heading(doc, text, level=1):
    p = doc.add_paragraph(style=f"Heading {level}")
    p.paragraph_format.keep_with_next = True
    r = p.add_run(text)
    set_font(r, size=14 if level == 1 else 11.5, bold=True)
    return p


def add_bullet(doc, text):
    p = doc.add_paragraph(style="List Bullet")
    p.paragraph_format.left_indent = Cm(0.65)
    p.paragraph_format.first_line_indent = Cm(-0.35)
    p.paragraph_format.space_after = Pt(3)
    r = p.add_run(text)
    set_font(r, size=10.5)
    return p


def add_numbered(doc, number, text):
    p = doc.add_paragraph()
    p.paragraph_format.left_indent = Cm(0.65)
    p.paragraph_format.first_line_indent = Cm(-0.45)
    p.paragraph_format.space_after = Pt(3)
    r = p.add_run(f"{number}. ")
    set_font(r, size=10.5, bold=True)
    r = p.add_run(text)
    set_font(r, size=10.5)
    return p


def configure_document(doc):
    section = doc.sections[0]
    section.page_width = Inches(8.5)
    section.page_height = Inches(11)
    section.top_margin = Cm(1.45)
    section.bottom_margin = Cm(1.35)
    section.left_margin = Cm(1.6)
    section.right_margin = Cm(1.6)

    styles = doc.styles
    normal = styles["Normal"]
    normal.font.name = "微软雅黑"
    normal._element.rPr.rFonts.set(qn("w:eastAsia"), "微软雅黑")
    normal.font.size = Pt(10.5)
    normal.font.color.rgb = BLACK
    normal.paragraph_format.line_spacing = 1.18
    normal.paragraph_format.space_after = Pt(5)

    title = styles["Title"]
    title.font.name = "微软雅黑"
    title._element.rPr.rFonts.set(qn("w:eastAsia"), "微软雅黑")
    title.font.size = Pt(22)
    title.font.bold = True
    title.font.color.rgb = BLACK
    title.paragraph_format.space_after = Pt(5)
    title_p_pr = title.element.get_or_add_pPr()
    title_border = title_p_pr.find(qn("w:pBdr"))
    if title_border is not None:
        title_p_pr.remove(title_border)

    for level in (1, 2):
        style = styles[f"Heading {level}"]
        style.font.name = "微软雅黑"
        style._element.rPr.rFonts.set(qn("w:eastAsia"), "微软雅黑")
        style.font.color.rgb = BLACK
        style.font.bold = True
        style.paragraph_format.space_before = Pt(10 if level == 1 else 7)
        style.paragraph_format.space_after = Pt(4)


def build_document():
    doc = Document()
    configure_document(doc)

    p = doc.add_paragraph(style="Title")
    p.add_run("PE超薄膜近期实验安排")
    p_border = p._p.get_or_add_pPr().find(qn("w:pBdr"))
    if p_border is not None:
        p._p.get_or_add_pPr().remove(p_border)

    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(9)
    r = p.add_run("2026年11月23日")
    set_font(r, size=10, color=RGBColor(89, 89, 89))

    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(9)
    r = p.add_run(
        "师兄，接下来我准备按滤盐、荷电、小分子吸附三步推进。第一轮先用T、M、L三档膜做盐扩散和ζ电位，随后在T/L两端做尿素和洗脱回补。您确认膜库存、H池流程和送样条件后，我就按下面的顺序开始。"
    )
    set_font(r, size=10.8)

    add_heading(doc, "近期实验安排", 1)
    experiment_rows = [
        (
            "准备",
            "T <100 nm；M 100至200 nm；L 约2 μm",
            "盘点独立母膜并编号；画裁片图；测H池有效面积；完成密封片、无膜或支承、DI水空白和NaCl电导标曲。",
        ),
        (
            "滤盐",
            "T、M、L各2张独立母膜；加3次空白，共9次",
            "供给侧600 mM NaCl，接收侧DI水，两侧各10.0 mL，25 ± 1 ℃。连续记录0至240 min接收侧电导。",
        ),
        (
            "荷电",
            "T、M、L各2套；T、L另做pH响应",
            "SurPASS 3先测三档pH 7 ζ电位；T、L再测pH 3、7、10。平台允许时直接做pH 3至9扫描。",
        ),
        (
            "KPFM",
            "T、L各2张，每张3个区域",
            "两组使用同一种导电基底和同一批机时，记录扫描尺寸、探针和环境条件。",
        ),
        (
            "尿素",
            "4次NaCl加尿素；2次仅NaCl；1次无膜，共7次",
            "T、L两端做600 mM NaCl加10 mM尿素双探针；在60、120、240 min取样，同时保留仅NaCl对照。",
        ),
        (
            "洗脱回补",
            "T、L各1张母膜切相邻R、W、A三片",
            "R为原样；W用色谱纯乙醇按1 mL/cm²轻摇10 min并提取两次；A把完整提取液按原面积加回。三组统一测pH 7 ζ电位。",
        ),
    ]
    add_table(doc, ["项目", "样品与次数", "具体操作"], experiment_rows, [2.0, 5.2, 10.0])

    add_heading(doc, "开始顺序", 1)
    add_numbered(doc, 1, "先完成母膜盘点、编码和裁片图，同时联系SurPASS 3确认送样尺寸。")
    add_numbered(doc, 2, "H池先做面积、密封和电导标曲，随后连续完成三档盐扩散实验。")
    add_numbered(doc, 3, "三档ζ电位和盐扩散可以并行；拿到首轮结果后接尿素及R/W/A试点。")

    doc.add_page_break()

    add_heading(doc, "需要准备的物品和平台", 1)
    supply_rows = [
        ("盐与校准", "分析纯NaCl、KCl、可追溯电导标准液", "H池进料、ζ背景液、电导仪校准"),
        ("pH", "稀HCl、KOH或现有标准酸碱、pH缓冲液", "pH 3、7、10测试和pH计校准"),
        ("洗脱留样", "色谱纯乙醇、棕色玻璃瓶、PTFE衬垫瓶盖", "乙醇提取、提取液保存和整体回补"),
        ("H池耗材", "同批垫圈、O形圈、致密密封片、封口膜、移液枪头", "装夹、密封、空白和取样"),
        ("编号留样", "耐溶剂标签、低吸附样品管、独立样品袋", "母膜、裁片、尿素样品和提取液编号"),
        ("尿素实验", "高纯尿素及实验室现用检测方法配套试剂耗材", "10 mM尿素溶液、标曲和接收侧样品检测"),
        ("平台", "SurPASS 3、KPFM；后续按需预约LC-MS/MS", "ζ电位、干态表面电势和提取物分析"),
    ]
    add_table(doc, ["类别", "物品或服务", "用途"], supply_rows, [2.3, 8.0, 6.9])

    add_heading(doc, "请师兄确认", 1)
    confirmations = [
        "T、M、L三档各有多少张独立母膜，单张可用面积多大。",
        "H池目前统一采用哪套预湿和水置换流程，以及支承材料、膜面方向和装夹顺序。",
        "SurPASS 3的裁片尺寸、是否需要两片相对装夹、超薄膜支承方式和近期机时。",
        "实验室尿素检测准备采用哪种方法，现有试剂和仪器是否够用。",
        "组会中提到的PS具体是哪种物质、规格和用途。",
    ]
    for index, item in enumerate(confirmations, start=1):
        add_numbered(doc, index, item)

    add_heading(doc, "第一批先购买", 1)
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(0)
    r = p.add_run(
        "NaCl、KCl、电导标准液、pH缓冲液、色谱纯乙醇、棕色玻璃瓶、同批密封垫圈、耐溶剂标签和低吸附样品管。尿素配套检测试剂在检测方法确定后购买；SPE柱、目标酸标品和LC-MS/MS机时放到R/W/A试点之后安排。"
    )
    set_font(r, size=10.5)

    props = doc.core_properties
    props.title = "PE超薄膜近期实验安排"
    props.subject = "发给师兄的实验与物资清单"
    props.author = "赵珈绮"
    props.keywords = "PE超薄膜 滤盐 荷电 尿素 洗脱回补"
    return doc


if __name__ == "__main__":
    document = build_document()
    document.save(OUTPUT)
    print(OUTPUT)
