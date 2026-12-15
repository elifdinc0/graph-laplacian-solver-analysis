"""Render the archived manuscript with embedded fonts, links and measured figures."""

from pathlib import Path
import re
from xml.sax.saxutils import escape

import matplotlib
from PIL import Image
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.platypus import Paragraph, Table, TableStyle

HERE = Path(__file__).resolve().parent
FONTS = Path(matplotlib.get_data_path()) / "fonts" / "ttf"
WIDTH, HEIGHT = A4
LEFT = 49
BODY = WIDTH - 2 * LEFT
INK, TEXT, TEAL, MUTED = "#182F47", "#223447", "#006C64", "#485E70"
RULE = "#CBD6DE"
FIG_WIDTHS = {"nodes_time": 1, "density_time": .86, "cg_jacobi": .85,
              "condition_iterations": .69, "convergence": .94}
COLUMNS = {2: [.225, .775], 4: [.17, .485, .15, .195],
           6: [.14, .12, .18, .19, .18, .19]}

for font in ("DejaVuSerif", "DejaVuSans"):
    pdfmetrics.registerFont(TTFont(font, FONTS / f"{font}.ttf"))
    pdfmetrics.registerFont(TTFont(font + "Bold", FONTS / f"{font}-Bold.ttf"))
    pdfmetrics.registerFontFamily(font, normal=font, bold=font + "Bold")
SERIF, SANS, BOLD = "DejaVuSerif", "DejaVuSans", "DejaVuSansBold"


def paragraph(text, font=SERIF, size=10.2, leading=14.4, color=TEXT, align=0):
    """Handle the limited inline notation used by the manuscript."""
    text = escape(text)
    text = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"\[([^\]]+)\]\((https://[^)]+)\)",
                  rf'<link href="\2" color="{TEAL}">\1</link>', text)
    text = text.replace("P⁻¹ᐟ²", "P<super>−1/2</super>").replace("ᴮ", "<sub>B</sub>")
    text = text.replace("∑ over {i,j} ∈ E", "∑<sub>{i,j} ∈ E</sub>")
    style = ParagraphStyle("text", fontName=font, fontSize=size, leading=leading,
                           textColor=HexColor(color), alignment=align)
    return Paragraph(text, style)


def make_table(block):
    """Use the alignment row to set both headers and numeric columns."""
    rows = [[item.strip() for item in row.strip("|").split("|")]
            for row in block.splitlines()]
    align = [2 if cell.endswith(":") else 0 for cell in rows.pop(1)]
    content = []
    for index, row in enumerate(rows):
        content.append([paragraph(s, SANS if index else BOLD, 8.45, 11.3,
                                  TEXT if index else INK, a) for s, a in zip(row, align)])
    obj = Table(content, colWidths=[BODY*v for v in COLUMNS[len(align)]])
    obj.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), HexColor("#E5F1F1")),
        ("LINEABOVE", (0, 0), (-1, 0), 1, HexColor(TEAL)),
        ("LINEBELOW", (0, 0), (-1, -1), .4, HexColor(RULE)),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("TOPPADDING", (0, 0), (-1, -1), 4),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
    ]))
    return obj


def page(c, source, number, pages):
    """Lay out one logical manuscript section within fixed editorial margins."""
    def rule(y):
        c.setLineWidth(.6)
        c.setStrokeColor(HexColor(RULE))
        c.line(LEFT, y, WIDTH-LEFT, y)

    def label(x, y, text, right=False):
        c.setFont(BOLD if not right else SANS, 8.4)
        c.setFillColor(HexColor(TEAL if not right else MUTED))
        (c.drawRightString if right else c.drawString)(x, y, text)

    section = ["Overview", "Theory and predictions", "Experimental design",
               "Size and density", "Preconditioning", "Numerical accuracy", "Interpretation"]
    title = section[number-1]
    c.bookmarkPage(f"page{number}")
    c.addOutlineEntry(title, f"page{number}")
    label(LEFT, HEIGHT-34, "GRAPH LAPLACIAN SYSTEMS")
    label(WIDTH-LEFT, HEIGHT-34, title, True)
    rule(HEIGHT-43)
    rule(43)
    label(LEFT, 27, "INDEPENDENT UNDERGRADUATE STUDY")
    label(WIDTH-LEFT, 27, f"15 December 2026     /     {number} of {pages}", True)
    y = HEIGHT-59

    def put(obj, before=0, after=7.5, pad=0):
        nonlocal y
        _, h = obj.wrap(BODY-2*pad, HEIGHT)
        y -= h + before
        obj.drawOn(c, LEFT+pad, y)
        y -= after

    for block in source.strip().split("\n\n"):
        if block.startswith("# "):
            name, subtitle = block[2:].split(": ", 1)
            put(paragraph(name + ":", "DejaVuSerifBold", 25.6, 31, INK), after=3)
            put(paragraph(subtitle, SERIF, 19, 23.8, INK), after=13)
        elif block.startswith("## "):
            put(paragraph(block[3:], BOLD, 14.5, 18, INK), before=4, after=6)
        elif block.startswith("### "):
            put(paragraph(block[4:], BOLD, 11.7, 15.6, TEAL), before=3, after=5)
        elif block.startswith("!["):
            caption, relative = block[2:-1].split("](")
            path = HERE / relative
            w = BODY * FIG_WIDTHS[path.stem]
            with Image.open(path) as im:
                h = im.height * w / im.width
            y -= h + 2
            c.drawImage(str(path), (WIDTH-w)/2, y, w, h, mask="auto")
            put(paragraph(caption, SANS, 8.55, 11.7, MUTED), before=5, after=10)
        elif block.startswith("|"):
            put(make_table(block), before=2, after=11)
        elif block.startswith("> "):
            equation, index = block[2:].rsplit("  ", 1)
            label(WIDTH-LEFT, y-12, index, True)
            put(paragraph(equation, SANS, 11.4, 17.5, TEAL, 1), before=1, after=9)
        elif block.startswith("["):
            put(paragraph(block, SANS, 8.45, 11.4, MUTED), after=4.2)
        elif block.startswith("**Keywords") or block.startswith("**Independent"):
            put(paragraph(block, SANS, 9.25, 12.5, TEAL), after=9)
        elif block.startswith("**Acknowledgment."):
            put(paragraph(block, SANS, 8.4, 11.6, MUTED), before=4, after=0)
        else:
            put(paragraph(block))
    print(f"Page {number}: {y-43:.1f} pt above footer")
    c.showPage()
    return y


def main():
    """Keep the last good copy if an edit causes overflow."""
    target = HERE / "study.pdf"
    chunks = (HERE / "study.md").read_text(encoding="utf-8").split("\n---\n")
    c = canvas.Canvas(str(target), pagesize=A4, pageCompression=1)
    c.setTitle(chunks[0].splitlines()[0][2:])
    c.setCreator("Graph Laplacian Systems / ReportLab")
    c.setAuthor("Graph Laplacian Systems contributors")
    c.setSubject("Solver performance, convergence and graph topology")
    ends = [page(c, source, i, len(chunks)) for i, source in enumerate(chunks, 1)]
    if min(ends) < 51:
        raise ValueError("A page is too close to the footer. Shorten the manuscript.")
    c.save()


if __name__ == "__main__":
    main()
