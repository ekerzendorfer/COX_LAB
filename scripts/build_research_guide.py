#!/usr/bin/env python3
"""Build the learner guide's PDF and standalone HTML from its sole Markdown source.

Requirements: Python 3, ReportLab (requirements-guide.txt), Pandoc 3.1 or later,
and the Liberation Sans TrueType family. No network access is used. Use --check to
compare both outputs byte-for-byte in the same software/font environment.

The HTML section IDs are part of the app's help-link interface. Workspaces are
explicit Markdown comments of the form ``<!-- arbeitsraum: 3 -->``.
"""

from __future__ import annotations

import base64

import argparse
import hashlib
import html
import io
import json
from pathlib import Path
from urllib.parse import unquote, urlsplit
import re
import shutil
import subprocess
import zipfile

from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.platypus import (
    BaseDocTemplate, Flowable, Frame, KeepTogether, PageBreak, PageTemplate,
    Paragraph, Spacer, Table, TableStyle, Image as PDFImage,
)


ROOT = Path(__file__).resolve().parents[1]
STEM = "COX_LAB_Forschungsskriptum_SEK2_V1.2"
SOURCE = ROOT / "docs" / "unterricht" / f"{STEM}.md"
OUTPUT = SOURCE.parent
SECTION_IDS = (
    "einstieg", "grundlagen", "modelllesen", "station-1", "station-2",
    "station-3", "station-4", "station-5", "glossar",
)
SECTION_LABELS = (
    "Einstieg", "Grundlagen", "Modell lesen", "1 Vermuten", "2 Beobachten",
    "3 Erklären", "4 Gegenprüfen", "5 Schlussfolgern", "Glossar & Quellen",
)
NAVY = colors.HexColor("#20333e")
TEAL = colors.HexColor("#17677f")
MUTED = colors.HexColor("#486370")
PALE = colors.HexColor("#eef7fa")
RULE = colors.HexColor("#c7d7df")
PAGE_WIDTH, PAGE_HEIGHT = A4
MARGIN_X = 17 * mm
MARGIN_TOP = 22 * mm
MARGIN_BOTTOM = 18 * mm
CONTENT_WIDTH = PAGE_WIDTH - 2 * MARGIN_X
WORKSPACE_RE = re.compile(r"<!--\s*arbeitsraum:\s*([1-9][0-9]?)\s*-->")
WRITING_PITCH = 6.8 * mm


def pandoc(*args: str, stdin: str | None = None) -> str:
    if not shutil.which("pandoc"):
        raise RuntimeError("Pandoc is required (tested with Pandoc 3.1.11.1).")
    return subprocess.run(
        ["pandoc", *args], input=stdin, text=True, capture_output=True, check=True,
    ).stdout


def load_ast() -> tuple[dict, str]:
    text = SOURCE.read_text(encoding="utf-8")
    ast = json.loads(pandoc("--from=markdown", "--to=json", stdin=text))
    headings = [b for b in ast["blocks"] if b["t"] == "Header" and b["c"][0] == 2]
    if len(headings) != len(SECTION_IDS):
        raise ValueError(f"Expected nine main sections, found {len(headings)}")
    for block, stable_id in zip(headings, SECTION_IDS):
        block["c"][1][0] = stable_id
    return ast, hashlib.sha256(text.encode("utf-8")).hexdigest()


def image_nodes(value):
    """Find explicit local Markdown images in the Pandoc tree."""
    if isinstance(value, dict):
        if value.get("t") == "Image":
            yield value
        else:
            for child in value.values():
                yield from image_nodes(child)
    elif isinstance(value, list):
        for child in value:
            yield from image_nodes(child)


def image_path(source: str) -> Path:
    parsed = urlsplit(source)
    if parsed.scheme or parsed.netloc or parsed.query or parsed.fragment:
        raise ValueError("Guide figures must be local repository assets")
    path = (SOURCE.parent / unquote(parsed.path)).resolve()
    if not path.is_relative_to(ROOT) or path.suffix not in {".svg", ".png"}:
        raise ValueError("Guide image is outside the repository or has an unsupported format")
    if not path.is_file():
        raise FileNotFoundError(path)
    return path


def asset_hashes(ast: dict) -> dict[str, str]:
    result = {}
    for image in image_nodes(ast):
        path = image_path(image["c"][2][0])
        paths = [path, path.with_suffix(".png")] if path.suffix == ".svg" else [path]
        for candidate in paths:
            result[str(candidate.relative_to(ROOT))] = hashlib.sha256(candidate.read_bytes()).hexdigest()
    return dict(sorted(result.items()))


def plain(inlines: list[dict]) -> str:
    parts = []
    for item in inlines:
        kind, data = item["t"], item.get("c")
        if kind == "Str":
            parts.append(data)
        elif kind in {"Space", "SoftBreak", "LineBreak"}:
            parts.append(" ")
        elif kind in {"Strong", "Emph", "Subscript", "Superscript"}:
            parts.append(plain(data))
        elif kind == "Code":
            parts.append(data[1])
        elif kind == "Link":
            parts.append(plain(data[1]))
        elif kind == "Quoted":
            parts.append(plain(data[1]))
        else:
            raise ValueError(f"Unsupported plain inline: {kind}")
    return "".join(parts)


def rich(inlines: list[dict]) -> str:
    parts = []
    for item in inlines:
        kind, data = item["t"], item.get("c")
        if kind == "Str":
            # Liberation Sans lacks the Unicode superscript charge glyphs.
            # Use real PDF text positioning so chemical charges remain legible.
            parts.append(html.escape(data).replace("⁺", "<super>+</super>").replace("⁻", "<super>−</super>"))
        elif kind in {"Space", "SoftBreak"}:
            parts.append(" ")
        elif kind == "LineBreak":
            parts.append("<br/>")
        elif kind == "Strong":
            parts.append(f"<b>{rich(data)}</b>")
        elif kind == "Emph":
            parts.append(f"<i>{rich(data)}</i>")
        elif kind == "Code":
            parts.append(f'<font name="GuideMono">{html.escape(data[1])}</font>')
        elif kind == "Link":
            url = html.escape(data[2][0], quote=True)
            parts.append(f'<link href="{url}" color="#17677f">{rich(data[1])}</link>')
        elif kind == "Subscript":
            parts.append(f"<sub>{rich(data)}</sub>")
        elif kind == "Superscript":
            parts.append(f"<super>{rich(data)}</super>")
        elif kind == "Quoted":
            parts.append(f"„{rich(data[1])}“")
        else:
            raise ValueError(f"Unsupported PDF inline: {kind}")
    return "".join(parts)


def register_fonts(font_dir: Path) -> None:
    files = {
        "Guide": "LiberationSans-Regular.ttf", "GuideBold": "LiberationSans-Bold.ttf",
        "GuideItalic": "LiberationSans-Italic.ttf",
        "GuideBoldItalic": "LiberationSans-BoldItalic.ttf",
        "GuideMono": "LiberationMono-Regular.ttf",
    }
    for family, basename in files.items():
        path = font_dir / basename
        if not path.is_file():
            raise FileNotFoundError(f"Missing font: {path}. Supply --font-dir.")
        pdfmetrics.registerFont(TTFont(family, str(path)))
    pdfmetrics.registerFontFamily(
        "Guide", normal="Guide", bold="GuideBold", italic="GuideItalic",
        boldItalic="GuideBoldItalic",
    )


def make_styles() -> dict[str, ParagraphStyle]:
    base = dict(fontName="Guide", fontSize=11, leading=14.2, textColor=NAVY,
                alignment=TA_LEFT, spaceAfter=6, allowWidows=0, allowOrphans=0)
    styles = {"body": ParagraphStyle("body", **base)}
    styles["title"] = ParagraphStyle(
        "title", parent=styles["body"], fontName="GuideBold", fontSize=24,
        leading=29, textColor=TEAL, spaceAfter=16, keepWithNext=True,
    )
    styles["h2"] = ParagraphStyle(
        "h2", parent=styles["body"], fontName="GuideBold", fontSize=18,
        leading=22.5, spaceBefore=1, spaceAfter=11, keepWithNext=True,
    )
    styles["h3"] = ParagraphStyle(
        "h3", parent=styles["body"], fontName="GuideBold", fontSize=12.4,
        leading=16.6, textColor=TEAL, spaceBefore=6, spaceAfter=6,
        keepWithNext=True,
    )
    styles["table"] = ParagraphStyle(
        "table", parent=styles["body"], fontSize=10.5, leading=13.8,
        spaceAfter=0, allowWidows=1, allowOrphans=1,
    )
    styles["glossary"] = ParagraphStyle(
        "glossary", parent=styles["table"], fontSize=10.2, leading=12.5,
    )
    styles["tablehead"] = ParagraphStyle(
        "tablehead", parent=styles["table"], fontName="GuideBold", textColor=TEAL,
    )
    styles["quote"] = ParagraphStyle(
        "quote", parent=styles["body"], fontSize=10.6, leading=14.6,
        spaceAfter=0,
    )
    styles["list"] = ParagraphStyle(
        "list", parent=styles["body"], leftIndent=16, firstLineIndent=0,
        bulletIndent=0, spaceAfter=6,
    )
    styles["prompt"] = ParagraphStyle(
        "prompt", parent=styles["body"], spaceBefore=3, spaceAfter=2,
        keepWithNext=True,
    )
    styles["caption"] = ParagraphStyle(
        "caption", parent=styles["body"], fontSize=10, leading=13,
        textColor=MUTED, spaceBefore=5, spaceAfter=12,
    )
    return styles


class WritingLines(Flowable):
    def __init__(self, count: int, prompt: str | None = None, label: str = "", style=None):
        Flowable.__init__(self)
        self.count = count
        self.height = count * WRITING_PITCH
        self.width = CONTENT_WIDTH
        self.prompt = Paragraph(prompt, style) if prompt else None
        self.label_width = pdfmetrics.stringWidth(label, "GuideBold", 11) + 10 if prompt else 0
        self.spaceBefore = 4
        self.spaceAfter = 4

    def wrap(self, availWidth: float, availHeight: float) -> tuple[float, float]:
        self.width = availWidth
        return self.width, self.height

    def draw(self) -> None:
        self.canv.setStrokeColor(RULE)
        self.canv.setLineWidth(0.55)
        for index in range(self.count):
            y = self.height - (index + 1) * WRITING_PITCH
            start = self.label_width if index == 0 and self.prompt else 0
            self.canv.line(start, y, self.width, y)
        if self.prompt:
            self.prompt.wrap(self.width, self.height)
            self.prompt.drawOn(self.canv, 0, self.height - WRITING_PITCH - 0.8)


class SectionMarker(Flowable):
    """Set the running section label before the next page is started."""

    def __init__(self, label: str):
        Flowable.__init__(self)
        self.width = self.height = 0
        self.guide_section_label = label

    def draw(self) -> None:
        pass


class GuideDocument(BaseDocTemplate):
    def __init__(self, output, source_hash: str, assets: dict):
        self.guide_section_label = SECTION_LABELS[0]
        BaseDocTemplate.__init__(
            self, output, pagesize=A4,
            leftMargin=MARGIN_X, rightMargin=MARGIN_X,
            topMargin=MARGIN_TOP, bottomMargin=MARGIN_BOTTOM,
            title="COX-LAB: Wie liegt ein Wirkstoff im Protein?",
            author="COX-LAB / CHEMIE mit KI",
            subject="Forschungsskriptum SEK2 V1.2; Markdown SHA-256 " + source_hash
                    + "; asset SHA-256 " + json.dumps(assets, sort_keys=True),
            creator="COX-LAB build_research_guide.py",
        )
        frame = Frame(
            MARGIN_X, MARGIN_BOTTOM, CONTENT_WIDTH,
            PAGE_HEIGHT - MARGIN_TOP - MARGIN_BOTTOM,
            leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0,
        )
        self.addPageTemplates(PageTemplate(id="guide", frames=[frame], onPage=self.decorate))

    @staticmethod
    def decorate(c: canvas.Canvas, doc) -> None:
        c.saveState()
        c.setFillColor(TEAL)
        c.setFont("GuideBold", 8.3)
        c.drawString(MARGIN_X, PAGE_HEIGHT - 13 * mm, "COX-LAB  |  FORSCHUNGSSKRIPTUM SEK2")
        c.drawRightString(PAGE_WIDTH - MARGIN_X, PAGE_HEIGHT - 13 * mm, doc.guide_section_label)
        c.setStrokeColor(RULE)
        c.setLineWidth(0.7)
        c.line(MARGIN_X, PAGE_HEIGHT - 16.3 * mm, PAGE_WIDTH - MARGIN_X, PAGE_HEIGHT - 16.3 * mm)
        c.setFillColor(MUTED)
        c.setFont("Guide", 8.1)
        c.drawString(MARGIN_X, 10.5 * mm, "Skriptum V1.2  |  COX-LAB V0.5c")
        c.drawRightString(PAGE_WIDTH - MARGIN_X, 10.5 * mm, f"Seite {doc.page}")
        c.restoreState()

    def afterFlowable(self, flowable) -> None:
        section_label = getattr(flowable, "guide_section_label", None)
        if section_label:
            self.guide_section_label = section_label
        bookmark = getattr(flowable, "guide_bookmark", None)
        if bookmark:
            self.canv.bookmarkPage(bookmark)
            self.canv.addOutlineEntry(
                flowable.guide_title, bookmark,
                level=getattr(flowable, "guide_outline_level", 0), closed=False,
            )


def table_rows(block: dict) -> tuple[list, int]:
    data = block["c"]
    rows = list(data[3][1])
    headers = len(rows)
    for body in data[4]:
        rows.extend(body[2])
        rows.extend(body[3])
    rows.extend(data[5][1])
    return rows, headers


def table_text(cell: list) -> str:
    pieces = []
    for block in cell[4]:
        if block["t"] not in {"Plain", "Para"}:
            raise ValueError("Guide tables currently support paragraph cells only")
        pieces.append(rich(block["c"]))
    return "<br/>".join(pieces)


def table_flowable(block: dict, styles: dict) -> Table:
    rows, header_count = table_rows(block)
    cols = len(rows[0][1])
    first_label = plain(rows[0][1][0][4][0]["c"])
    if cols == 3:
        fractions = [0.27, 0.34, 0.39] if first_label == "Untersuchung" else [0.45, 0.33, 0.22]
    else:
        fractions = [0.45, 0.55] if first_label == "Ebene" else [0.28, 0.72]
    cells = []
    for row_index, row in enumerate(rows):
        if row_index < header_count:
            style = styles["tablehead"]
        else:
            style = styles["glossary"] if first_label == "Wort" else styles["table"]
        cells.append([Paragraph(table_text(cell), style) for cell in row[1]])
    table = Table(
        cells, colWidths=[CONTENT_WIDTH * value for value in fractions],
        repeatRows=header_count, hAlign="LEFT", spaceBefore=5, spaceAfter=12,
    )
    commands = [
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("LEFTPADDING", (0, 0), (-1, -1), 8),
        ("RIGHTPADDING", (0, 0), (-1, -1), 8),
        ("TOPPADDING", (0, 0), (-1, -1), 5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
        ("BOX", (0, 0), (-1, -1), 0.65, RULE),
        ("INNERGRID", (0, 0), (-1, -1), 0.4, RULE),
        ("BACKGROUND", (0, 0), (-1, header_count - 1), PALE),
    ]
    for row_index in range(header_count, len(rows)):
        if row_index % 2 == 0:
            commands.append(("BACKGROUND", (0, row_index), (-1, row_index), colors.HexColor("#f8fafb")))
    if first_label == "Wort":
        commands.extend([
            ("TOPPADDING", (0, 0), (-1, -1), 3),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 3),
        ])
    table.setStyle(TableStyle(commands))
    return table


def figure_flowable(block: dict, styles: dict):
    images = list(image_nodes(block))
    if len(images) != 1:
        raise ValueError("Each guide figure must contain one explicit image")
    path = image_path(images[0]["c"][2][0])
    png = path.with_suffix(".png") if path.suffix == ".svg" else path
    pixel_width, pixel_height = ImageReader(str(png)).getSize()
    width = CONTENT_WIDTH
    height = width * pixel_height / pixel_width
    if height > PAGE_HEIGHT - MARGIN_TOP - MARGIN_BOTTOM - 55:
        raise ValueError("Guide figure is too tall for one readable A4 page")
    picture = PDFImage(str(png), width=width, height=height, hAlign="LEFT", lazy=0)
    caption_blocks = block["c"][1][1]
    if any(item["t"] not in {"Plain", "Para"} for item in caption_blocks):
        raise ValueError("Guide figure caption must be plain prose")
    caption = " ".join(rich(item["c"]) for item in caption_blocks)
    return KeepTogether([picture, Paragraph(caption, styles["caption"])])


def pdf_story(ast: dict, styles: dict) -> list:
    story = []
    seen_main = False
    current_section = ""
    blocks = ast["blocks"]
    index = 0
    while index < len(blocks):
        block = blocks[index]
        kind, data = block["t"], block.get("c")
        if kind == "Header":
            level = data[0]
            if level == 2:
                story.append(SectionMarker(SECTION_LABELS[SECTION_IDS.index(data[1][0])]))
                if seen_main:
                    story.append(PageBreak())
                seen_main = True
                current_section = data[1][0]
            elif level == 3 and plain(data[2]) in {
                "Deine Erklärung aufbauen", "Quellen und Datenbasis",
                "Warum verschiedene Wirkstoffe vergleichen?",
                "Wie entstehen KI-Modell und experimentelle Struktur?",
                "Was haben wir zwischen Lauf 1 und Lauf 2 verändert?",
                "Quellen zum KI- und Strukturvergleich",
            }:
                # Longer chapters deliberately split background and work/source
                # sections instead of producing tiny accidental overflow pages.
                story.append(PageBreak())
            if level not in {1, 2, 3}:
                raise ValueError(f"Unsupported heading level: {level}")
            heading = Paragraph(rich(data[2]), styles[{1: "title", 2: "h2", 3: "h3"}[level]])
            if level == 3 and data[1][0] == "ki-und-experiment":
                heading.guide_bookmark = data[1][0]
                heading.guide_title = plain(data[2])
                heading.guide_outline_level = 1
            if level == 2:
                heading.guide_bookmark = data[1][0]
                heading.guide_title = plain(data[2])
            story.append(heading)
        elif kind in {"Para", "Plain"}:
            if current_section == "station-4" and plain(data).startswith("Dein Arbeitsauftrag:"):
                story.append(PageBreak())
            match = None
            if index + 1 < len(blocks) and blocks[index + 1]["t"] == "RawBlock":
                match = WORKSPACE_RE.fullmatch(blocks[index + 1]["c"][1].strip())
            if match:
                # Put a short sentence starter on the first writing line, leaving
                # its remainder and the following ruled lines for handwriting.
                # Long prompts retain a separate heading so text never overlaps.
                if pdfmetrics.stringWidth(plain(data), "GuideBold", 11) < CONTENT_WIDTH - 70:
                    story.append(WritingLines(
                        int(match.group(1)), rich(data), plain(data), styles["prompt"],
                    ))
                else:
                    story.append(KeepTogether([
                        Paragraph(rich(data), styles["prompt"]), WritingLines(int(match.group(1))),
                    ]))
                index += 1
            else:
                paragraph = Paragraph(rich(data), styles["body"])
                keep = plain(data).startswith("So liest du die Formeln:") or (current_section == "glossar" and plain(data).startswith("["))
                story.append(KeepTogether([paragraph]) if keep else paragraph)
        elif kind == "BlockQuote":
            quote = []
            for quoted in data:
                if quoted["t"] not in {"Para", "Plain"}:
                    raise ValueError("Unexpected block inside guide quote")
                quote.append(Paragraph(rich(quoted["c"]), styles["quote"]))
            box = Table([[quote]], colWidths=[CONTENT_WIDTH], spaceBefore=5, spaceAfter=12)
            box.setStyle(TableStyle([
                ("BACKGROUND", (0, 0), (-1, -1), PALE),
                ("LINEBEFORE", (0, 0), (0, -1), 2.5, TEAL),
                ("LEFTPADDING", (0, 0), (-1, -1), 12),
                ("RIGHTPADDING", (0, 0), (-1, -1), 11),
                ("TOPPADDING", (0, 0), (-1, -1), 10),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 10),
            ]))
            story.append(box)
        elif kind in {"BulletList", "OrderedList"}:
            items = data if kind == "BulletList" else data[1]
            start = 1 if kind == "BulletList" else data[0][0]
            for number, item_blocks in enumerate(items, start=start):
                if any(b["t"] not in {"Plain", "Para"} for b in item_blocks):
                    raise ValueError("Guide lists currently support paragraph items only")
                text = "<br/>".join(rich(b["c"]) for b in item_blocks)
                bullet = "•" if kind == "BulletList" else f"{number}."
                story.append(Paragraph(text, styles["list"], bulletText=bullet))
            story.append(Spacer(1, 3))
        elif kind == "Table":
            story.append(table_flowable(block, styles))
        elif kind == "Figure":
            story.append(figure_flowable(block, styles))
        elif kind == "RawBlock":
            match = WORKSPACE_RE.fullmatch(data[1].strip())
            if not match:
                raise ValueError(f"Unexpected raw block: {data[1]}")
            story.append(WritingLines(int(match.group(1))))
        else:
            raise ValueError(f"Unsupported guide block: {kind}")
        index += 1
    return story


def build_pdf(ast: dict, source_hash: str, font_dir: Path) -> bytes:
    register_fonts(font_dir)
    target = io.BytesIO()
    doc = GuideDocument(target, source_hash, asset_hashes(ast))

    def deterministic_canvas(*args, **kwargs):
        kwargs["invariant"] = 1
        kwargs["pageCompression"] = 1
        return canvas.Canvas(*args, **kwargs)

    doc.build(pdf_story(ast, make_styles()), canvasmaker=deterministic_canvas)
    return target.getvalue()


HTML_STYLE = """
:root{font:17px/1.65 system-ui,-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;color:#20333e;background:#edf2f5;color-scheme:light}
*{box-sizing:border-box}body{margin:0}.page{max-width:980px;margin:28px auto;padding:0 24px}
.guide-tools,main{background:#fff;border:1px solid #d6e0e6;border-radius:12px;padding:26px 32px}
.guide-tools{border-top:5px solid #17677f;margin-bottom:24px}.kicker{color:#17677f;font-size:.84rem;font-weight:750;letter-spacing:.05em;text-transform:uppercase;margin:0 0 8px}
.actions{display:flex;flex-wrap:wrap;gap:10px;margin:16px 0}.actions a,.actions button{font:inherit;font-weight:650;padding:9px 14px;border:1px solid #17677f;border-radius:7px;text-decoration:none;background:#fff;color:#175d75;cursor:pointer}.actions .primary{background:#17677f;color:white}
a{color:#125f7b;text-underline-offset:3px;overflow-wrap:anywhere}a:focus-visible,button:focus-visible{outline:3px solid #c78000;outline-offset:3px}
.contents{display:flex;flex-wrap:wrap;gap:7px;margin:16px 0 0}.contents a{font-size:.87rem;line-height:1.35;padding:7px 10px;border:1px solid #c7d7df;border-radius:5px;text-decoration:none}
h1{font-size:2rem;line-height:1.2;color:#17677f;letter-spacing:-.02em;margin:4px 0 28px}h2{font-size:1.45rem;line-height:1.3;margin:0 0 20px}h3{font-size:1.12rem;line-height:1.4;color:#17677f;margin:24px 0 12px}
.level2{padding-top:28px;margin-top:30px;border-top:1px solid #dce5eb;scroll-margin-top:24px}.level2:first-of-type{padding-top:0;margin-top:0;border-top:0}
p,ul,ol{margin:14px 0}li{margin:8px 0}code{font:.92em ui-monospace,monospace;background:#eff4f7;border-radius:3px;padding:.1em .3em}
figure{margin:20px 0;break-inside:avoid}figure img{display:block;width:100%;height:auto}figcaption{font-size:.9rem;line-height:1.55;color:#486370;margin-top:8px}
table{border-collapse:collapse;width:100%;margin:20px 0;font-size:.93rem;table-layout:fixed}th,td{text-align:left;vertical-align:top;padding:10px 12px;border:1px solid #d5e0e7;overflow-wrap:anywhere}th{background:#e8f1f5;color:#175d75}tbody tr:nth-child(even){background:#f8fafb}td p,th p{margin:0}
blockquote{margin:20px 0;padding:12px 17px;border-left:4px solid #17677f;background:#eef7fa}blockquote p:first-child{margin-top:0}blockquote p:last-child{margin-bottom:0}
.workspace{height:calc(var(--lines)*2.1rem);margin:7px 0 20px;background:repeating-linear-gradient(to bottom,transparent 0,transparent calc(2.1rem - 1px),#c7d7df calc(2.1rem - 1px),#c7d7df 2.1rem);break-inside:avoid}
.small,footer{font-size:.87rem;color:#486370}footer{margin:20px 6px}
@media(max-width:600px){:root{font-size:16px}.page{margin:10px auto;padding:0 10px}.guide-tools,main{padding:20px 17px;border-radius:8px}.actions{display:grid;grid-template-columns:1fr}.actions a{text-align:center}h1{font-size:1.6rem}h2{font-size:1.3rem}table{font-size:.87rem}th,td{padding:7px}.contents a{font-size:.85rem}}
@page{size:A4;margin:18mm}
@media print{:root{background:white;color:black;font-size:10.5pt;line-height:1.4}.page{max-width:none;margin:0;padding:0}.guide-tools,footer{display:none}main{border:0;padding:0}.level2{break-before:page;margin:0;padding:0;border:0}.level2:first-of-type{break-before:auto}h1{font-size:22pt;margin-bottom:18pt}h2{font-size:16pt;break-after:avoid}h3{font-size:12pt;break-after:avoid}p{orphans:3;widows:3}table{font-size:9.5pt}th,td{padding:7pt}tr,blockquote{break-inside:avoid}.workspace{height:calc(var(--lines)*7.1mm);background:repeating-linear-gradient(to bottom,transparent 0,transparent calc(7.1mm - .2mm),#a6bbc5 calc(7.1mm - .2mm),#a6bbc5 7.1mm);print-color-adjust:exact}a{color:inherit}}
"""


def build_html(ast: dict, source_hash: str) -> bytes:
    body = pandoc("--from=json", "--to=html5", "--section-divs", "--wrap=none",
                  stdin=json.dumps(ast, ensure_ascii=False))

    def workspace(match: re.Match) -> str:
        count = match.group(1)
        return (f'<div class="workspace" style="--lines:{count}" role="group" '
                f'aria-label="Platz für eigene Notizen: {count} Zeilen"></div>')

    body = WORKSPACE_RE.sub(workspace, body)

    def embed_image(match: re.Match) -> str:
        path = image_path(html.unescape(match.group(2)))
        mime = "image/svg+xml" if path.suffix == ".svg" else "image/png"
        data = base64.b64encode(path.read_bytes()).decode("ascii")
        return match.group(1) + "data:" + mime + ";base64," + data + match.group(3)

    body = re.sub(r'(<img\b[^>]*\bsrc=")([^"]+)(")', embed_image, body)
    asset_meta = html.escape(json.dumps(asset_hashes(ast), sort_keys=True), quote=True)
    nav_links = []
    for section, label in zip(SECTION_IDS, SECTION_LABELS):
        nav_links.append(f'<a href="#{section}">{html.escape(label)}</a>')
        if section == "modelllesen":
            nav_links.append('<a href="#ki-und-experiment">KI &amp; Experiment: Hintergrund</a>')
    nav = "\n".join(nav_links)
    output = f'''<!doctype html>
<html lang="de"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="description" content="Forschungsskriptum für die Sekundarstufe II: verständlicher Einstieg und Begleitung zu den fünf Forschungsstationen im COX-LAB.">
<meta name="source-sha256" content="{source_hash}">
<meta name="asset-sha256" content="{asset_meta}">
<title>COX-LAB - Forschungsskriptum SEK2 V1.2</title>
<style>{HTML_STYLE}</style></head>
<body><div class="page">
<header class="guide-tools"><p class="kicker">COX-LAB · Forschungsskriptum SEK2 · V1.2</p>
<p>Zum Vorbereiten, Mitlesen und Ausdrucken. Die Schreibfelder sind für eigene Notizen auf dem Ausdruck vorgesehen; am Bildschirm kannst du die Notizfelder der App nutzen.</p>
<div class="actions"><a class="primary" href="{STEM}.pdf" target="_blank" rel="noopener">PDF öffnen</a><a href="{STEM}.md" download>Markdown herunterladen</a><button type="button" onclick="window.print()">Drucken / als PDF speichern</button></div>
<p class="small"><a href="{STEM}_Material.zip" download>Materialpaket herunterladen (Markdown mit Abbildung, PDF und HTML)</a></p>
<nav class="contents" aria-label="Abschnitte des Forschungsskriptums">{nav}</nav></header>
<main>{body}</main>
<footer>Die Markdown-Datei ist die gemeinsame Inhaltsquelle dieser Lesefassung und des gesetzten PDFs. Skriptum V1.2 für COX-LAB V0.5c.</footer>
</div></body></html>
'''
    return output.encode("utf-8")


def build_bundle(ast: dict, outputs: dict[str, bytes]) -> bytes:
    """Keep the Markdown's relative figure link intact for local editing."""
    entries = {
        str(SOURCE.relative_to(ROOT)): SOURCE.read_bytes(),
        "LIESMICH.txt": (
            "COX-LAB Forschungsskriptum SEK2 V1.2\n\n"
            "Die Dateien liegen unter docs/unterricht/. PDF oder HTML lassen sich\n"
            "direkt oeffnen. Die HTML-Lesefassung enthaelt die Abbildung bereits.\n"
            "Die Markdown-Datei verweist relativ auf assets/unterricht/.\n"
            "Bitte beim Bearbeiten diese Ordnerstruktur beibehalten, damit die\n"
            "Abbildung auch im Markdown angezeigt werden kann.\n\n"
            "Das Paket enthaelt das Skriptum, keine lokale Kopie der 3D-App.\n"
        ).encode("utf-8"),
    }
    for name, content in outputs.items():
        if name.endswith(".html"):
            # The extracted copy must not offer a missing, recursive ZIP of itself.
            content = re.sub(
                r'<p class="small"><a href="[^"]+_Material\.zip" download>.*?</a></p>\n',
                "", content.decode("utf-8"),
            ).encode("utf-8")
        entries[str((OUTPUT / name).relative_to(ROOT))] = content
    for relative in asset_hashes(ast):
        entries[relative] = (ROOT / relative).read_bytes()
    target = io.BytesIO()
    with zipfile.ZipFile(target, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for name, content in sorted(entries.items()):
            info = zipfile.ZipInfo(name, date_time=(2026, 12, 4, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            archive.writestr(info, content)
    return target.getvalue()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Compare generated outputs without changing them")
    parser.add_argument("--font-dir", type=Path, default=Path("/usr/share/fonts/truetype/liberation"))
    args = parser.parse_args()
    ast, source_hash = load_ast()
    outputs = {
        f"{STEM}.pdf": build_pdf(ast, source_hash, args.font_dir),
        f"{STEM}.html": build_html(ast, source_hash),
    }
    outputs[f"{STEM}_Material.zip"] = build_bundle(ast, outputs)
    mismatches = []
    for name, content in outputs.items():
        path = OUTPUT / name
        if args.check:
            equal = path.is_file() and path.read_bytes() == content
            print(f"{'IDENTICAL' if equal else 'DIFFERS'} {path.relative_to(ROOT)}")
            if not equal:
                mismatches.append(name)
        else:
            path.write_bytes(content)
            print(f"WROTE {path.relative_to(ROOT)} ({len(content)} bytes)")
    if mismatches:
        raise SystemExit("Generated files differ: " + ", ".join(mismatches))


if __name__ == "__main__":
    main()
