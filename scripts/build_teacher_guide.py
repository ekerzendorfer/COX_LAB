#!/usr/bin/env python3
"""Build the teacher guide as PDF, standalone HTML and editable material bundle.

The Markdown manuscript is the sole text source. The build uses Pandoc,
ReportLab, Pillow and the DejaVu Sans font family; it performs no network calls.
Run build_teacher_figures.py first when the figures change. --check compares all
outputs byte for byte in the same software/font environment.
"""
from __future__ import annotations

import argparse
import base64
import copy
import hashlib
import html
import io
import json
from pathlib import Path
import re
from urllib.parse import urljoin, urlsplit
import zipfile

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.platypus import (
    BaseDocTemplate, CondPageBreak, Frame, Image as PDFImage, KeepTogether, PageBreak,
    PageTemplate, Paragraph, Spacer, Table, TableStyle,
)
from reportlab.platypus.tableofcontents import TableOfContents

from build_research_guide import pandoc, plain, rich, table_rows, table_text, image_nodes

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / 'docs/unterricht'
STEM = 'COX_LAB_Lehrkraefteband_V1.0'
SOURCE = OUTPUT / f'{STEM}.md'
WEB_BASE = 'https://ekerzendorfer.github.io/COX_LAB/docs/unterricht/'
FIGURES = OUTPUT / 'lehrkraefte_v1'
PAGE_W, PAGE_H = A4
MX, MT, MB = 18 * mm, 22 * mm, 18 * mm
WIDTH = PAGE_W - 2 * MX
HEIGHT = PAGE_H - MT - MB
INK = colors.HexColor('#20333e')
TEAL = colors.HexColor('#17677f')
MUTED = colors.HexColor('#486370')
PALE = colors.HexColor('#eef7fa')
RULE = colors.HexColor('#c7d7df')


def sha(content: bytes) -> str:
    return hashlib.sha256(content).hexdigest()


def fonts(font_dir: Path):
    names = {'Guide':'DejaVuSans.ttf', 'GuideBold':'DejaVuSans-Bold.ttf',
             'GuideItalic':'DejaVuSans-Oblique.ttf',
             'GuideBoldItalic':'DejaVuSans-BoldOblique.ttf',
             'GuideMono':'DejaVuSansMono.ttf'}
    for name, filename in names.items():
        pdfmetrics.registerFont(TTFont(name, str(font_dir / filename)))
    pdfmetrics.registerFontFamily('Guide', normal='Guide', bold='GuideBold',
                                  italic='GuideItalic', boldItalic='GuideBoldItalic')


def styles():
    body = ParagraphStyle('teacher-body', fontName='Guide', fontSize=11,
                          leading=15, textColor=INK, spaceAfter=8,
                          allowWidows=0, allowOrphans=0)
    result = {'body':body}
    result['title'] = ParagraphStyle('teacher-title', parent=body, fontName='GuideBold',
                                     fontSize=25, leading=31, textColor=TEAL,
                                     spaceAfter=18, keepWithNext=True)
    result['subtitle'] = ParagraphStyle('teacher-subtitle', parent=body,
                                        fontName='GuideBold', fontSize=16, leading=21,
                                        spaceAfter=16, keepWithNext=True)
    result['h2'] = ParagraphStyle('teacher-h2', parent=body, fontName='GuideBold',
                                  fontSize=18, leading=23, spaceBefore=18, spaceAfter=14,
                                  keepWithNext=True)
    result['h3'] = ParagraphStyle('teacher-h3', parent=body, fontName='GuideBold',
                                  fontSize=12.4, leading=17, textColor=TEAL,
                                  spaceBefore=10, spaceAfter=7, keepWithNext=True)
    result['h4'] = ParagraphStyle('teacher-h4', parent=result['h3'], fontSize=11.4)
    result['list'] = ParagraphStyle('teacher-list', parent=body, leftIndent=15,
                                    bulletIndent=0, spaceAfter=5)
    result['caption'] = ParagraphStyle('teacher-caption', parent=body, fontSize=9.6,
                                       leading=13, textColor=MUTED, spaceBefore=6,
                                       spaceAfter=13)
    result['table'] = ParagraphStyle('teacher-table', parent=body, fontSize=10.2,
                                     leading=13.8, spaceAfter=0, allowWidows=1,
                                     allowOrphans=1)
    result['tablehead'] = ParagraphStyle('teacher-tablehead', parent=result['table'],
                                         fontName='GuideBold', textColor=TEAL)
    result['quote'] = ParagraphStyle('teacher-quote', parent=body, fontSize=10.8,
                                     leading=15, spaceAfter=0)
    result['sources'] = ParagraphStyle('teacher-sources', parent=body, fontSize=10,
                                       leading=13, spaceAfter=6)
    result['toc'] = ParagraphStyle('teacher-toc', parent=body, fontSize=11.2,
                                   leading=16, spaceBefore=5, spaceAfter=7,
                                   rightIndent=26, firstLineIndent=0)
    return result


def mapped_links(value):
    """Use public URLs for repository links so a downloaded PDF remains usable."""
    result = copy.deepcopy(value)
    def visit(node):
        if isinstance(node, dict):
            if node.get('t') == 'Link':
                href = node['c'][2][0]
                if not href.startswith('#') and not urlsplit(href).scheme:
                    node['c'][2][0] = urljoin(WEB_BASE, href)
            for child in node.values():
                visit(child)
        elif isinstance(node, list):
            for child in node:
                visit(child)
    visit(result)
    return result


class TeacherDocument(BaseDocTemplate):
    def __init__(self, stream, source_hash):
        super().__init__(stream, pagesize=A4, leftMargin=MX, rightMargin=MX,
                         topMargin=MT, bottomMargin=MB,
                         title='COX-LAB: Wirkstoffbindung verstehen und KI-Ergebnisse prüfen',
                         author='COX-LAB / CHEMIE mit KI',
                         subject='Lehrkräfteband AHS SEK2 V1.0; Markdown SHA-256 ' + source_hash,
                         creator='COX-LAB build_teacher_guide.py')
        self.addPageTemplates(PageTemplate(id='teacher', frames=[Frame(
            MX, MB, WIDTH, HEIGHT, leftPadding=0, rightPadding=0,
            topPadding=0, bottomPadding=0)], onPage=self.decorate))

    @staticmethod
    def decorate(c, doc):
        c.saveState()
        c.setFont('GuideBold', 8)
        c.setFillColor(TEAL)
        c.drawString(MX, PAGE_H - 13 * mm, 'COX-LAB  |  LEHRKRÄFTEBAND AHS SEK2')
        c.setFont('Guide', 8)
        c.drawRightString(PAGE_W-MX, PAGE_H-13*mm, 'Wirkstoffbindung und KI')
        c.setStrokeColor(RULE)
        c.line(MX, PAGE_H-16*mm, PAGE_W-MX, PAGE_H-16*mm)
        c.setFillColor(MUTED)
        c.drawString(MX, 10.5 * mm, 'Band V1.0  ·  App V0.5e  ·  4. Dezember 2026')
        c.drawRightString(PAGE_W-MX, 10.5 * mm, f'Seite {doc.page}')
        c.restoreState()

    def afterFlowable(self, flowable):
        key = getattr(flowable, 'teacher_key', None)
        if key:
            self.canv.bookmarkPage(key)
            level = getattr(flowable, 'teacher_level', 0)
            self.canv.addOutlineEntry(flowable.teacher_title, key, level=level, closed=False)
            if level == 0:
                self.notify('TOCEntry', (0, flowable.teacher_title, self.page, key))


def make_table(block, st):
    rows, header_count = table_rows(block)
    ncols = len(rows[0][1])
    first = plain(rows[0][1][0][4][0]['c'])
    if first == 'Zeitrahmen':
        proportions = [.19, .41, .40]
    elif first.startswith('Atompaar'):
        proportions = [.37, .22, .41]
    elif ncols == 4:
        proportions = [.40, .18, .19, .23]
    elif ncols == 3:
        proportions = [.37, .29, .34]
    elif first == 'Begriff':
        proportions = [.27, .73]
    else:
        proportions = [.36, .64]
    if len(proportions) != ncols:
        raise ValueError(f'Unsupported column configuration: {first}')
    cells = [[Paragraph(table_text(cell).replace('AlphaFold-Modell 0', 'AlphaFold-<br/>Modell 0')
                        if i < header_count else table_text(cell),
                        st['tablehead' if i < header_count else 'table'])
              for cell in row[1]] for i, row in enumerate(rows)]
    table = Table(cells, colWidths=[WIDTH*p for p in proportions],
                  repeatRows=header_count, hAlign='LEFT', spaceBefore=6, spaceAfter=13)
    commands = [('VALIGN',(0,0),(-1,-1),'TOP'),
                ('LEFTPADDING',(0,0),(-1,-1),7),('RIGHTPADDING',(0,0),(-1,-1),7),
                ('TOPPADDING',(0,0),(-1,-1),6),('BOTTOMPADDING',(0,0),(-1,-1),6),
                ('BOX',(0,0),(-1,-1),.6,RULE),('INNERGRID',(0,0),(-1,-1),.35,RULE)]
    if header_count:
        commands.append(('BACKGROUND',(0,0),(-1,header_count-1),PALE))
    for i in range(header_count, len(rows)):
        if i % 2 == 0:
            commands.append(('BACKGROUND',(0,i),(-1,i),colors.HexColor('#f8fafb')))
    table.setStyle(TableStyle(commands))
    return table


def make_figure(block, st):
    images = list(image_nodes(block))
    if len(images) != 1:
        raise ValueError('Each figure must have exactly one image')
    source = images[0]['c'][2][0]
    path = (OUTPUT / source).resolve()
    if not path.is_relative_to(FIGURES) or not path.is_file():
        raise ValueError('Figure must be a local, generated teacher asset: ' + source)
    pw, ph = ImageReader(str(path)).getSize()
    width = WIDTH
    caption = ' '.join(rich(b['c']) for b in block['c'][1][1])
    cp = Paragraph(caption, st['caption'])
    _, ch = cp.wrap(width, HEIGHT)
    height = width * ph / pw
    max_height = HEIGHT - ch - 24
    if height > max_height:
        width *= max_height/height
        height = max_height
    return KeepTogether([Spacer(1,6),
                         PDFImage(str(path), width=width, height=height, hAlign='CENTER', lazy=0), cp])


def make_story(ast, st):
    story = []
    main_seen = False
    in_sources = False
    def ordinary(block, depth=0):
        kind, data = block['t'], block.get('c')
        if kind in {'Para','Plain'}:
            paragraph = Paragraph(rich(data), st['sources' if in_sources else 'body'])
            return [KeepTogether([paragraph])] if in_sources else [paragraph]
        if kind == 'Table':
            return [make_table(block, st)]
        if kind == 'Figure':
            return [make_figure(block, st)]
        if kind == 'BlockQuote':
            contents = []
            for item in data:
                if item['t'] in {'Para','Plain'}:
                    contents.append(Paragraph(rich(item['c']), st['quote']))
                else:
                    contents.extend(ordinary(item, depth))
            box = Table([[contents]], colWidths=[WIDTH], spaceBefore=5, spaceAfter=12)
            box.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,-1),PALE),
                                     ('LINEBEFORE',(0,0),(0,-1),2.5,TEAL),
                                     ('LEFTPADDING',(0,0),(-1,-1),11),
                                     ('RIGHTPADDING',(0,0),(-1,-1),11),
                                     ('TOPPADDING',(0,0),(-1,-1),9),
                                     ('BOTTOMPADDING',(0,0),(-1,-1),9)]))
            return [box]
        if kind in {'BulletList','OrderedList'}:
            items = data if kind == 'BulletList' else data[1]
            start = 1 if kind == 'BulletList' else data[0][0]
            output = []
            style = st['list'] if depth == 0 else ParagraphStyle(
                'nested-list', parent=st['list'], leftIndent=15*(depth+1), bulletIndent=15*depth)
            for n, items_blocks in enumerate(items, start=start):
                bullet = '•' if kind == 'BulletList' else f'{n}.'
                first = True
                for item in items_blocks:
                    if item['t'] in {'Plain','Para'}:
                        output.append(Paragraph(rich(item['c']), style,
                                                bulletText=bullet if first else None))
                        first = False
                    else:
                        output.extend(ordinary(item, depth+1))
            output.append(Spacer(1,3))
            return output
        if kind == 'HorizontalRule':
            return [Spacer(1,10)]
        if kind == 'RawBlock' and data[0] == 'html' and data[1].strip().startswith('<!--'):
            return []
        raise ValueError('Unsupported teacher block: '+kind)

    for block in ast['blocks']:
        if block['t'] != 'Header':
            story.extend(ordinary(block))
            continue
        level, attr, inlines = block['c']
        title = plain(inlines)
        is_chapter = level == 2 and re.match(r'^\d+\.', title)
        if is_chapter:
            in_sources = title.startswith('13.')
            if not main_seen:
                story += [PageBreak(), Paragraph('Inhalt und Orientierung', st['h2']),
                          Paragraph('Die Kapitel 1–2 unterstützen die Planung. Kapitel 3–5 bieten den fachlichen Hintergrund; Kapitel 6–8 begleiten die drei Bereiche der App. Die weiteren Kapitel helfen bei Auswertung, Differenzierung und Unterrichtserprobung.', st['body']), Spacer(1,12)]
                toc = TableOfContents()
                toc.levelStyles = [st['toc']]
                toc.dotsMinLevel = 0
                story.append(toc)
                story.append(PageBreak())
            else:
                story.append(CondPageBreak(220))
            main_seen = True
        style = st['title' if level == 1 else 'subtitle' if level == 2 and not is_chapter
                   else 'h2' if level == 2 else 'h3' if level == 3 else 'h4']
        heading = Paragraph(rich(inlines), style)
        if main_seen and level in {2,3}:
            heading.teacher_key = attr[0]
            heading.teacher_title = title
            heading.teacher_level = level - 2
        story.append(heading)
    return story


def build_pdf(ast, source_hash, font_dir):
    fonts(font_dir)
    stream = io.BytesIO()
    doc = TeacherDocument(stream, source_hash)
    def deterministic_canvas(*args, **kwargs):
        kwargs['invariant'] = 1
        kwargs['pageCompression'] = 1
        return canvas.Canvas(*args, **kwargs)
    doc.multiBuild(make_story(mapped_links(ast), styles()), canvasmaker=deterministic_canvas)
    return stream.getvalue(), doc.page


CSS = '''
:root{font:17px/1.65 system-ui,-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;color:#20333e;background:#edf2f5;color-scheme:light}
*{box-sizing:border-box}body{margin:0}.page{max-width:1050px;margin:28px auto;padding:0 24px}main,.tools{background:white;border:1px solid #d6e0e6;border-radius:12px;padding:28px 36px}.tools{border-top:5px solid #17677f;margin-bottom:24px}.kicker{color:#17677f;font-size:.85rem;font-weight:750;letter-spacing:.04em;text-transform:uppercase}.actions{display:flex;flex-wrap:wrap;gap:10px;margin:14px 0}.actions a,.actions button{font:inherit;font-weight:650;padding:9px 13px;border:1px solid #17677f;border-radius:7px;background:white;color:#175d75;text-decoration:none;cursor:pointer}.actions .primary{background:#17677f;color:white}
a{color:#125f7b;text-underline-offset:3px;overflow-wrap:anywhere}a:focus-visible,button:focus-visible{outline:3px solid #c78000;outline-offset:3px}h1{font-size:2rem;line-height:1.25;color:#17677f;letter-spacing:-.02em}h2{font-size:1.45rem;line-height:1.35;margin:0 0 20px}h3{font-size:1.13rem;line-height:1.4;color:#17677f;margin:24px 0 12px}.level2{padding-top:30px;margin-top:32px;border-top:1px solid #dce5eb;scroll-margin-top:24px}.level2:first-of-type{padding-top:0;margin-top:0;border-top:0}
p,ul,ol{margin:14px 0}li{margin:7px 0}figure{margin:22px 0;break-inside:avoid}figure img{display:block;width:100%;height:auto}figcaption{font-size:.9rem;line-height:1.55;color:#486370;margin-top:9px}table{border-collapse:collapse;width:100%;margin:20px 0;font-size:.94rem;table-layout:fixed}th,td{text-align:left;vertical-align:top;padding:10px 12px;border:1px solid #d5e0e7;overflow-wrap:anywhere}th{background:#e8f1f5;color:#175d75}tbody tr:nth-child(even){background:#f8fafb}td p,th p{margin:0}blockquote{margin:20px 0;padding:12px 17px;border-left:4px solid #17677f;background:#eef7fa}blockquote p:first-child{margin-top:0}blockquote p:last-child{margin-bottom:0}code{font:.92em ui-monospace,monospace}.small,footer{font-size:.87rem;color:#486370}.contents{columns:2;column-gap:28px;list-style:none;padding-left:0}.contents li{break-inside:avoid;margin:7px 0}.contents a{text-decoration:none}footer{margin:20px 6px}
@media(max-width:650px){:root{font-size:16px}.page{margin:10px auto;padding:0 9px}main,.tools{padding:20px 17px}.contents{columns:1}.actions{display:grid;grid-template-columns:1fr}h1{font-size:1.65rem}h2{font-size:1.3rem}table{font-size:.86rem}th,td{padding:7px}}
@media print{@page{size:A4;margin:17mm}body{background:white;font-size:10.5pt;line-height:1.45}.page{max-width:none;padding:0;margin:0}main{border:0;padding:0}.tools,footer{display:none}h2,h3{break-after:avoid}.level2{border:0;padding-top:0;break-before:page}.level2:first-of-type{break-before:auto}a{color:inherit;text-decoration:none}table{font-size:9.5pt}tr{break-inside:avoid}}
'''


def build_html(ast, source_hash):
    embedded = mapped_links(ast)
    for image in image_nodes(embedded):
        path = (OUTPUT / image['c'][2][0]).resolve()
        if not path.is_relative_to(FIGURES):
            raise ValueError('Unsupported HTML image path')
        image['c'][2][0] = 'data:image/png;base64,' + base64.b64encode(path.read_bytes()).decode()
    body = pandoc('--from=json', '--to=html5', '--section-divs', stdin=json.dumps(embedded))
    chapters = [b for b in ast['blocks'] if b['t']=='Header' and b['c'][0]==2 and re.match(r'^\d+\.',plain(b['c'][2]))]
    toc = ''.join(f'<li><a href="#{html.escape(b["c"][1][0],quote=True)}">{html.escape(plain(b["c"][2]))}</a></li>' for b in chapters)
    return f'''<!doctype html>
<html lang="de"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="description" content="Lehrkräfteband für COX-LAB: fachlicher Hintergrund, sieben Abbildungen, Unterrichtsplanung und ausführliche Begleitung aller Forschungsstationen.">
<meta name="cox-source-sha256" content="{source_hash}"><title>COX-LAB · Lehrkräfteband AHS SEK2 V1.0</title><style>{CSS}</style></head>
<body><div class="page"><header class="tools"><p class="kicker">Für Lehrkräfte · AHS SEK2 · Version 1.0</p>
<p>Fachlicher Hintergrund, Unterrichtsplanung und Begleitung der Forschungsstationen. Diese HTML-Datei enthält alle sieben Abbildungen und lässt sich auch ohne Internet lesen; App- und Quellenlinks benötigen eine Verbindung.</p>
<div class="actions"><a class="primary" href="{STEM}.pdf">PDF zum Drucken</a><a href="{STEM}.md">Markdown bearbeiten</a><a href="{STEM}_Material.zip">Materialpaket mit Abbildungen</a><a href="https://ekerzendorfer.github.io/COX_LAB/index.html?v=0.5e">Zur App</a><button type="button" onclick="window.print()">Seite drucken</button></div>
<nav aria-label="Inhaltsverzeichnis"><ol class="contents">{toc}</ol></nav></header><main>{body}</main>
<footer>Stand 4. Dezember 2026 · Begleitung zu COX-LAB V0.5e. PDF, HTML und Markdown beruhen auf demselben Manuskript. Quellen- und Nutzungshinweise stehen in Kapitel 13.</footer></div></body></html>'''.encode('utf-8')


def material_zip(outputs):
    entries = {SOURCE.name:SOURCE.read_bytes(), **{p.name:c for p,c in outputs.items()}}
    for path in sorted(FIGURES.iterdir()):
        if path.suffix in {'.png','.svg','.json'}:
            entries[str(path.relative_to(OUTPUT))] = path.read_bytes()
    entries['LIESMICH.txt'] = (
        'COX-LAB – Lehrkräfteband V1.0\n\n'
        'PDF: Druckfassung. HTML: eigenständig lesbar, alle Abbildungen eingebettet.\n'
        'Markdown: bearbeitbare Textquelle; den Unterordner lehrkraefte_v1 beibehalten.\n'
        'Die Abbildungen liegen als PNG und SVG bei. Quellen: Kapitel 13 und Figurenmanifest.\n'
        'Für App und externe Quellen ist Internet erforderlich.\n\n'
        'AlphaFold-basierte Daten und abgeleitete Abbildungen unterliegen den\n'
        'AlphaFold Server Output Terms: https://alphafoldserver.com/output-terms\n'
        'Es werden hier keine zusätzlichen Rechte an diesen Ausgaben eingeräumt.\n'
        'Methodik und weitere Quellenhinweise im Lehrkräfteband erhalten.\n'
    ).encode('utf-8')
    stream = io.BytesIO()
    with zipfile.ZipFile(stream, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for name, content in sorted(entries.items()):
            info = zipfile.ZipInfo(name, date_time=(2026,12,4,0,0,0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            archive.writestr(info, content)
    return stream.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true')
    parser.add_argument('--font-dir',type=Path,default=Path('/usr/share/fonts/truetype/dejavu'))
    args = parser.parse_args()
    source = SOURCE.read_bytes()
    ast = json.loads(pandoc('--from=markdown','--to=json',stdin=source.decode('utf-8')))
    figure_list = list(image_nodes(ast))
    if len(figure_list)!=7:
        raise ValueError('Expected seven source-based figures')
    pdf, pages = build_pdf(ast, sha(source), args.font_dir)
    outputs = {OUTPUT/f'{STEM}.pdf':pdf, OUTPUT/f'{STEM}.html':build_html(ast,sha(source))}
    manifest = {'schema':'cox-teacher-guide','version':'1.0','app_version':'0.5e',
                'source':SOURCE.name,'source_sha256':sha(source),'pages':pages,
                'figures':7,'chapters':13,
                'builder_sha256':sha(Path(__file__).read_bytes()),
                'figure_manifest_sha256':sha((FIGURES/'figures-manifest.json').read_bytes()),
                'artifacts':{p.name:{'sha256':sha(content),'bytes':len(content)} for p,content in outputs.items()}}
    outputs[OUTPUT/f'{STEM}_manifest.json'] = (json.dumps(manifest,ensure_ascii=False,indent=2)+'\n').encode('utf-8')
    outputs[OUTPUT/f'{STEM}_Material.zip'] = material_zip(outputs)
    for path, content in outputs.items():
        if args.check:
            if not path.is_file() or path.read_bytes()!=content:
                raise SystemExit('Not reproducible: '+str(path.relative_to(ROOT)))
        else:
            path.write_bytes(content)
    print(json.dumps({'status':'verified' if args.check else 'built', 'pages':pages,
                      'figures':7,'files':[str(p.relative_to(ROOT)) for p in outputs]},ensure_ascii=False))


if __name__ == '__main__':
    main()
