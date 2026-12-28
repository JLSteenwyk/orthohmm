"""Build a private, editable manuscript from a paragraph inventory and verified plates."""
from datetime import datetime
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from docx import Document
from docx.enum.style import WD_STYLE_TYPE
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_TAB_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.shared import Pt, RGBColor
import pymupdf as pdf

from legend import FIGURES, title
from plate_book import AUTHOR, PAPER, W, H, X, check


INK, DARK, TEAL, LINK = "181E21", "163144", "006257", "154F77"
FIRST_PAGE = ["TITLE", "SUBTITLE", "NORMAL_TEXT", "NORMAL_TEXT", "HEADING_1", "NORMAL_TEXT"]
DOC = "OrthoHMM2-NAR"
LINKS = re.compile(r"https?://[^\s,;)]+(?<![.:])")
MAIN = ("1","2","3","4")


def manuscript(source):
    blocks = json.loads(source.read_text(encoding="utf-8"))
    check([k["tag"] for k in blocks[:6]]==FIRST_PAGE, "Front matter")
    check(blocks[0]["value"]==PAPER and blocks[1]["value"].rstrip("1")==AUTHOR, "Title or author")
    check(blocks[4]["value"]=="Abstract" and len(blocks[5]["value"].split()) <= 200, "Abstract")
    check(not re.search(r"\(\d+(?:[-,]\d+)*\)",blocks[5]["value"]), "Abstract citation")
    parts = [k["part"] for k in blocks]
    check(parts==sorted(parts), "Reading order")
    text = "\n".join(r["value"] for r in blocks if r["tag"]!="REF")
    check(not re.search(r"\b(?:I|[Ww]e|[Oo]ur|[Mm]y|[Uu]s)\b", text), "First person")
    refs = [r["value"] for r in blocks if r["tag"]=="REF"]
    citations = []
    for series in re.findall(r"\((\d+(?:[-,]\d+)*)\)",text):
        for item in series.split(","):
            a,b = (int(v) for v in (item.split("-")[0],item.split("-")[-1]))
            check(1 <= a <= b <= len(refs), "Invalid citation range")
            citations.extend(range(a,b+1))
    check(list(dict.fromkeys(citations)) == list(range(1,len(refs)+1)), "Citation order or coverage")
    check(all(row.startswith(str(i)+". ") for i,row in enumerate(refs,1)), "Reference numbering")
    doi = [LINKS.findall(r) for r in refs]
    check(all(len(x)==1 and x[0].startswith("https://doi.org/") for x in doi), "DOI links")
    check(len({x[0].lower() for x in doi})==len(doi), "Repeated DOI")
    return blocks


def verify_links(blocks, links):
    expected = {link for row in blocks for link in LINKS.findall(row["value"])}
    found = {link for link in links if link and link.startswith(("https://", "http://"))}
    check(expected == found, "Exported web links differ from the source")


def font(f, size, color, bold=False):
    f.name="Arial"
    f.size=Pt(size)
    f.bold=bold
    f.color.rgb=RGBColor.from_string(color)


def initialize():
    doc = Document()
    meta = doc.core_properties
    meta.title,meta.author = PAPER,AUTHOR
    meta.created = meta.modified = datetime(2026,12,27)
    meta.comments = ""
    page = doc.sections[0]
    page.page_width,page.page_height = Pt(W),Pt(H)
    page.left_margin = page.right_margin = Pt(X)
    page.top_margin = Pt(55)
    page.bottom_margin = Pt(54)
    page.header_distance = page.footer_distance = Pt(23)
    for k,size,color,bold,above,below,keep in [
            ("Normal",11,INK,False,0,6,False), ("Paper",19,DARK,True,0,10,True),
            ("Author name",12,TEAL,True,0,4,True), ("Address",10,INK,False,0,3,True),
            ("Heading 1",14,DARK,True,10,5,True), ("Heading 2",11.5,TEAL,True,7,5,True),
            ("Citation",10,INK,False,0,5,False), ("Plate",12,DARK,True,0,8,True),
            ("Image",9,INK,False,0,7,True), ("Plate notes",10,INK,False,0,6,True),
            ("Description",9.5,DARK,False,0,2,False)]:
        style = doc.styles[k] if k in doc.styles else doc.styles.add_style(k,WD_STYLE_TYPE.PARAGRAPH)
        font(style.font,size,color,bold)
        family=style.element.get_or_add_rPr().rFonts
        for tag in list(family.attrib):
            if tag.lower().endswith("theme"):
                family.attrib.pop(tag)
        pf = style.paragraph_format
        pf.space_before, pf.space_after = Pt(above), Pt(below)
        pf.line_spacing, pf.keep_with_next, pf.widow_control = 1., keep, True
        pf.keep_together = k not in ("Normal","Citation")
        if k == "Citation":
            pf.left_indent, pf.first_line_indent = Pt(19),Pt(-19)
            pf.keep_together = True
    for p in (page.header.paragraphs[0],page.footer.paragraphs[0]):
        p.style = "Normal"
        p.paragraph_format.tab_stops.add_tab_stop(Pt(W-2*X), WD_TAB_ALIGNMENT.RIGHT)
    p = page.header.paragraphs[0]
    font(p.add_run("OrthoHMM2").font,10,TEAL,True)
    font(p.add_run("\tHMM-centered orthology inference").font,9,DARK)
    p = page.footer.paragraphs[0]
    font(p.add_run(AUTHOR+"\t").font,9,DARK)
    field = OxmlElement("w:fldSimple")
    field.set(qn("w:instr"),"PAGE")
    p._p.append(field)
    return doc


def links(p, value):
    offset = 0
    for found in LINKS.finditer(value):
        p.add_run(value[offset:found.start()])
        url = found.group()
        node = OxmlElement("w:hyperlink")
        node.set(qn("r:id"),p.part.relate_to(url,RT.HYPERLINK,is_external=True))
        run = p.add_run(url)
        run.font.color.rgb=RGBColor.from_string(LINK)
        node.append(run._r)
        p._p.append(node)
        offset = found.end()
    p.add_run(value[offset:])


def body(doc, blocks):
    for r in blocks:
        tag, value, i = r["tag"],r["value"],r["part"]
        style = {"TITLE":"Paper","SUBTITLE":"Author name","NORMAL_TEXT":"Normal","REF":"Citation",
                 "HEADING_1":"Heading 1","HEADING_2":"Heading 2"}[tag]
        if i in (5,7):
            style = "Address"
        p = doc.add_paragraph(style=style)
        if i == 3:
            p.add_run(AUTHOR)
            p.add_run("1").font.superscript=True
        elif i == 5 and value.startswith("1, "):
            p.add_run("1").font.superscript=True
            p.add_run(value[1:])
        else:
            if "10\u207b\u2074\u2070" in value:
                left,right = value.split("\u207b\u2074\u2070")
                links(p,left)
                p.add_run("\u221240").font.superscript=True
                links(p,right)
            else:
                links(p,value)


def plates(doc, out):
    with (out/"evidence/verification.json").open() as handle:
        sources = {r["key"]:r for r in json.load(handle)["files"]}
    for key in MAIN:
        path = out/("Figure_"+key)
        record = sources[key]
        check(sha256(path.with_suffix(".pdf").read_bytes()).hexdigest()==record["sha256"], ("Proof",key))
        _, caption, alt = FIGURES[key]
        for ext, value in (("caption",title(key)+". "+caption),("alt",alt)):
            check((out/"evidence"/("Figure_"+key+"."+ext+".txt")).read_text().strip()==value, "Legend")
        p = doc.add_paragraph(title(key),style="Plate")
        p.paragraph_format.page_break_before = True
        p = doc.add_paragraph(style="Image")
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        picture = p.add_run().add_picture(str(path.with_suffix(".png")),width=Pt(W-2*X))
        picture._inline.docPr.set("descr",alt)
        picture._inline.docPr.set("title",title(key))
        doc.add_paragraph(caption,style="Plate notes")
        p = doc.add_paragraph(style="Description")
        p.add_run("Alt text: ").bold = True
        p.add_run(alt)


def make_doc(source,out,folder):
    blocks = manuscript(source)
    document = initialize()
    body(document,blocks)
    plates(document,out)
    folder.mkdir(exist_ok=True)
    path = folder/(DOC+".docx")
    document.save(path)
    parsed = Document(path)
    check([p.text for p in parsed.paragraphs[:len(blocks)]]==[b["value"].replace("\u207b\u2074\u2070","\u221240") for b in blocks], "Word body")
    check(len(parsed.inline_shapes)==len(MAIN), "Images")
    verify_links(blocks, (link.url for p in parsed.paragraphs for link in p.hyperlinks))
    with ZipFile(path) as z:
        for key in MAIN:
            name = "word/media/image"+key+".png"
            check(z.read(name)==(out/("Figure_"+key+".png")).read_bytes(), name)
    return path,blocks


def convert(path,target):
    with TemporaryDirectory() as temp:
        profile = Path(temp)/"lo-profile"
        opts = 'pdf:writer_pdf_Export:{"UseLosslessCompression":{"type":"boolean","value":"true"},' \
               '"ReduceImageResolution":{"type":"boolean","value":"false"}}'
        result = subprocess.run(["soffice", "-env:UserInstallation="+profile.as_uri(),
                                 "--headless","--convert-to",opts,"--outdir",str(target),str(path)],
                                check=True, capture_output=True, timeout=120)
        pdf_path = target/(path.stem+".pdf")
        check(pdf_path.exists(), (result.stdout, result.stderr))
    return pdf_path


def plain(string):
    return "".join(string.split()).replace("\u207b\u2074\u2070","\u221240").replace("\u00ad","").replace("\ufb01","fi").replace("\ufb02","fl")


def figure_links(doc,blocks,placements):
    """Jump from main citations to the plate and from each title to its first call."""
    expected = [m.group(1) for r in blocks if r["tag"]=="NORMAL_TEXT"
                for m in re.finditer(r"\bFigure\s+([1-4])(?:[A-Z])?\b",r["value"])]
    first,found,layout = {},[],[]
    body = pdf.Rect(40,44,W-40,H-44)
    words = [(i,w) for i in range(min(placements.values())-1)
             for w in doc[i].get_text("words",clip=body)]
    for (i,left),(j,right) in zip(words,words[1:]):
        match = re.match(r"([1-4])(?:[A-Z])?\b",right[4])
        if not re.search(r"\bFigure$",left[4]) or not match:
            continue
        key = match[1]
        found.append(key)
        first.setdefault(key,(i,max(0,left[1]-50)))
        target = placements[key]-1
        if i==j and abs(left[1]-right[1])<2 and left[2]<=right[0]:
            layout.append((i,pdf.Rect(left[:4])|pdf.Rect(right[:4]),target,0.))
        else:
            layout.extend(((i,pdf.Rect(left[:4]),target,0.),(j,pdf.Rect(right[:4]),target,0.)))
    check(found==expected and tuple(first)==MAIN,("Figure citations",found,expected))
    for key,(dest,y) in first.items():
        i = placements[key]-1
        a,b = doc[i].get_text("words",clip=body)[:2]
        check((a[4],b[4])==("Figure",key+"."),"Wrong figure heading")
        layout.append((i,pdf.Rect(a[:4])|pdf.Rect(b[:4]),dest,y))
    for i,rect,dest,y in layout:
        doc[i].insert_link({"kind":pdf.LINK_GOTO,"from":rect,"page":dest,"to":pdf.Point(0,y)})
    return layout


def check_figure_links(doc,expected):
    links = [(p.number,r) for p in doc for r in p.get_links() if r["kind"]==pdf.LINK_GOTO]
    check(len(links)==len(expected),"PDF target count")
    for i,rect,dest,y in expected:
        match = [r for n,r in links if n==i and r["page"]==dest
                 and max(abs(a-b) for a,b in zip(rect,r["from"]))<.05]
        check(len(match)==1 and abs(match[0]["to"].y-y)<.05,("PDF target",i,dest))


def review(path,blocks,out):
    """Overlay the original vector plates at the exact position of each Word drawing."""
    doc = pdf.open(path)
    parts = []
    placements = {}
    for i,p in enumerate(doc,1):
        body = p.get_text(sort=True,clip=pdf.Rect(40,44,W-40,H-44))
        check(str(i) in p.get_text(clip=pdf.Rect(W-99,H-45,W,H)),("Page label",i))
        parts.append(plain(body))
        figures = p.get_image_info(xrefs=True)
        if figures:
            key = str(len(placements)+1)
            check(len(figures)==1 and plain(title(key)) in parts[-1],("Figure header",i))
            for item in FIGURES[key][1:]:
                check(plain(item) in parts[-1],("Split caption",i,key))
            pos = pdf.Rect(figures[0]["bbox"])
            path_source = out/("Figure_"+key+".pdf")
            with pdf.open(path_source) as original:
                check(abs(pos.width-original[0].rect.width)<.15 and abs(pos.height-original[0].rect.height)<.2,
                      ("Aspect",pos,original[0].rect))
                p.delete_image(figures[0]["xref"])
                p.show_pdf_page(pos,original,0)
            placements[key] = i
    check(list(placements)==list(MAIN),"All figures embedded")
    stream = "".join(parts)
    for r in blocks:
        text = plain(r["value"])
        check(text in stream, ("Not found",r["part"],text[:25]))
        stream = stream.split(text,1)[1]
    index = []
    page = 0
    for r in blocks:
        if r["tag"] not in ("HEADING_1","HEADING_2"):
            continue
        while plain(r["value"]) not in parts[page]:
            page += 1
        index.append([1 if r["tag"]=="HEADING_1" else 2, r["value"],page+1])
    for k,i in placements.items():
        index.append([1,title(k),i])
    doc.set_toc(index)
    callouts = figure_links(doc,blocks,placements)
    doc.set_metadata(dict(author=AUTHOR,title=PAPER))
    target = path.parent.parent/path.name
    doc.save(target,garbage=4,deflate=True,no_new_id=True)
    with pdf.open(target) as final:
        check_figure_links(final,callouts)
        verify_links(blocks, (link.get("uri") for p in final for link in p.get_links()))
    return dict(pages=len(doc), blocks=len(blocks), figures=placements,internal_links=len(callouts),
                references=sum(r["tag"]=="REF" for r in blocks),abstract=len(blocks[5]["value"].split()))


def main(root):
    folder = root/"layout"
    path,blocks = make_doc(folder/"review.json",root,folder)
    with TemporaryDirectory(dir=folder) as temp:
        pdf_path = convert(path,Path(temp))
        result = review(pdf_path,blocks,root)
    print(result)


if __name__=="__main__":
    main(Path(sys.argv[1]).resolve())
