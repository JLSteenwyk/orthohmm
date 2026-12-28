"""Independent readback of the print assembly, including vector content and panel rendering."""
from collections import Counter
import csv
from hashlib import sha256
from io import StringIO
from pathlib import Path
import sys
from unicodedata import normalize
from zipfile import ZipFile

import pymupdf as pdf
import numpy as np

import supplement_methods as sm


def need(flag, label):
    if not flag:
        raise ValueError(label)


def simple(text):
    # Arial aliases the semicolon and Greek question mark, and both hyphen variants.
    return " ".join(normalize("NFC",text).replace("\xad","-").split())


def comparison(p,source):
    # The full plate must have the identical PDF drawing stream, not an image of it.
    embedded, = [x[0] for x in p.get_xobjects() if x[1]=="fullpage"]
    need(source.read_contents()==p.parent.xref_stream(embedded), "Changed commands")
    need(not p.get_images(), "Raster embedding")
    zoom = pdf.Matrix(2,2)
    before = source.get_pixmap(matrix=zoom)
    after = p.get_pixmap(matrix=zoom,clip=source.rect+(48,80,48,80))
    need((before.width,before.height)==(after.width,after.height), "Plate dimensions")
    change = np.abs(np.frombuffer(before.samples,dtype=np.uint8).astype(np.int16)
                    -np.frombuffer(after.samples,dtype=np.uint8))
    # Translating an otherwise identical vector plate can change edge antialiasing.
    need(change.max()<=10 and change.mean()<.001, ("Changed marks",change.max(),change.mean()))
    return int(change.max())


def methods(f):
    sm.confirm()
    for j,parts in enumerate(sm.METHODS):
        p = f[14+j]
        link, = p.get_links()
        need(link["page"]==0, "Methods return")
        heading = sm.HEADINGS[j]
        need(heading in simple(f[0].get_text()) and heading in f.get_toc()[14+j][1],"Methods title")
        need(not p.get_images() and all(font[1]=="ttf" and "Arial" in font[3]
                                       for font in p.get_fonts()),"Methods type")
        expected = [heading]
        for item in parts:
            if item is None:
                expected.extend(cell for row in sm.EXAMPLE for cell in row)
            else:
                expected.extend(item)
        printed = []
        spans = []
        for block in p.get_text("dict")["blocks"]:
            for line in block["lines"]:
                for span in line["spans"]:
                    x,y,r,b = span["bbox"]
                    if y<42 or b>795:
                        continue
                    need(47.8<=x<r<=548.2 and b<789 and span["size"]>=10,
                         ("Methods margins",span["text"]))
                    for x0,y0,r0,b0 in spans:
                        need(min(b,b0)-max(y,y0)<1 or min(r,r0)-max(x,x0)<1,"Methods overlap")
                    spans.append((x,y,r,b))
                    printed.append(span["text"])
        need(simple(" ".join(printed))==simple(" ".join(expected)),("Methods readback",j+1))


def run(out):
    path = out/"Supplementary_Data.pdf"
    f = pdf.open(path)
    keys = ["S"+str(n) for n in range(1,14)]
    need(f.page_count==17 and f.metadata["author"]=="Jacob L. Steenwyk", "Front matter")
    need([r[2] for r in f.get_toc()]==list(range(1,18)),"Bookmarks")
    cover = f[0]
    need(sorted(k["page"] for k in cover.get_links())==list(range(1,17)),"Internal links")
    counts = Counter()
    with ZipFile(out/"Supplementary_Tables.zip") as z:
        for name in z.namelist():
            if name.startswith("Table_"):
                label = name[6:-4].rstrip("abcdefghijklmnopqrstuvwxyz")
                counts[label] += len(list(csv.DictReader(StringIO(z.read(name).decode()),delimiter="\t")))
    words = cover.get_text("words")
    for label,count in counts.items():
        word, = [w for w in words if w[4]==label and w[0]<60 and 440<w[1]<735]
        need(any(w[4]==str(count) and w[0]>500 and abs(w[1]-word[1])<2 for w in words),label)
    methods(f)
    diff = []
    for no,key in enumerate(keys,1):
        p = f[no]
        link, = p.get_links()
        need(link["page"]==0,("Return",key))
        head = (out/"evidence"/f"Figure_{key}.caption.txt").read_text().strip()
        alt = (out/"evidence"/f"Figure_{key}.alt.txt").read_text().strip()
        name = f.get_toc()[no][1].split(". ",1)[1]
        full = "Supplementary Figure "+key+". "+name
        text = simple(p.get_text())
        need(name in simple(cover.get_text()) and full in text,("Caption",key))
        need(head.startswith(full+". ") and text.endswith(simple(head[len(full)+2:]+" Alt text: "+alt)),
             ("Legend or alternative text",key))
        need(all(font[1]=="ttf" and "Arial" in font[3] for font in p.get_fonts()),("Fonts",key))
        with pdf.open(out/f"Figure_{key}.pdf") as original:
            diff.append(comparison(p,original[0]))
    print(dict(verified=len(diff),methods=len(sm.METHODS),table_rows=sum(counts.values()),max_channel_deltas=diff,
               sha256=sha256(path.read_bytes()).hexdigest()))


if __name__=="__main__":
    run(Path(sys.argv[1]))
