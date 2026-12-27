"""Stage copies for an editable review document, preserving the original publication plates."""
import json
from hashlib import sha256
from pathlib import Path
import sys

import pymupdf as pdf

from legend import FIGURES, title
from plate_book import FACES, check
from verify_supplement import inspect_figure


def height(value, size, bold=False):
    face = FACES[bold][1]
    lines, current = 1, ""
    for word in value.split():
        row = (current+" "+word).lstrip()
        if face.text_length(row,fontsize=size)>495:
            current,lines = word,lines+1
        else:
            current = row
    return lines*(size*1.2)


def inventory(out):
    folder = out/"layout"/"plates"
    folder.mkdir(exist_ok=True,parents=True)
    items = {}
    for key in FIGURES:
        if key=="GA":
            continue
        page, receipt = inspect_figure(out,key)
        _, caption, alt = FIGURES[key]
        heading = title(key)
        h = height(heading,12,True) + height(caption,9.5) + height("Alt text: "+alt,9)
        # Title block and existing additional notes in the editable manuscript only.
        allowance = 30 if key in {"1","S1"} else 57 if key=="2" else 0
        ratio = page.rect.height/page.rect.width
        width = min(500,int((651-h-allowance)/ratio))
        check(width>=430, (key,"review copies too small",width))
        name = "Figure_"+key+".png"
        pix = page.get_pixmap(dpi=300, alpha=False)
        data = pix.tobytes("png")
        check(pix.width*pix.height<=25_000_000 and len(data)<2_000_000, ("Image budget",name))
        check(pdf.Pixmap(data).samples == pix.samples, ("Image export",name))
        (folder/name).write_bytes(data)
        items[key] = dict(heading=heading,caption=caption,alt=alt,png=name,
                          width=width,height=round(width*ratio,3),source=receipt["sha256"],
                          exported=sha256(data).hexdigest(),bytes=len(data))
    (folder/"details.json").write_text(json.dumps(items,indent=2)+"\n")
    print(len(items), "figures", sum(v["bytes"] for v in items.values()),"bytes",
          {k:v["width"] for k,v in items.items() if v["width"]<500})


if __name__ == "__main__":
    inventory(Path(sys.argv[1]))
