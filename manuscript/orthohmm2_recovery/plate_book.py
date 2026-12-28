"""Assemble single-page plates without rasterization. Expects already verified proof files."""
from collections import defaultdict
from csv import DictReader
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
from zipfile import ZipFile

import pymupdf as pdf

from legend import FIGURES, title
import supplement_methods as sm


PAPER = "OrthoHMM2: HMM-centered orthology inference"
AUTHOR = "Jacob L. Steenwyk"
W, H = 596, 842
X, Y = 48, 80
BLUE = (22/255, 49/255, 68/255)
TEAL = (0, 98/255, 104/255)
DARK = (.105, .105, .105)
MID = (.28, .32, .36)
RULE = (.72, .76, .78)
SUMMARIES = [
    "Resource measurements at three sample sizes",
    "Optimization, input files and frozen products",
    "Repeatability of OrthoFinder-Phy",
    "Rank, frontier membership and weighting",
    "Pair counts, precision, recall and group composition",
    "Paired changes and influence of individual families",
    "Conditional functional similarity and coverage",
    "Evidence through the pipeline and origins of misses",
    "Expansion, species trees and recovery components",
    "Simulated histories and matched search comparison",
    "Taxon sampling and refinement",
    "Repeatability and input representation",
    "Precision constraints across development screens",
    "Deployment, incomplete runs and startup costs",
    "Paired timings with recovery and OrthoFinder",
    "OrthoBench scores for pairs and genes",
]


def check(value, name):
    if not value:
        raise ValueError(name)


def arial(bold):
    style = "Bold" if bold else "Regular"
    path = subprocess.check_output(["fc-match", "-f", "%{file}", "Arial:style=" + style], text=True)
    face = pdf.Font(fontfile=path)
    check("Arial" in face.name and bool(face.is_bold) == bold, ("Arial required", face.name))
    return path, face


FACES = [arial(i) for i in (False,True)]


def line(page,x,y,s,size=10,bold=False,color=DARK,right=False):
    file,face = FACES[bold]
    width = face.text_length(s,fontsize=size)
    if right:
        x -= width
    check(x >= X-.05 and x+width <= W-X+.05, ("Margin",s))
    check(all(face.has_glyph(ord(c)) for c in s), ("Missing character",s))
    page.insert_text((x,y),s,fontname="ARb" if bold else "AR",fontfile=file,
                     fontsize=size,color=color)
    return x + width


def wrap(page,y,s,size=10,leading=12.5,color=DARK):
    face = FACES[0][1]
    pending = ""
    for word in s.split():
        row = (pending+" "+word).lstrip()
        if face.text_length(row,fontsize=size)>W-2*X:
            line(page,X,y,pending,size,color=color)
            y += leading
            row = word
        pending = row
    line(page,X,y,pending,size,color=color)
    return y


def rule(page,y):
    page.draw_line((X,y),(W-X,y),color=RULE,width=.52)


def margin(page,tag,number):
    line(page,X,31,"OrthoHMM2",10,True,TEAL)
    line(page,W-X,31,tag,9,True,BLUE,True)
    rule(page,41)
    rule(page,H-43)
    line(page,X,H-25,AUTHOR,9,color=MID)
    line(page,W-X,H-25,number,9,True,BLUE,True)


def plate(page,out,key):
    proof = json.loads((out/"evidence"/"verification.json").read_text())
    receipt, = [r for r in proof["files"] if r["key"] == key]
    source = out/receipt["file"]
    check(sha256(source.read_bytes()).hexdigest()==receipt["sha256"],"Stale PDF")
    heading = title(key)
    _,caption,alt = FIGURES[key]
    for kind,text in (("caption",heading+". "+caption),("alt",alt)):
        original = (out/"evidence"/f"Figure_{key}.{kind}.txt").read_text().strip()
        check(original==text,"Stale text")
    line(page,X,63,heading,12,True,BLUE)
    with pdf.open(source) as figure:
        rect = figure[0].rect + (X,Y,X,Y)
        check(figure.page_count==1 and abs(rect.width-500)<.01, ("Dimensions",key))
        page.show_pdf_page(rect,figure,0)
    bottom = wrap(page,rect.y1+17,caption)
    bottom = wrap(page,bottom+18,"Alt text: "+alt,9.5,12,MID)
    check(bottom<=H-55,("Overflow",key,bottom))
    return bottom


def method_page(page,number):
    line(page,X,74,sm.HEADINGS[number],15,True,BLUE)
    y = 78
    for item in sm.METHODS[number]:
        if item is None:
            y += 15
            rule(page,y)
            for i,row in enumerate(sm.EXAMPLE):
                y += 17
                for j,(cell,x) in enumerate(zip(row,[X+3, X+100, X+242, X+383],strict=True)):
                    hit = i and j==1 and cell=="Yes"
                    line(page,x,y,cell,10,not i or hit,BLUE if not i else TEAL if hit else DARK)
                if not i:
                    rule(page,y+5)
                    y += 4
            rule(page,y+7)
            y += 8
            continue
        heading,value = item
        if heading:
            line(page,X,y+24,heading,11.5,True,TEAL)
            y += 42
        else:
            y += 22
        y = wrap(page,y,value,10.75,14.5)
    check(y<H-60,("Methods overflow",number,y))
    return y


def contents(page,out,keys):
    line(page,X,78,PAPER,18,True,BLUE)
    line(page,X,102,AUTHOR,11,color=MID)
    line(page,X,137,"Supplementary figures",13,True,TEAL)
    line(page,W-X,137,"Page",10,True,MID,True)
    for i,key in enumerate(keys,1):
        y = 141+15.7*i
        line(page,X,y,key,10,True,BLUE)
        line(page,X+38,y,FIGURES[key][0],10.5)
        line(page,W-X,y,"S"+str(i+1),10,True,TEAL,True)
        page.insert_link(dict(kind=pdf.LINK_GOTO, page=i, to=pdf.Point(0,0),
                              **{"from":pdf.Rect(X,y-13,W-X,y+4)}))
    rule(page,360)
    line(page,X,376,"Supplementary methods",13,True,TEAL)
    line(page,W-X,376,"Page",10,True,MID,True)
    for i,heading in enumerate(sm.HEADINGS):
        y = 395+15.75*i
        line(page,X,y,str(i+1),10,True,BLUE)
        line(page,X+38,y,heading,10.5)
        number = len(keys)+i+1
        line(page,W-X,y,"S"+str(number+1),10,True,TEAL,True)
        page.insert_link(dict(kind=pdf.LINK_GOTO,page=number,to=pdf.Point(0,0),
                              **{"from":pdf.Rect(X,y-13,W-X,y+4)}))
    rule(page,437)
    line(page,X,461,"Supplementary tables",13,True,TEAL)
    line(page,W-X,461,"Rows",10,True,MID,True)
    counts = defaultdict(int)
    with ZipFile(out/"Supplementary_Tables.zip") as z:
        for r in DictReader(z.read("Guide.tsv").decode().splitlines(),delimiter="\t"):
            label = re.fullmatch(r"S(\d+)[a-z]?",r["table"])
            check(label, r["table"])
            counts[int(label[1])] += int(r["rows"])
    check(set(counts)==set(range(1,len(SUMMARIES)+1)), "Table coverage")
    for i,label in enumerate(SUMMARIES,1):
        y = 465+16.0*i
        line(page,X,y,"S"+str(i),10,True,BLUE)
        line(page,X+38,y,label,10.5)
        line(page,W-X,y,f"{counts[i]:,}",10,True,MID,True)
    wrap(page,745,"The accompanying workbook and tab-delimited archive contain the same tables. "
         "Row counts combine lettered parts of a table and do not denote independent observations.",
         9.5,13,MID)


def run(out):
    keys = ["S"+str(i) for i in range(1,14)]
    sm.confirm()
    document = pdf.open()
    for _ in range(len(keys)+len(sm.METHODS)+1):
        document.new_page(width=W,height=H)
    toc = [[1,"Supplementary data",1]]
    used = {}
    for i,page in enumerate(document):
        margin(page,"Supplementary data","S"+str(i+1))
        if not i:
            contents(page,out,keys)
            continue
        if i <= len(keys):
            key = keys[i-1]
            used[key] = round(plate(page,out,key),2)
            toc.append([2,key+". "+FIGURES[key][0],i+1])
        else:
            j = i-len(keys)-1
            label = "Methods "+str(j+1)
            used[label] = method_page(page,j)
            toc.append([2,label+". "+sm.HEADINGS[j],i+1])
        page.insert_link(dict(kind=pdf.LINK_GOTO, page=0, to=pdf.Point(0,0),
                              **{"from":pdf.Rect(W-X-140,18,W-X,40)}))
    document.set_toc(toc,collapse=0)
    document.set_metadata(dict(title=PAPER+" | Supplementary data",author=AUTHOR))
    document.subset_fonts()
    path = out/"Supplementary_Data.pdf"
    document.save(path,garbage=4,deflate=True,no_new_id=True)
    print(used,sha256(path.read_bytes()).hexdigest())


if __name__=="__main__":
    run(Path(sys.argv[1]))
