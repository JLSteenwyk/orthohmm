"""Verify the alternate graphics and archive only the specified publication assets."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys
from xml.etree import ElementTree
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

import numpy as np
from PIL import Image
import pymupdf as pdf
from scipy.ndimage import gaussian_filter

from legend import FIGURES, title
from tables import TITLE, require, tsv
import verify_book


NAME = "OrthoHMM2_Figures_and_Supplement"
ORDER = ["GA", *map(str, range(1, 5)), *["S"+str(j) for j in range(1, 14)]]


def vector(path, extent, editable=False):
    root = ElementTree.parse(path)
    require(tuple(map(float, root.getroot().get("viewBox").split())) == extent, path.name)
    require(not root.findall(".//{*}image"), ("embedded raster", path.name))
    nodes = root.findall(".//{*}text")
    require(bool(nodes) == editable and all("Arial" in n.get("style", "") for n in nodes),
            ("SVG text representation", path.name))
    chars = "".join("".join(t.itertext()) for t in nodes)
    # Ignore converted text in the path master when comparing graphical marks.
    for g in root.findall(".//{*}g"):
        if g.get("id", "").startswith("text_"):
            g.clear()
    paths = Counter((p.get("d"), p.get("style")) for p in root.findall(".//{*}path"))
    return paths, Counter("".join(chars.split()))


def render(path):
    with pdf.open(path) as f:
        page = f[0]
        raster = page.get_pixmap(matrix=pdf.Matrix(2, 2), alpha=False)
        ink = np.frombuffer(raster.samples, np.uint8).reshape(raster.height, raster.width, 3)
        return ink, tuple(page.rect), Counter("".join(page.get_text().split()))


def signal(array):
    # Compare ink over a 1.5 pt scale, not individual antialiased edges.
    return gaussian_filter((255-array).astype(np.float32), [3, 3, 0])


def discrepancy(reference, test):
    diff = np.abs(reference - signal(test))
    return float(diff.sum()/reference.sum()), float(diff.max())


def inspect(root, entry):
    key = entry["key"]
    stem = "graphical_abstract" if key == "GA" else "Figure_"+key
    master = root/(stem+".pdf")
    outlined = root/(stem+".svg")
    image = root/(stem+".png")
    text = root/"editable"/outlined.name
    digest = sha256(master.read_bytes()).hexdigest()
    require(entry["file"] == master.name and digest == entry["sha256"], (key, "PDF receipt"))
    ink, rect, chars = render(master)
    h, w, _ = ink.shape
    ref = signal(ink)
    svg, size, _ = render(outlined)
    require(size == rect and ref.sum()>0, ("canvas", key))
    paths, labels = vector(text, rect, True)
    require(paths and paths == vector(outlined, rect)[0] and chars == labels, ("SVG geometry", key))
    with Image.open(image) as png:
        dpi = png.info["dpi"]
        require(png.format == "PNG" and max(abs(x-600) for x in dpi) < .01
                and max(abs(a-b*600/72) for a,b in zip(png.size, rect[2:])) < 1.01,
                ("600 dpi export", stem))
        rgb = np.asarray(png.convert("RGB").resize((w, h), Image.Resampling.LANCZOS))
    record = dict(figure=key, width_pt=rect[2], height_pt=rect[3],
                  characters=sum(chars.values()), paths=sum(paths.values()))
    for name, alternative in (("svg", svg), ("png", rgb)):
        relative, peak = discrepancy(ref, alternative)
        require(relative < .13, ("print comparison", key, name, relative))
        record[name+"_relative"] = relative
        record[name+"_peak"] = peak
    bundle = {"PDF/"+master.name:master, "PNG/"+image.name:image,
              "SVG-outlines/"+outlined.name:outlined, "SVG-editable/"+text.name:text}
    return record, bundle


def pack(target, payload):
    manifest = "".join(sha256(data).hexdigest()+"  "+name+"\n" for name,data in sorted(payload.items()))
    contents = {**payload, "SHA256SUMS":manifest.encode()}
    with ZipFile(target, "w") as archive:
        for name, data in sorted(contents.items()):
            require(data and not name.startswith("/") and ".." not in Path(name).parts, name)
            archive.writestr(ZipInfo(name), data, compress_type=ZIP_DEFLATED, compresslevel=6)
    with ZipFile(target) as archive:
        require(archive.namelist() == sorted(contents), "Wrong members")
        for name, data in contents.items():
            require(archive.read(name) == data, name)


def run(root):
    source = root/"evidence"
    figures = json.loads((source/"verification.json").read_text())["files"]
    sheets = json.loads((source/"tables.json").read_text())
    require(set(ORDER) == set(FIGURES) == {r["key"] for r in figures}
            and len(figures) == len(ORDER), "Figure list")
    verify_book.run(root)
    members, checks = {}, []
    captions = ["# "+TITLE]
    for key in ORDER:
        entry, = [r for r in figures if r["key"] == key]
        metrics, files = inspect(root, entry)
        checks.append(metrics)
        for name, file in files.items():
            members[name] = file.read_bytes()
        _, legend, alt = FIGURES[key]
        captions.extend(["## "+title(key), legend, "**Alternative text:** "+alt])
        for suffix, expected in (("caption", title(key)+". "+legend), ("alt", alt)):
            path = source/f"Figure_{key}.{suffix}.txt"
            require(path.read_text(encoding="utf8").strip()==expected, path.name)
    for suffix in (".xlsx", ".zip"):
        path = root/("Supplementary_Tables"+suffix)
        raw = path.read_bytes()
        require(sha256(raw).hexdigest()==sheets["sha256"][suffix], path.name)
        members[path.name] = raw
    book = root/"Supplementary_Data.pdf"
    members[book.name] = book.read_bytes()
    members["Legends.md"] = ("\n\n".join(captions)+"\n").encode()
    members["README.md"] = (
        "# "+TITLE+"\n\n"
        "The PDF directory contains the publication masters. PNG exports are 600 dpi. "
        "SVG-outlines preserves glyph shapes. SVG-editable uses live text and requires Arial. "
        "Legends.md gives a caption and alternative text for each figure.\n\n"
        "Supplementary_Data.pdf contains the supplementary figures with their legends. "
        "The workbook and TSV archive give the same results. Use the TSV files for full "
        "precision. The Guide explains each table. SHA256SUMS covers every file other "
        "than itself. Layout proofs, raw data and private review materials are excluded.\n"
    ).encode()
    require(len(members) == 4*len(ORDER)+5, "Unexpected file inventory")
    (source/"Graphics_exports.tsv").write_bytes(tsv(checks))
    target = root/(NAME+".zip")
    pack(target, members)
    print(dict(files=len(members)+1, bytes=target.stat().st_size,
               sha256=sha256(target.read_bytes()).hexdigest()))


if __name__=="__main__":
    run(Path(sys.argv[1]))
