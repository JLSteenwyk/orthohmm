"""Page descriptions, canonical addresses, structured data, sitemap and llms.txt."""

import json
from pathlib import Path
from xml.etree import ElementTree as ET

NAME = "OrthoHMM"
BASE = "https://jlsteenwyk.com/orthohmm/"
REPO = "https://github.com/JLSteenwyk/orthohmm"
IMAGE = "_static/img/logo.png"
IMAGE_ALT = "OrthoHMM logo"
SOFTWARE = {
    "programmingLanguage": ["Python", "C"],
    "runtimePlatform": "Python 3.10 or newer",
    "license": "https://github.com/JLSteenwyk/orthohmm/blob/main/LICENSE.md",
    "citation": "https://doi.org/10.1101/2024.12.07.627370",
}
RESOURCES = [
    ("Source code", "https://github.com/JLSteenwyk/orthohmm"),
    ("Preprint: Steenwyk et al. (2024), bioRxiv", "https://doi.org/10.1101/2024.12.07.627370"),
    ("Citation metadata", "https://github.com/JLSteenwyk/orthohmm/blob/main/CITATION.cff"),
]
# Page name: (title, description). Update an entry when its page changes.
PAGES = {
    "index": (
        "OrthoHMM — Orthogroup inference with hidden Markov models",
        "OrthoHMM infers orthogroups from protein FASTA files using profile hidden Markov models and Leiden clustering. Install it and run it on your proteomes.",
    ),
    "advanced/index": (
        "OrthoHMM options and output files",
        "Look up OrthoHMM output files and set the search mode, E-value threshold, substitution matrix, single-copy threshold and clustering method.",
    ),
    "performance_assessment/index": (
        "OrthoHMM benchmarks, evidence and limitations",
        "Find the archived OrthoHMM evaluation scripts and results, and read what the OrthoBench and Quest for Orthologs benchmarks can and cannot show.",
    ),
    "frequently_asked_questions/index": (
        "OrthoHMM FAQ — Sequence types and installation",
        "Does OrthoHMM accept nucleotide sequences? Is there a web version? Find short answers and get help with installation problems.",
    ),
    "about/index": (
        "About OrthoHMM — Orthology inference and developers",
        "Learn how OrthoHMM approaches orthology inference among divergent species, what its benchmarks do not establish and who develops it.",
    ),
    "change_log/index": (
        "OrthoHMM release notes",
        "Follow changes to OrthoHMM clustering, CPM resolution and dependencies, including the move from MCL to Leiden clustering as the default.",
    ),
    "other_software/index": (
        "Related tools for orthology and phylogenomics — OrthoHMM",
        "Compare OrthoHMM with orthofisher and OrthoSNAP, then find tools for trimming alignments and analyzing the phylogenies built from orthologs.",
    ),
}

def url(name):
    """Return the public address of a page, without index.html."""
    if name == "index" or name.endswith("/index"):
        return BASE + name.removesuffix("index")
    return BASE + name + ".html"


def software():
    data = {
        "@context": "https://schema.org",
        "@type": ["SoftwareApplication", "SoftwareSourceCode"],
        "@id": BASE + "#software",
        "name": NAME,
        "url": BASE,
        "description": PAGES["index"][1],
        "applicationCategory": "ScienceApplication",
        "codeRepository": REPO,
        "isAccessibleForFree": True,
        "maintainer": {
            "@type": "Person",
            "@id": "https://jlsteenwyk.com/#person",
            "name": "Jacob L. Steenwyk",
            "url": "https://jlsteenwyk.com/",
        },
    }
    data.update(SOFTWARE)
    if IMAGE:
        data["image"] = BASE + IMAGE
    return data


def page_context(app, name, template, context, doctree):
    if name not in app.env.found_docs:
        return
    fallback = f"{context.get('title', NAME)} — {NAME}"
    heading, description = PAGES.get(name, (fallback, ""))
    data = software()
    if name != "index":
        data = {
            "@context": "https://schema.org",
            "@type": "TechArticle",
            "headline": heading,
            "description": description,
            "url": url(name),
            "inLanguage": "en",
            "about": {"@id": data["@id"], "name": NAME, "url": BASE},
            "isPartOf": {"@type": "WebSite", "name": NAME + " documentation", "url": BASE},
        }
    context.update(
        pageurl=url(name), heading=heading, summary=description, structured=data,
        social_image=BASE + IMAGE if IMAGE else "", social_image_alt=IMAGE_ALT,
    )


def write_indexes(app, exception):
    if exception or app.builder.name != "html":
        return
    out = Path(app.outdir)
    # The custom domain belongs to the main website. Sphinx would claim it here.
    (out / "CNAME").unlink(missing_ok=True)
    names = [name for name in PAGES if name in app.env.found_docs]
    names += sorted(app.env.found_docs - PAGES.keys())
    root = ET.Element("urlset", xmlns="http://www.sitemaps.org/schemas/sitemap/0.9")
    lines = [f"# {NAME}", "", "> " + PAGES["index"][1], "", "## Documentation", ""]
    for name in names:
        ET.SubElement(ET.SubElement(root, "url"), "loc").text = url(name)
        title, description = PAGES.get(name, (name, ""))
        lines.append(f"- [{title}]({url(name)})" + (f": {description}" if description else ""))
    lines += ["", "## Software and citation", ""]
    lines += [f"- [{label}]({link})" for label, link in RESOURCES]
    lines.append(f"- [Software metadata]({BASE}software.jsonld)")
    ET.ElementTree(root).write(out / "sitemap.xml", encoding="utf-8", xml_declaration=True)
    (out / "llms.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (out / "software.jsonld").write_text(json.dumps(software(), indent=2) + "\n", encoding="utf-8")


def setup(app):
    app.connect("html-page-context", page_context)
    app.connect("build-finished", write_indexes)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
