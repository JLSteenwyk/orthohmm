"""R1024: check a moving public source. Never use this download for inference."""
from datetime import datetime, timezone
import gzip
from hashlib import sha256
import re
from urllib.request import urlopen

from common import HERE, REC, digest
from panel import rows
from report import table


ROOT = "https://ftp.uniprot.org/pub/databases/uniprot/current_release/"
URL = ROOT+"knowledgebase/reference_proteomes/Eukaryota/UP000186698/UP000186698_8355.fasta.gz"


def fetch(url, path, limit):
    with urlopen(url, timeout=90) as response:
        if response.status != 200 or response.url != url:
            raise ValueError("Check provider endpoint")
        data = response.read(limit+1)
        if (not data or len(data)>limit
                or int(response.headers.get("Content-Length",len(data))) != len(data)):
            raise ValueError("Unexpected download size")
    with path.open("xb") as handle:
        handle.write(data)


def check(notes, after, source, prior, staged):
    if digest(notes) != digest(after):
        raise ValueError("Changing release")
    first = notes.read_text().splitlines()[0]
    version = re.fullmatch(r"UniProt Release (\d{4}_\d{2})", first)
    if not version:
        raise ValueError("Unknown release")
    with gzip.open(source, "rb") as archive:
        content = archive.read(64*2**20+1)
    if len(content) > 64*2**20 or not content.startswith(b">"):
        raise ValueError("Invalid FASTA or size")
    headers = [line for line in content.splitlines() if line.startswith(b">")]
    if not headers or any(b" OX=8355 " not in line for line in headers):
        raise ValueError("Check taxon")
    compressed = digest(source)
    expanded = sha256(content).hexdigest()
    return dict(study="three", filename="Xeno.fasta", url=URL, current_release=version[1],
                descriptor_sha=digest(notes), bytes=source.stat().st_size, compressed=compressed,
                decompressed_bytes=len(content), fasta=expanded, proteins=len(headers),
                same_archive=compressed == prior["sha256"], same_fasta=expanded == staged["sha256"])


def run(label="R1024"):
    prior, = [r for r in rows(HERE/"R1022_downloads.tsv") if r["url"] == URL]
    staged, = [r for r in rows(HERE/"R1022_files.tsv") if r["source"] == prior["name"]]
    dest = REC/"results"/(label+"-local")
    dest.mkdir()
    a, b, source = (dest/k for k in ("before.txt","after.txt",prior["name"]))
    fetch(ROOT+"relnotes.txt", a, 2**20)
    fetch(URL, source, 32*2**20)
    fetch(ROOT+"relnotes.txt", b, 2**20)
    data = check(a,b,source,prior,staged)
    table(HERE/(label+"_provider.tsv"), [dict(observed_utc=datetime.now(timezone.utc).isoformat(), **data)])
