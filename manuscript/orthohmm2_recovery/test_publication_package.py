from hashlib import sha256
from zipfile import ZipFile

import numpy as np
import pytest

import publication_package as pkg


def test_closed_list_and_stable_inventory(tmp_path):
    payload = {"Legends.md":b"words", "PDF/Figure_1.pdf":b"test"}
    (tmp_path/"draft.md").write_text("not for distribution")
    first = tmp_path/"first.zip"
    other = tmp_path/"second.zip"
    pkg.pack(first, payload)
    pkg.pack(other, dict(reversed(payload.items())))
    assert first.read_bytes() == other.read_bytes()
    with ZipFile(first) as z:
        assert set(z.namelist()) == {*payload, "SHA256SUMS"}
        assert z.read("SHA256SUMS").decode() == "".join(
            sha256(payload[name]).hexdigest()+"  "+name+"\n" for name in sorted(payload))


def test_missing_panel_is_visible():
    art = np.full((120, 200, 3), 255, np.uint8)
    art[10:110, 20:40] = 23
    art[10:110, 160:180] = 23
    signal = pkg.signal(art)
    assert pkg.discrepancy(signal, art) == (0, 0)
    art[:, 100:] = 255
    loss, peak = pkg.discrepancy(signal, art)
    assert loss == pytest.approx(.5) and peak > 200


def test_svg_fonts_and_labels(tmp_path):
    svg = tmp_path/"panel.svg"
    extent = (0, 0, 12, 12)
    code = ('<svg viewBox="0 0 12 12"><path d="M0,0"/>'
            '<text style="font-family: Arial">a  b a</text></svg>')
    svg.write_text(code)
    paths, chars = pkg.vector(svg, extent, True)
    assert chars == {"a":2, "b":1} and len(paths)==1
    with pytest.raises(ValueError):
        pkg.vector(svg, extent, False)
    svg.write_text(code.replace("Arial","Times"))
    with pytest.raises(ValueError):
        pkg.vector(svg, extent, True)
