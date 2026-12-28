"""Synthetic publication tests; the author's working document is not a fixture."""
import json

import pytest

import review_document as review


def draft(tmp_path, callouts):
    front = [review.PAPER, review.AUTHOR, "Address", "Contact", "Abstract", "Example."]
    rows = [dict(part=i, tag=tag, value=value)
            for i, (tag, value) in enumerate(zip(review.FIRST_PAGE, front, strict=True))]
    rows.append(dict(part=6, tag="NORMAL_TEXT", value=callouts))
    for n in range(1, 4):
        rows.append(dict(part=6+n, tag="REF", value=f"{n}. Test. https://doi.org/10.1000/example{n}"))
    source = tmp_path/"review.json"
    source.write_text(json.dumps(rows))
    return review.manuscript(source)


def test_citations_can_repeat_and_share_a_callout(tmp_path):
    assert draft(tmp_path, "First (1,2). Second (1-3).")


@pytest.mark.parametrize("text", ["(2) and (1-3)", "(1,3)", "(1-3) and (2-1)", "(1-4)"])
def test_incorrect_first_citation_or_range(tmp_path, text):
    with pytest.raises(ValueError, match="[Cc]itation"):
        draft(tmp_path, text)


def test_conversion_can_split_a_link_but_not_change_its_target():
    url = "https://doi.org/10.1000/example"
    block = [dict(value=url+".")]
    review.verify_links(block, [url, url, None])
    for links in ([], [url+"x"], [url, url+"x"]):
        with pytest.raises(ValueError, match="links"):
            review.verify_links(block, links)
