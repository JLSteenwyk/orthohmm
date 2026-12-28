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


@pytest.mark.parametrize("prefix,count",[
    ("Figure 1A",8),("Figure\n1A",9),("Figure\n1A and Figure 1A",10)])
def test_round_trip_plate_links(prefix,count):
    pdf = review.pdf
    doc = pdf.open()
    for i in range(5):
        page = doc.new_page(width=review.W,height=review.H)
        if i:
            page.insert_text((46,72),f"Figure {i}. Example")
        else:
            value = prefix+" Figure 2C. Figure 3. Figure 4 and Supplementary Figure S2."
            page.insert_text((46,72),value)
    blocks = [dict(tag="NORMAL_TEXT",value=value)]
    positions = {str(n):n+1 for n in range(1,5)}
    before = [p.get_pixmap().digest for p in doc]
    links = review.figure_links(doc,blocks,positions)
    assert len(links)==count
    with pdf.open(stream=doc.tobytes(),filetype="pdf") as after:
        review.check_figure_links(after,links)
        assert [p.get_pixmap().digest for p in after]==before
        with pytest.raises(ValueError,match="target count"):
            review.check_figure_links(after,links[1:])
        wrong = [(i,rect,0,h) for i,rect,n,h in links]
        with pytest.raises(ValueError,match="PDF target"):
            review.check_figure_links(after,wrong)
    doc.close()


def test_no_navigation_for_a_missing_figure():
    with review.pdf.open() as doc:
        doc.new_page().insert_text((46,72),"Figure 1.")
        blocks = [dict(tag="NORMAL_TEXT",value="Figure 1. Figure 2.")]
        with pytest.raises(ValueError,match="citations"):
            review.figure_links(doc,blocks,{"1":2,"2":3})
        assert not doc[0].get_links()
