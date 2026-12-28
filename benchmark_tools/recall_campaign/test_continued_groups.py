from xml.etree import ElementTree as ET
from zipfile import ZipFile

import pytest

import continued_groups as c


def test_two_readers_round_trip():
    line = "OG1:"+"X"*(c.LIMIT-4)
    cells = [(4,line),(5,"abc"),(6,"OG2: S.B")]
    data,proof = c.compare("A",cells,list(cells),[4])
    assert data==[(line+"abc",), ("OG2: S.B",)]
    assert proof[0]["continued"]==3 and proof[0]["right"]==c.fingerprint("abc")
    assert proof[0]["joined"]==c.fingerprint(line+"abc")
    with pytest.raises(ValueError,match="Physical"):
        c.compare("A",cells,cells[:-1],[4])
    with pytest.raises(ValueError,match="Logical"):
        c.compare("A",cells,cells,[])


@pytest.mark.parametrize("suffix", [[],[(2,"")],[(2,"B: b")],[(3,"B")],[(2,"notshort")]])
def test_lost_delimiter(suffix):
    with pytest.raises(ValueError):
        c.by_width([(1,"A: a")]+suffix,limit=4)


def test_gaps_and_short_prefix():
    with pytest.raises(ValueError,match="empty"):
        c.by_label([(1,"A: a"),(3,"b")])
    with pytest.raises(ValueError,match="Unlabelled"):
        c.by_width([(1,"A: a"),(2,"b")])


def fake(path,axis):
    work = ET.Element("workbook",xmlns="test")
    link = ET.Element("Relationships")
    text = ET.Element("sst",xmlns="test")
    with ZipFile(path,"w") as zipfile:
        for i,name in enumerate(c.SHEETS,1):
            ET.SubElement(work,"sheet",name=name,attrib={"{test}id":"r"+str(i)})
            route = "worksheets/sheet%d.xml"%i
            ET.SubElement(link,"Relationship",Id="r"+str(i),Target=route)
            sheet = ET.Element("sheetData",xmlns="test")
            cell = ET.SubElement(ET.SubElement(sheet,"row",r="3"),"c",r=axis+"3",t="s")
            ET.SubElement(cell,"v").text = str(3-i)
            ET.SubElement(ET.SubElement(text,"si"),"t").text = name
            zipfile.writestr("xl/"+route,ET.tostring(sheet))
        zipfile.writestr("xl/workbook.xml",ET.tostring(work))
        zipfile.writestr("xl/sharedStrings.xml",ET.tostring(text))
        zipfile.writestr("xl/_rels/workbook.xml.rels",ET.tostring(link))


def test_reader_uses_coordinates_and_indices(tmp_path):
    p = tmp_path/"cells.xlsx"
    fake(p,"A")
    assert c.independent(p)=={a:[(3,b)] for a,b in zip(c.SHEETS,reversed(c.SHEETS))}
    fake(p,"B")
    with pytest.raises(ValueError,match="format"):
        c.independent(p)


def test_reassembled_length_not_physical_truncation():
    gene = "g"*32770
    text = "OG: S."+gene
    physical = [(1,text[:c.LIMIT]),(2,text[c.LIMIT:])]
    rows,_ = c.compare("example",physical,physical,[1])
    groups,_,audit = c.logical_groups(rows,{gene:"S.version"})
    assert groups==[[gene]]
    assert audit["long_lines"]==1 and audit["unknown"]==0
    assert "capped" not in audit
