"""Inspect public supplemental tables for loops, without treating merged hits as replicate calls."""
from review import *
doc=document("PMC10415281")
if doc is not None:
    for m in doc.iter("supplementary-material"):
        print(" ".join("".join(m.itertext()).split())[:160],m.find(".//media").attrib.get("{http://www.w3.org/1999/xlink}href","") if m.find(".//media") is not None else "",flush=True)
    for p in doc.iter("p"):
        val=clean("".join(p.itertext()))
        if ("11,999" in val or ("Hi-C" in val and ("replicate" in val or "HiCCUPS" in val or "resolution" in val))): print(val[:700],flush=True)

def summarize(filename, data):
    if not filename.endswith(".xlsx"): return []
    out=[]
    book=zipfile.ZipFile(io.BytesIO(data))
    strings=["".join(n.itertext()) for n in ET.fromstring(book.read("xl/sharedStrings.xml"))] if "xl/sharedStrings.xml" in book.namelist() else []
    for i,elem in enumerate(ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet"),1):
        try:
            rows=ET.fromstring(book.read(f"xl/worksheets/sheet{i}.xml")).findall(".//{*}row")
        except Exception as exc:
            print(exc)
            continue
        def cells(row):
            vals=[]
            for col in row.findall("{*}c"):
                value=col.findtext("{*}v","")
                if value and col.get("t")=="s": value=strings[int(value)]
                if not value and col.get("t")=="inlineStr": value="".join(col.itertext())
                vals.append(value)
            return vals
        out.append(dict(file=filename,sha256=hashlib.sha256(data).hexdigest(),sheet=elem.get("name"),rows=len(rows),start=" / ".join(" ".join(cells(row))[:220] for row in rows[:4])))
    return out
if __name__=="__main__":
    data=fetch("varberg_supp.zip",EPMC+"PMC10415281/supplementaryFiles",lambda d: zipfile.is_zipfile(io.BytesIO(d)))
    if data:
        with zipfile.ZipFile(io.BytesIO(data)) as book:
            files=[name for name in book.namelist() if name.endswith((".xlsx",".zip",".txt",".csv",".tsv"))]
            print(files,flush=True)
            out=[]
            for f in files:
                out.extend(summarize(f,book.read(f)))
                tsv("hic_supplement.tsv",out)

