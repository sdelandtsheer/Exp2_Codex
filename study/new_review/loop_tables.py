"""Verify coordinate bin widths in the original Varberg supplement with small-memory XML iteration."""
from review import *
from collections import Counter
import csv
with zipfile.ZipFile(CACHE/"varberg_supp.zip") as arch:
    data=arch.read("41467_2023_40424_MOESM4_ESM.xlsx")
book=zipfile.ZipFile(io.BytesIO(data))
sheets=[elem.get("name") for elem in ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")]
print(sheets,flush=True)
strings=["".join(n.itertext()) for n in ET.fromstring(book.read("xl/sharedStrings.xml"))] if "xl/sharedStrings.xml" in book.namelist() else []
def rows(n):
    with book.open(f"xl/worksheets/sheet{n}.xml") as sheet:
        for _,e in ET.iterparse(sheet,events=("end",)):
            if not e.tag.endswith("}row"): continue
            row={}
            for c in e.findall("{*}c"):
                value=c.findtext("{*}v","")
                if value and c.get("t")=="s": value=strings[int(value)]
                if not value and c.get("t")=="inlineStr": value="".join(c.itertext())
                if value: row[re.sub("[0-9]","",c.get("r"))]=value
            e.clear()
            yield row

for n,tab in enumerate(sheets,1):
    if not re.search(r"(?<!\d)7|(?<!\d)1\b",tab): continue
    values=[]
    for i,r in enumerate(rows(n)):
        if i<4: print(tab,i,str(r)[:500],flush=True)
        if r: values.append(r)
    if values:
        tsv("Varberg_sheet_"+str(n)+".tsv",values,list(dict.fromkeys(k for row in values for k in row.keys())))

