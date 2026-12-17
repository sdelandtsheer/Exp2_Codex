from review import *
name="41594_2023_960_MOESM3_ESM.xlsx"
def get_sheet():
    x=CACHE/name
    if not x.exists():
        data=fetch("supplementaryFiles.zip",EPMC+"PMC10113160/supplementaryFiles",lambda s: zipfile.is_zipfile(io.BytesIO(s)))
        if data:
            with zipfile.ZipFile(io.BytesIO(data)) as z:
                print(z.namelist())
                if name in z.namelist(): x.write_bytes(z.read(name))
    if not x.exists():
        for u in ["https://pmc-oa-opendata.s3.amazonaws.com/PMC10113160.1/","https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41594-023-00960-6/MediaObjects/","https://static-content.springer-cdn.net/esm/art:10.1038/s41594-023-00960-6/MediaObjects/"]:
            if fetch(name,u+name): break
    return x
def tabulate(x):
    book=zipfile.ZipFile(x)
    print(hashlib.sha256(x.read_bytes()).hexdigest())
    print([x.get("name") for x in ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")])
    strings=["".join(n.itertext()) for n in ET.fromstring(book.read("xl/sharedStrings.xml"))]
    for i in [3,7]:
        cols=[]
        for row in ET.fromstring(book.read(f"xl/worksheets/sheet{i}.xml")).findall(".//{*}row"):
            vals={}
            for c in row.findall("{*}c"):
                value=c.findtext("{*}v","")
                if value and c.get("t")=="s": value=strings[int(value)]
                if value: vals[re.sub("[0-9]","",c.get("r"))]=value
            if vals: cols.append({"row":row.get("r"),**vals})
        header=list(dict.fromkeys(k for row in cols for k in row.keys()))
        tsv(f"Frost_S{i}.tsv",cols,header)
if __name__=="__main__":
    tabulate(get_sheet())

