from cohorts import metadata
from review import *
from collections import Counter
metadata()
sample_sheet=list(csv.DictReader(open("Varberg_sheet_1.tsv",encoding="utf-8"),delimiter="\t"))
for r in sample_sheet:
    if "hi" in r["A"].lower(): print(r)
rows=list(csv.DictReader(open("Varberg_sheet_9.tsv",encoding="utf-8"),delimiter="\t"))[3:]
counts=Counter()
loops=[]
for v in rows:
    a,b,c,d=int(v["B"]),int(v["C"]),int(v["E"]),int(v["F"])
    counts[(b-a,d-c)]+=1
    loops.append(dict(chr1=v["A"],start1=a,end1=b,chr2=v["D"],start2=c,end2=d,loop_id=v["G"],width1=b-a,width2=d-c))
tsv("stem_loops.tsv",loops)
print(counts,len(rows),min(v["start2"]-v["start1"] for v in loops))
tsv("stem_widths.tsv",[dict(width1=a,width2=b,loops=n) for (a,b),n in counts.items()])
for tab in ("evidence","accessions","screen","search_final"):
    rows=list(csv.DictReader(open(tab+".tsv",encoding="utf-8"),delimiter="\t"))
    assert not any(None in r or None in r.values() for r in rows)
    print(tab,len(rows))

