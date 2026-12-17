"""Independent check of the emitted tables, no network or disk writes."""
from collections import Counter
import csv
from fractions import Fraction
import gzip
from pathlib import Path

OUT = Path(__file__).resolve().parent


def read(name):
    p = OUT / name
    with (gzip.open(p, "rt", encoding="utf-8") if name.endswith(".gz") else
          p.open(encoding="utf-8")) as source:
        rows = csv.reader(source,delimiter="\t")
        fields = next(rows)
        if len(set(fields)) != len(fields):
            raise ValueError(f"{name} duplicate columns")
        for r in rows:
            yield dict(zip(fields,r,strict=True))


def require(ok, label):
    if not ok:
        raise ValueError(label)


for sp in "hm":
    counts = {r["stage"]:int(r["count"]) for r in read(sp+"_locus_counts.tsv")}
    cases = Counter()
    half = Counter()
    for r in read(sp+"_loci.tsv.gz"):
        cases["candidate_class"] += 1
        cases["outer_"+r["outer_reason"]] += 1
        cases["tx_"+r["tx_reason"]] += 1
        if r["outer_reason"] != "retained":
            continue
        cases["chip_"+r["ChIP_eligibility"]] += 1
        size = int(r["end"])-int(r["start"])
        areas = tuple(int(r[k+"_bp"]) for k in ("ac","me1","me3"))
        require(all(0 <= n <= size for n in areas), "invalid coverage")
        main = int(r["ac"]==r["me1"]=="1" and r["me3"]=="0")
        threshold = (size+1)//2
        alt = int(min(areas[:2])>=threshold>areas[2])
        require((main,alt)==(int(r["mid_active"]),int(r["half_active"])), "mark threshold")
        half[main,alt] += 1
    require(all(counts[k]==v for k,v in cases.items()),"locus counts")
    for r in read(sp+"_switches.tsv"):
        if r["mark"]=="active":
            require(half[int(r["first"]),int(r["second"])]==int(r["sites"]), "transitions")
    merged = Counter()
    for r in read(sp+"_merged.tsv.gz"):
        merged["merged_"+r["reason"]] += 1
        merged["merged_source_rows"] += 1+r["rmsk_lines"].count(",")
    require(all(counts[k]==v for k,v in merged.items()), "merged totals")
    audit = Counter((r["gene_strand"],r["repeat_strand"]) for r in read(sp+"_audit100.tsv"))
    require(len(audit)==4 and set(audit.values())=={25}, "sample")
    print(sp, "locus checks passed", flush=True)

cells = Counter()
for r in read("regional_pairs.tsv.gz"):
    key = r["model"],r["stratum"]
    cells[key,"N"] += 1
    cells[key,"H"] += int(r["hpos"])
    cells[key,"M"] += int(r["mpos"])
    cells[key,"both"] += int(r["hpos"]==r["mpos"]=="1")
sums = Counter()
for r in read("regional_strata.tsv"):
    key = model,k = r["model"],r["stratum"]
    for field in ("N","H","M","both"):
        require(cells.pop((key,field))==int(r[field]), "cell count")
        sums[model,field] += int(r[field])
    sums[model,"expected"] += Fraction(int(r["H"])*int(r["M"]),int(r["N"]))
require(not cells,"extra strata")
for r in read("regional.tsv"):
    model = r["model"]
    for field in ("N","H","M","both","expected"):
        require(abs(sums.pop((model,field))-float(r[field]))<1e-8, "model margins")
require(not sums, "extra models")
print("Every pair, stratum and expectation reconciles.")
