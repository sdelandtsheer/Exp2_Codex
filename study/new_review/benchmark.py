"""Independent check of published rows against source R inputs. No import of analysis code."""
from review import *
from collections import Counter, defaultdict
import gzip

def downloads():
    tree=json.loads((CACHE/"git.json").read_bytes())
    for item in tree["tree"]:
        path=item["path"]
        if path=="Annotations/H3K27ac_TEs.bed" or (path.startswith("Comparative_analysis/") and path.endswith((".gz",".bed")) and "macTSC" not in path):
            data=fetch(path.split("/")[-1],"https://raw.githubusercontent.com/MBrancoLab/Frost_2022_hTroph/"+tree["sha"]+"/"+enc.quote(path))
            assert hashlib.sha1(f"blob {len(data)}\0".encode()+data).hexdigest()==item["sha"]
            print(path,item["sha"],(gzip.decompress(data) if path.endswith(".gz") else data)[:300])

def source_ids():
    with open("Frost_S3.tsv",encoding="utf-8") as tab:
        data=[r for r in csv.DictReader(tab,delimiter="\t") if r["A"].startswith("ENSG")]
    assert len(data)==12
    tsv("benchmark_ids.tsv",[dict(source_row=r["row"],human_id=r["A"],mouse_id=r["P"],human_symbol=r["B"],mouse_symbol=r["Q"],human_element=r["J"],mouse_element=r["W"],human_distance=r["O"],mouse_distance=r["AB"]) for r in data])
    return data
if __name__=="__main__":
    source_ids()
    downloads()


def dist(t, interval):
    return max(0,interval[0]-t,t-interval[1])

def table(gene_file, bed_file):
    regions=defaultdict(list)
    with open(CACHE/bed_file,encoding="utf-8") as tab:
        for chrom,start,end,rep,score,strand in csv.reader(tab,delimiter="\t"):
            regions[chrom].append((int(start),int(end),rep,strand))
    values=defaultdict(list)
    with gzip.open(CACHE/gene_file,"rt",encoding="utf-8") as tab:
        for gene in csv.DictReader(tab,delimiter="\t",quoting=csv.QUOTE_NONE):
            chrom="chr"+gene["Chromosome"]
            tss=int(gene["End" if gene["Feature Strand"]=="-" else "Start"])
            best=min((dist(tss,r),r) for r in regions[chrom]) if regions[chrom] else (float("inf"),None)
            values[gene["ID"]].append((best[0],best[1],gene["Feature"],chrom,tss))
    return values

def verify():
    assert [dist(t,(15,20)) for t in (10,15,17,20,23)]==[5,0,0,0,3]
    src={(x["A"],x["P"]):x for x in source_ids()}
    with gzip.open(CACHE/"orthologous_genes.txt.gz","rt",encoding="utf-8") as tab:
        pairs=[(r["Gene stable ID"],r["Mouse gene stable ID"]) for r in csv.DictReader(tab,delimiter="\t",quoting=csv.QUOTE_NONE)]
    hcounts,mcounts=[Counter(a) for a in zip(*pairs)]
    hs=table("hTSC_RNA_RPKM.txt.gz","H3K27ac_TEs.bed")
    ms=table("mTSC_RNA_RPKM.txt.gz","mTSC_H3K27ac_TEs.bed")
    matched=[]
    boundary=[]
    total=0
    uniq=set()
    for h,m in pairs:
        if hcounts[h]!=1 or mcounts[m]!=1: continue
        for hrec in hs[h]:
            for mrec in ms[m]:
                total+=1
                uniq.add((h,m))
                hd,hte,hname,hc,ht=hrec
                md,mte,mname,mc,mt=mrec
                if 49998<=hd<=50002 or 49998<=md<=50002:
                    boundary.append(dict(human=h,mouse=m,human_distance=hd,mouse_distance=md))
                if not (hd<50000 and md<50000): continue
                ref=src.get((h,m),{})
                linked=bool(ref)
                def coord(name,chrom,te):
                    return [name,chrom,str(te[0]),str(te[1]),te[2],te[3]]
                def match(val,letters):
                    return val==[ref.get(letter) for letter in letters]
                matched.append(dict(human=h,mouse=m,s3_row=ref.get("row",""),id_match=linked,
                    human_hg38_match=match(coord(hname,hc,hte),["B","K","L","M","J","N"]),
                    mouse_mm10_match=match(coord(mname,mc,mte),["Q","X","Y","Z","W","AA"]),
                    human_distance=hd,mouse_distance=md,human_delta=hd-int(ref["O"]) if ref else "",mouse_delta=md-int(ref["AB"]) if ref else ""))
    tsv("reproduction.tsv",matched)
    tsv("boundary.tsv",boundary,["human","mouse","human_distance","mouse_distance"])
    distinct={(rec["human"],rec["mouse"]) for rec in matched}
    print(json.dumps(dict(raw=total,unique=len(uniq),joint_rows=len(matched),joint_pairs=len(distinct),boundary=boundary,
                  missing=list(src.keys()-distinct),extra=list(distinct-src.keys()))))
    assert src.keys()==distinct
if __name__=="__main__": verify()

