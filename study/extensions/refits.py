"""Section 5A2/3 regional sensitivity analyses (standard library, local files only).

Run from the project with .venv\\Scripts\\python.exe -B FreshStudy\\extensions\\refits.py
Add --test to run synthetic fixtures only. No acquisition and no core worker.
"""
import bisect
import csv
import gzip
import hashlib
import heapq
import io
import itertools
import json
import platform
import re
import sys
import tarfile
from collections import Counter, defaultdict
from contextlib import contextmanager
from pathlib import Path

OUT = Path(__file__).resolve().parent
BASE = OUT.parent
CACHE = BASE / "cache"
SRC = BASE / "audit" / "analysis"
sys.path.insert(0, str(BASE))
import run_exp2 as engine

MARKS = engine.MARKS
MODELS = ("primary", "half", "longest", "merge", "shared", "cuttag_ac", "chip_ac")
SEED = 260616
WINDOW = 50000
check = engine.check
dump = engine.dump
table = engine.table


def rows(name):
    with (SRC / name).open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


@contextmanager
def ledger(name, fields):
    """Stream spreadsheet-size audit tables with deterministic gzip headers."""
    dest = OUT / (name + ".tsv.gz")
    tmp = dest.with_suffix(".tmp")
    with tmp.open("wb") as file, gzip.GzipFile("", "wb", fileobj=file, mtime=0, compresslevel=1) as gz:
        with io.TextIOWrapper(gz, encoding="utf-8", newline="") as txt:
            wr = csv.writer(txt, delimiter="\t", lineterminator="\n")
            wr.writerow(fields.split())
            yield wr.writerow
    tmp.replace(dest)


def benchmark():
    """Rebuild the joined population and check every reported positive identity."""
    with gzip.open(CACHE / "orth", "rt", encoding="latin1") as stream:
        pairs = [(r["Gene stable ID"], r["Mouse gene stable ID"])
                 for r in csv.DictReader(stream, delimiter="\t")]
    freq = [Counter(pair[j] for pair in pairs) for j in (0, 1)]
    rna = {}
    flow = Counter(biomart_rows=len(pairs), distinct_biomart_pairs=len(set(pairs)))
    for sp, species in zip("hm", ("human", "mouse")):
        db = defaultdict(list)
        intervals = defaultdict(list)
        with (CACHE / species).open() as bed:
            for c, a, b, label, *_ in csv.reader(bed, delimiter="\t"):
                intervals[c].append((int(a), int(b), label))
        with gzip.open(CACHE / (sp+"rna"), "rt", encoding="latin1") as stream:
            for i, r in enumerate(csv.DictReader(stream, delimiter="\t"), 2):
                flow[sp+"_rna_rows"] += 1
                strand = r["Feature Strand"]
                tss = int(r["End" if strand == "-" else "Start"])
                db[r["ID"]].append((i, r["Feature"], strand, "chr"+r["Chromosome"], tss))
        flow[sp+"_rna_ids"] = len(db)
        rna[sp] = db, intervals
    hits = []
    with ledger("joins", "biomart_line h m h_id_rows m_id_rows h_rna_rows m_rna_rows joined_rows disposition") as wr:
        for i, (h, m) in enumerate(pairs, 2):
            x, y = freq[0][h], freq[1][m]
            rh, rm = rna["h"][0].get(h, []), rna["m"][0].get(m, [])
            n = 0
            if not h or not m:
                reason = "missing_id"
            elif x != 1 or y != 1:
                reason = "repeated_orthology_id"
            else:
                flow["unique_orthology_rows"] += 1
                n = len(rh)*len(rm)
                flow["joined_rows"] += n
                flow["joined_distinct_pairs"] += int(bool(n))
                flow["ambiguous_joined_rows"] += n if n > 1 else 0
                reason = "missing_RNA" if not n else "repeated_join" if n > 1 else "single"
                for hh, mm in itertools.product(rh, rm):
                    hit = dict(h=h, m=m)
                    eligible = True
                    for sp, (line, symbol, strand, c, t) in zip("hm", (hh, mm)):
                        # Literal interval enumeration, independent of prefix maxima.
                        d, a, b, lab = min(((max(0, a-t, t-b), a, b, label)
                                           for a, b, label in rna[sp][1].get(c, ())),
                                          default=(10**10, None, None, None))
                        if abs(d-WINDOW) <= 2:
                            flow["near_threshold_sides"] += 1
                        if d >= WINDOW:
                            eligible = False
                        hit.update({sp+"name": symbol, sp+"line": line, sp+"strand": strand,
                                    sp+"chr": c, sp+"tss": t, sp+"start": a, sp+"end": b,
                                    sp+"label": lab, sp+"dist": d})
                    if eligible:
                        hits.append(hit)
            flow[reason] += 1
            wr((i, h, m, x, y, len(rh), len(rm), n, reason))
    def identity(r):
        return tuple(str(r[s+k]) for s in "hm" for k in ("", "name", "chr", "tss", "dist"))
    check(len(hits) == 12 and Counter(map(identity, hits)) ==
          Counter(map(identity, rows("published_overlap.tsv"))), "benchmark identity mismatch")
    check(not flow["near_threshold_sides"], "benchmark threshold ambiguity")
    check(flow["joined_rows"] == flow["ambiguous_joined_rows"]+flow["single"], "joined row conservation")
    table(OUT / "twelve.tsv", hits)
    dump(OUT / "joins.json", dict(flow))
    return flow


GID = re.compile(r'gene_id "([^".]+)')
TID = re.compile(r'transcript_id "([^".]+)')


def annotation(path, sizes):
    """All coding IDs include non-autosomes, but only autosomes can take sites."""
    promoters = defaultdict(set)
    coding, outer, lengths, transcripts, strand = set(), {}, Counter(), {}, {}
    with gzip.open(path, "rt") as source:
        for line in source:
            if line.startswith("#"):
                continue
            c, _, ft, a, b, _, sign, _, attrs = line.rstrip().split("\t")
            if ft not in ("gene", "transcript", "exon"):
                continue
            if ft == "gene" and 'gene_type "protein_coding"' in attrs:
                gid = GID.search(attrs)[1]
                coding.add(gid)
            if c not in sizes:
                continue
            start, end = int(a)-1, int(b)
            check(0 <= start < end <= sizes[c] and sign in ("+", "-"), "GTF bounds")
            t = start if sign == "+" else end-1
            if ft != "exon":
                promoters[c].add(t)
            if 'gene_type "protein_coding"' not in attrs:
                continue
            if ft == "gene":
                check(gid not in outer, "duplicate coding gene")
                outer[gid], strand[gid] = (c, t), sign
            elif 'transcript_type "protein_coding"' in attrs:
                tid = TID.search(attrs)[1]
                if ft == "transcript":
                    check(tid not in transcripts, "duplicate coding transcript")
                    transcripts[tid] = (GID.search(attrs)[1], c, t, sign)
                else:
                    lengths[tid] += end-start
    choice = {}
    for tid, (gene, c, t, sign) in transcripts.items():
        check(gene in outer and c == outer[gene][0] and sign == strand[gene], "transcript mismatch")
        if lengths[tid]:
            pick = (-lengths[tid], tid, c, t)
            if gene not in choice or pick < choice[gene]:
                choice[gene] = pick
    tx = {g:(rec[2], rec[3]) for g, rec in choice.items()}
    return coding, outer, tx, strand, {c:sorted(promoters[c]) for c in sizes}, choice


def coding_index(d, sizes):
    ids = defaultdict(list)
    for g, loc in d.items():
        ids[loc].append(g)
    points = {c:[] for c in sizes}
    for c, t in ids:
        points[c].append(t)
    return {c:sorted(v) for c, v in points.items()}, ids


def closest(points, x):
    if not points:
        return None, 10**12
    i = bisect.bisect_left(points, x)
    left = x-points[i-1] if i else 10**12
    right = points[i]-x if i < len(points) else 10**12
    t = None if left == right else points[i-1] if left < right else points[i]
    return t, min(left, right)


def assignment(idx, c, x, prom):
    t, d = closest(idx[0][c], x)
    genes = idx[1][c,t] if t is not None else ()
    if prom <= 2000:
        why = "promoter"
    elif t is None:
        why = "equidistant" if idx[0][c] else "no_coding_TSS"
    elif len(genes) != 1:
        why = "coincident"
    elif d >= 100000:
        why = "outside_100kb"
    elif d >= WINDOW:
        why = "50_to_100kb"
    else:
        why = "retained"
    return genes, d, why


class Union:
    """Coverage by distinct bases of the union of mark intervals, half open."""
    def __init__(self, intervals):
        self.starts, self.ends, self.before = [], [], []
        total = 0
        for a,b in sorted(intervals):
            check(0 <= a < b, "invalid peak")
            if self.ends and a <= self.ends[-1]:
                total += max(0, b-self.ends[-1])
                self.ends[-1] = max(b, self.ends[-1])
            else:
                self.starts.append(a)
                self.ends.append(b)
                self.before.append(total)
                total += b-a

    def point(self, x):
        i = bisect.bisect_right(self.starts, x)-1
        return i >= 0 and x < self.ends[i]

    def bases_before(self, x):
        i = bisect.bisect_left(self.starts, x)-1
        return 0 if i < 0 else self.before[i]+min(x, self.ends[i])-self.starts[i]


def marks_at(marks, a, b):
    x = (a+b-1)//2
    calls = tuple(int(m.point(x)) for m in marks)
    covered = tuple(m.bases_before(b)-m.bases_before(a) for m in marks)
    half = tuple(int(2*k >= b-a) for k in covered)
    return calls, covered, half


def qualified(x):
    return int(x[0] and x[1] and not x[2])


def merge(blocks):
    """A chain spans the intervening gaps. Apply length eligibility downstream."""
    start = end = None
    ids = []
    for a,b,line in sorted(blocks):
        if ids and a > end+100:
            yield start,end,ids
            ids, end = [], None
        if not ids:
            start = a
        end = max(end,b) if ids else b
        ids.append(line)
    if ids:
        yield start,end,ids


def load_chip(sp):
    def read(stream):
        data = defaultdict(list)
        for ln in stream:
            if not ln.strip() or ln.startswith((b"#", b"track", b"browser")):
                continue
            c, a, b, *_ = ln.decode().split()
            if re.fullmatch("chr[1-9][0-9]?", c):
                data[c].append((int(a), int(b)))
        check(len(data)>=19, "incomplete external peak coverage")
        return {c:Union(v) for c,v in data.items()}
    if sp == "h":
        with gzip.open(CACHE / "h_external", "rb") as stream:
            return read(stream)
    with tarfile.open(CACHE / "m_external", "r:*") as archive:
        mem = archive.getmember("GSM1035380_ts_h3k27ac_broad_peaks.bed.gz")
        check(mem.isfile() and mem.size < 50000000, "invalid archive member")
        with gzip.GzipFile(fileobj=archive.extractfile(mem)) as stream:
            return read(stream)


def lift(stream, queries):
    """Map mm10 point to mm9 in one aligned chain block, reject multiplicities."""
    result = defaultdict(dict)
    for ln in stream:
        if not ln.strip():
            continue
        if ln.startswith("chain "):
            _, _, c, _, ts, x, _, q, size, sign, y, _, _ = ln.split()
            check(ts == "+" and sign in ("+","-"), "invalid chain")
            x, y, size = int(x), int(y), int(size)
            arr = queries.get(c, ())
            k = bisect.bisect_left(arr,x)
            continue
        block = list(map(int, ln.split()))
        n = block[0]
        while k < len(arr) and arr[k] < x+n:
            p = arr[k]
            if p >= x:
                pos = y+p-x
                dest = (q, pos if sign == "+" else size-1-pos)
                result[c][p] = dest if p not in result[c] else None
            k += 1
        if len(block) == 3:
            x += n+block[1]
            y += n+block[2]
    return result


def audit100(sp, samples, sites, strand, promoters, raw, unions):
    """Check sampled loci by exhaustive scans and both edges of nearby peaks."""
    result = []
    for group, records in sorted(samples.items()):
        check(len(records)==25, "missing strand combination")
        for score, line, c, a, b, orient, gene, d, mid, cov, prom in sorted(records):
            x = (a+b-1)//2
            check(strand[gene]+orient == group, "strand mismatch")
            nearest = sorted((abs(t-x),g) for g,t in sites[c])
            check(nearest[0] == (d,gene) and nearest[1][0]>d, "nearest mismatch")
            check(prom == min(abs(t-x) for t in promoters[c]) and prom > 2000, "promoter mismatch")
            rec = dict(species=sp,line=line,chrom=c,start=a,end=b,midpoint=x,repeat_strand=orient,
                       gene=gene,gene_strand=strand[gene],TSS_distance=d,promoter_distance=prom)
            for k, mark in enumerate(MARKS):
                intervals = raw[k][c]
                nearby = [(u,v) for u,v in intervals if u < b and v > a]
                check(mid[k] == int(any(u <= x < v for u,v in nearby)), "midpoint mismatch")
                direct = sum(any(u<=j<v for u,v in nearby) for j in range(a,b))
                check(cov[k] == direct, "coverage mismatch")
                # Test boundaries of a nearby union, explicitly including one base outside.
                idx = unions[c][k]
                i = max(0,bisect.bisect_right(idx.starts,x)-1)
                u,v = idx.starts[i],idx.ends[i]
                check([idx.point(t) for t in (u-1,u,v-1,v)] == [False,True,True,False], "edge")
                rec.update({mark+"_mid":mid[k],mark+"_bp":direct,mark+"_union_start":u,mark+"_union_end":v})
            result.append(rec | {"checks":"pass"})
    check(len(result)==100, "sample size")
    table(OUT / (sp+"_audit100.tsv"),result)


def species(sp):
    print(sp, "annotation", engine.stamp(), flush=True)
    with (CACHE / (sp+"sizes")).open() as fh:
        sizes = {c:int(n) for c,n,*_ in csv.reader(fh,delimiter="\t") if re.fullmatch("chr[1-9][0-9]?",c)}
    check(len(sizes)==(22 if sp=="h" else 19), "autosome dictionary")
    coding, outer, tx, strand, pro, choice = annotation(CACHE / (sp+"gtf"),sizes)
    indexes = coding_index(outer,sizes),coding_index(tx,sizes)
    counts, switches = Counter(), Counter()
    with ledger(sp+"_transcripts", "gene chrom strand outer_TSS selected_transcript exon_bp transcript_TSS shared_outer shared_tx") as write:
        for g,(c,t) in sorted(outer.items()):
            length,tid,_,u = choice.get(g,(0,"",None,None))
            write((g,c,strand[g],t,tid,-length,u,len(indexes[0][1][c,t]),len(indexes[1][1].get((c,u),()))))
            counts["new_TSS"] += int(u is not None and t!=u)
    counts.update(coding_ids=len(coding),autosomal_coding=len(outer),with_coding_transcript=len(tx))
    del choice
    raw = [engine.read_peaks(CACHE / (sp+mark), sizes)[1] for mark in MARKS]
    unions = {c:[Union(r[c]) for r in raw] for c in sizes}
    bg = {c:sorted({(a+b-1)//2 for a,b in raw[0][c]}) for c in sizes}
    covered = defaultdict(set)
    chip = load_chip(sp)
    # The validated outgroup table covers every assigned <50 kb opportunity.
    queries = defaultdict(set)
    for r in rows(sp+"_outgroup.tsv"):
        queries[r["chrom"]].add((int(r["start"])+int(r["end"])-1)//2)
    if sp == "m":
        with gzip.open(CACHE / "chain9","rt") as chain:
            mapped = lift(chain,{c:sorted(v) for c,v in queries.items()})
    del queries
    og = iter(rows(sp+"_outgroup.tsv"))
    distal = iter(rows(sp+"_distal_erv.tsv"))
    matched = Counter((r["gene"],int(r["erv_start"]),int(r["erv_end"])) for r in rows(sp+"_matches.tsv"))
    # Core outgroup output is grouped by gene, whereas RepeatMasker is in source order.
    calls = defaultdict(list)
    for r in og:
        calls[r["gene"]].append((int(r["start"]),int(r["end"]),r["outgroup"]))
    for v in calls.values():
        v.reverse()
    genes = defaultdict(lambda:defaultdict(lambda:[0,0]))
    background = defaultdict(Counter)
    samples = defaultdict(list)
    blocks = defaultdict(list)
    def add(model,g,positive):
        tally = genes[model][g]
        tally[0] += 1
        tally[1] += positive
    print(sp, "loci", engine.stamp(), flush=True)
    for c in sizes:
        check(all(m.starts for m in unions[c]), "missing chromosome in peaks")
    header = ("line chrom start end strand name family outer_reason nearest_ids distance promoter_distance "
              "tx_reason tx_ids tx_distance ac me1 me3 ac_bp me1_bp me3_bp mid_active half_active matched "
              "outgroup ChIP_eligibility ChIP_chr ChIP_point ChIP_ac")
    with ledger(sp+"_loci", header) as write, gzip.open(CACHE / (sp+"rmsk"), "rt", encoding="latin1") as source:
        for line, text in enumerate(source,1):
            v = text.split("\t",13)
            counts["all_repeat_rows"] += 1
            c,orient,name,kind,fam = v[5],v[9],v[10],v[11],v[12]
            a,b = int(v[6]),int(v[7])
            if c in sizes:
                check(0<=a<b<=sizes[c],"repeat bounds")
                positions = bg[c]
                i = bisect.bisect_left(positions,a)
                while i < len(positions) and positions[i] < b:
                    covered[c].add(positions[i])
                    i += 1
            if kind!="LTR" or fam not in ("ERV1","ERVK","ERVL"):
                counts["not_LTR" if kind!="LTR" else "other_LTR_family"] += 1
                continue
            counts["candidate_class"] += 1
            label = (line,c,a,b,orient,name,fam)
            if c not in sizes or b-a < 100:
                why = "non_autosome" if c not in sizes else "short"
                if c in sizes:
                    blocks[c,name,orient].append((a,b,line))
                counts["outer_"+why] += 1
                counts["tx_"+why] += 1
                write(label+(why,None,None,None,why)+("",)*(len(header.split())-12))
                continue
            check(orient in ("+","-"), "repeat orientation")
            blocks[c,name,orient].append((a,b,line))
            x = (a+b-1)//2
            prom = closest(pro[c],x)[1]
            ids,d,why = assignment(indexes[0],c,x,prom)
            tids,td,tw = assignment(indexes[1],c,x,prom)
            counts["outer_"+why] += 1
            counts["tx_"+tw] += 1
            lead = label+(why,",".join(ids),d,prom,tw,",".join(tids),td)
            if why not in ("retained","50_to_100kb","coincident") and tw!="retained":
                write(lead+("",)*(len(header.split())-len(lead)))
                continue
            mid,cov,half = marks_at(unions[c],a,b)
            positive,byhalf = qualified(mid),qualified(half)
            hit,stat,mask,q,y,ac = "", "", "", "", "", ""
            if tw=="retained":
                add("longest",tids[0],positive)
            if why in ("retained","coincident") and d<WINDOW:
                for g in ids:
                    add("shared",g,positive)
            if why in ("retained","50_to_100kb"):
                g = ids[0]
                r = next(distal)
                check((r["gene"],r["chrom"],int(r["start"]),int(r["end"]),int(r["dist"]),r["name"],
                       r["clade"],int(r["divergence"]),int(r["ac"]),int(r["me1"]),int(r["me3"]),int(r["active"]))
                      == (g,c,a,b,d,name,fam,int(v[2]),*mid,positive), "core locus mismatch")
            if why == "retained":
                add("primary",g,positive)
                add("half",g,byhalf)
                for mark,left,right in zip((*MARKS,"active"),(*mid,positive),(*half,byhalf)):
                    switches[mark,left,right] += 1
                start,end,stat = calls[g].pop()
                check((a,b)==(start,end), "outgroup order")
                add(stat,g,positive)
                if stat!="unresolved":
                    add("resolved",g,positive)
                hit = int(matched[g,a,b]>0)
                if hit:
                    matched[g,a,b] -= 1
                    add("matched",g,positive)
                if hit and stat=="short_gap_candidate":
                    add("matched_short",g,positive)
                dest = (c,x) if sp=="h" else mapped[c].get(x)
                if dest is None:
                    mask = "multiple" if x in mapped[c] else "unaligned"
                else:
                    q,y = dest
                    mask = "callable" if q in chip else "absent_chromosome"
                counts["chip_"+mask] += 1
                if mask == "callable":
                    ac = int(chip[q].point(y))
                    add("cuttag_ac",g,mid[0])
                    add("chip_ac",g,ac)
                    switches["CutTag_vs_ChIP_ac",mid[0],ac] += 1
                key = strand[g]+orient
                score = int.from_bytes(hashlib.sha256(f"{SEED}:{sp}:{line}".encode()).digest()[:8],"big")
                heapq.heappush(samples[key],(-score,line,c,a,b,orient,g,d,mid,cov,prom))
                if len(samples[key])>25:
                    heapq.heappop(samples[key])
            write(lead+mid+cov+(positive,byhalf,hit,stat,mask,q,y,ac))
    check(not any(matched.values()) and not any(calls.values()) and next(distal,None) is None,
          "unused core rows")
    check(counts["candidate_class"]==sum(n for key,n in counts.items() if key.startswith("outer_")),
          "locus conservation")
    del calls, matched
    # Reassign all eligible nonrepeat background points to the altered TSS set.
    for c,arr in bg.items():
        for x in arr:
            if x in covered[c] or not unions[c][1].point(x) or unions[c][2].point(x):
                continue
            prom = closest(pro[c],x)[1]
            for label,idx in zip(("primary","longest"), indexes):
                ids,d,why = assignment(idx,c,x,prom)
                if why=="retained":
                    background[label][ids[0]] += 1
                if label=="primary" and why in ("retained","coincident") and d<WINDOW:
                    background["shared"].update(ids)
    print(sp, "merges and audit", engine.stamp(), flush=True)
    with ledger(sp+"_merged","chrom start end name strand rmsk_lines reason nearest_ids distance active") as write:
        for (c,name,orient),parts in sorted(blocks.items()):
            check(orient in ("+","-"),"merge orientation")
            for a,b,lines in merge(parts):
                x = (a+b-1)//2
                counts["merged_source_rows"] += len(lines)
                counts["compound_intervals"] += int(len(lines)>1)
                ids,d,why = assignment(indexes[0],c,x,closest(pro[c],x)[1])
                if b-a < 100:
                    why = "short"
                counts["merged_"+why] += 1
                active = ""
                if why=="retained":
                    active = qualified([int(m.point(x)) for m in unions[c]])
                    add("merge",ids[0],active)
                write((c,a,b,name,orient,",".join(map(str,lines)),why,",".join(ids),d,active))
    check(counts["merged_source_rows"]+counts["outer_non_autosome"]==counts["candidate_class"],
          "merge conservation")
    del blocks
    sites = defaultdict(list)
    for g,(c,t) in outer.items():
        sites[c].append((g,t))
    audit100(sp,samples,sites,strand,pro,raw,unions)
    check(sum(counts[k] for k in ("candidate_class","other_LTR_family","not_LTR")) == counts["all_repeat_rows"],
          "source count conservation")
    tally = []
    for model, tab in sorted(genes.items()):
        tally.append(dict(model=model,genes=len(tab),positive_genes=sum(n>0 for _,n in tab.values()),
                          opportunities=sum(n for n,_ in tab.values()),marked=sum(n for _,n in tab.values())))
    check(sum(n for n,_ in genes["primary"].values()) == counts["outer_retained"], "source opportunity count")
    check(sum(n for n,_ in genes["chip_ac"].values()) == counts["chip_callable"], "callable sites")
    table(OUT / (sp+"_gene_counts.tsv"),tally)
    table(OUT / (sp+"_locus_counts.tsv"),[dict(stage=k,count=v) for k,v in sorted(counts.items())])
    table(OUT / (sp+"_switches.tsv"),[dict(mark=k,first=a,second=b,sites=switches[k,a,b])
             for k in (*MARKS,"active","CutTag_vs_ChIP_ac") for a,b in itertools.product((0,1),repeat=2)])
    return dict(coding=coding,outer=outer,tx=tx,genes=genes,bg=background,counts=counts)


def design(source, data, model):
    pairs = []
    for r in source:
        rec = {"h":r["h"],"m":r["m"],"symbol":r["hname"]}
        strata = []
        for sp in "hm":
            db, g = data[sp],r[sp]
            n,pos = db["genes"][model].get(g,(0,0))
            if not n:
                break
            c,t = db["tx" if model=="longest" else "outer"][g]
            bg = db["bg"][model if model in ("longest","shared") else "primary"][g]
            strata.extend([int(n>1)+int(n>4),int(bg>0),int(float(r[sp+"expr"]) > -1)])
            rec.update({sp+"chr":c,sp+"tss":t,sp+"n":n,sp+"bg":bg,sp+"pos":int(pos>0),
                        sp+"positive_sites":pos})
        else:
            rec["stratum"] = "".join(map(str,strata))
            pairs.append(rec)
    return pairs


def check_table(designed,name):
    def essential(seq):
        return sorted(tuple(str(r[k]) for k in ("h","m","stratum","hchr","htss","hn","hbg","hpos",
                                                "mchr","mtss","mn","mbg","mpos")) for r in seq)
    check(essential(designed)==essential(rows(name)), "disagreement with "+name)


def attrition(source,data,flow):
    tally = []
    for key in ("biomart_rows","unique_orthology_rows","joined_rows","joined_distinct_pairs","single"):
        tally.append(dict(parent="source",stage=key,h_side=None,m_side=None,both=flow[key],
                          excluded_from_parent=None))
    check(len(source)==flow["single"],"single pair count")
    parents = {"coding":"single","autosomal":"coding","coordinate_callable":"autosomal",
               "primary":"coordinate_callable","matched":"primary","resolved":"primary",
               "aligned_midpoint":"primary","short_gap_candidate":"primary","matched_short":"matched",
               "chip_ac":"primary","longest":"autosomal","shared":"autosomal","merge":"autosomal"}
    passed = Counter()
    fields = "h m primary_disposition " + " ".join(sp+"_"+k for k in parents for sp in "hm")
    with ledger("pair_audit",fields) as write:
        for r in source:
            flags = {}
            for sp in "hm":
                d, g = data[sp],r[sp]
                flags[sp,"coding"] = int(g in d["coding"])
                flags[sp,"autosomal"] = int(g in d["outer"])
                # Complete reference chromosome and three peak files in the core.
                # This checks coordinate eligibility, not sequencing accessibility.
                flags[sp,"coordinate_callable"] = flags[sp,"autosomal"]
                for k in list(parents)[3:]:
                    flags[sp,k] = d["genes"][k].get(g,(0,0))[0]
            failed = "retained"
            for k in parents:
                a,b = flags["h",k]>0,flags["m",k]>0
                passed["h",k] += a
                passed["m",k] += b
                passed["both",k] += int(a and b)
                if k in ("coding","autosomal","coordinate_callable","primary") and not (a and b) and failed=="retained":
                    failed = "failed_"+k+"_"+("both" if not (a or b) else "h" if not a else "m")
            write((r["h"],r["m"],failed,*(flags[sp,k] for k in parents for sp in "hm")))
    passed["both","single"] = len(source)
    for k,parent in parents.items():
        n = passed["both",k]
        tally.append(dict(parent=parent,stage=k,h_side=passed["h",k],m_side=passed["m",k],both=n,
                          excluded_from_parent=passed["both",parent]-n))
    for child,parent in parents.items():
        check(passed["both",child]<=passed["both",parent], "attrition increased")
    table(OUT / "attrition.tsv",tally)


def regional(source,data):
    tables = {k:design(source,data,k) for k in MODELS}
    check_table(tables["primary"],"opportunities.tsv")
    check_table(tables["chip_ac"],"external_pairs.tsv")
    check_table(design(source,data,"short_gap_candidate"),"flank_cohort.tsv")
    for mode in ("cuttag_ac","chip_ac"):
        tables[mode+"_thin"] = engine.thin(tables[mode])
    for one,two in (("primary","half"),("cuttag_ac","chip_ac"),("cuttag_ac_thin","chip_ac_thin")):
        for r,z in zip(tables[one],tables[two],strict=True):
            check(all(r[k]==z[k] for k in ("h","m","hn","mn","stratum")), "assay cohort mismatch")
    results, strata, differences = [], [], []
    with ledger("regional_pairs","model h m symbol hchr htss hn hbg hpos hpositive_sites mchr mtss mn mbg mpos mpositive_sites stratum") as write:
        for mode,cohort in tables.items():
            cells = defaultdict(lambda:[0,0,0,0])
            for r in cohort:
                a,b = r["hpos"], r["mpos"]
                v = cells[r["stratum"]]
                v[0] += 1
                v[1] += a
                v[2] += b
                v[3] += a*b
                write((mode,*r.values()))
            for k,(n,a,b,o) in sorted(cells.items()):
                strata.append(dict(model=mode,stratum=k,N=n,H=a,M=b,both=o,expected=a*b/n,
                                   informative=int(0<a<n and 0<b<n)))
            res = engine.exact(cells.values())
            results.append(dict(model=mode, **res,
                         informative=sum(0<a<n and 0<b<n for n,a,b,o in cells.values()),
                         excess_per_1000=1000*(res["both"]-res["expected"])/res["N"]))
            if mode=="primary":
                continue
            reference = mode.replace("chip_ac","cuttag_ac") if "chip_ac" in mode else "primary"
            before = {r["h"]:r for r in tables[reference]}
            after = {r["h"]:r for r in cohort}
            common = sorted(before.keys() & after.keys())
            for key in ("h","m","joint"):
                def state(r):
                    return r["hpos"]*r["mpos"] if key=="joint" else r[key+"pos"]
                counts = Counter((state(before[g]),state(after[g])) for g in common)
                differences.append(dict(reference=reference,mode=mode,side=key,common=len(common),
                    left_frame=len(before)-len(common),entered_frame=len(after)-len(common),
                    positive_leaving=sum(state(before[g]) for g in before.keys()-after.keys()),
                    positive_entering=sum(state(after[g]) for g in after.keys()-before.keys()),
                    neither=counts[0,0],loss=counts[1,0],gain=counts[0,1],both=counts[1,1]))
    table(OUT / "regional.tsv",results)
    table(OUT / "regional_strata.tsv",strata)
    table(OUT / "regional_changes.tsv",differences)


def fixtures():
    u = Union([(6,12),(0,3),(1,3),(2,5),(12,13)])
    check([u.point(i) for i in (-1,0,4,5,6,12,13)] == [False,True,True,False,True,True,False],"edges")
    check(u.bases_before(13)-u.bases_before(1)==11,"union bases")
    mid,cov,half = marks_at((Union([(0,5)]),Union([(3,8)]),Union([(5,10)])),0,10)
    check(cov==(5,5,5) and qualified(mid)==1 and qualified(half)==0, "50 percent veto")
    check(qualified(marks_at((Union([(5,10)]),Union([(0,5)]),Union([(1,5)])),0,10)[2])==1,
          "50 percent inclusion")
    check(list(merge([(150,200,2),(0,50,1),(301,350,3)]))==[(0,200,[1,2]),(301,350,[3])],"gap")
    idx = coding_index({"a":("c",10000),"b":("c",20000),"c":("c",20000)}, {"c":90000})
    check(assignment(idx,"c",15000,5000)[2]=="equidistant","tie")
    check(assignment(idx,"c",24000,4000)[2]=="coincident","shared")
    check(assignment(idx,"c",12000,2000)[2]=="promoter","promoter")
    check(assignment(idx,"c",12001,2001)[2]=="retained","promoter edge")
    check(assignment(coding_index({"a":("c",10000)},{"c":90000}),"c",60000,50000)[2]=="50_to_100kb",
          "strict window")
    chain = "chain 1 c 20 + 0 10 q 30 - 2 12 1\n10\nchain 1 c 20 + 3 6 q 30 + 9 12 2\n3\n"
    check(lift(io.StringIO(chain),{"c":[0,3,6,9,10]})["c"]=={0:("q",27),3:None,6:("q",21),9:("q",18)},
          "reverse and nonunique mapping")
    from tempfile import TemporaryDirectory
    with TemporaryDirectory(dir=OUT) as folder:
        path = Path(folder)/"test.gz"
        with gzip.open(path,"wt") as stream:
            def emit(kind,a,b,tid="",tp="protein_coding",gid="G.1",sign="-"):
                attrs = f'gene_id "{gid}"; gene_type "protein_coding"; transcript_id "{tid}"; transcript_type "{tp}";'
                stream.write(f"c\t.\t{kind}\t{a}\t{b}\t.\t{sign}\t.\t{attrs}\n")
            emit("gene",5,160)
            for tid,start,end,tp in [("B.1",5,90,"protein_coding"),("A.2",10,95,"protein_coding"),
                                     ("Y.1",5,160,"retained_intron"),("C.1",5,140,"protein_coding")]:
                emit("transcript",start,end,tid,tp)
                if tid=="C.1":
                    emit("exon",5,20,tid,tp)
                    emit("exon",130,140,tid,tp)
                else:
                    emit("exon",start,end,tid,tp)
            emit("gene",170,190,gid="P.1",sign="+")
        _,outer,tx,_,pro,pick = annotation(path,{"c":200})
        check(outer=={"G":("c",159),"P":("c",169)} and tx=={"G":("c",94)} and
              pick["G"][:2]==(-86,"A") and 139 in pro["c"],"coding choice")
    print("All synthetic fixtures passed.",flush=True)


def main():
    fixtures()
    if sys.argv[1:]==["--test"]:
        return
    check(not sys.argv[1:],"Use --test or no arguments")
    check((BASE / "audit" / "validation.json").is_file(), "waiting for validated core")
    keys = [*engine.ORIGINAL,"h_external","m_external","chain9"]
    keys.extend(sp+k for sp in "hm" for k in ("sizes","gtf","rmsk",*MARKS))
    metadata = dict(started=engine.stamp(),python=sys.version,platform=platform.platform(),seed=SEED,
                    script_sha256=engine.digest(Path(__file__)),fixtures="passed",inputs={})
    for key in keys:
        sha = engine.digest(CACHE / key)
        metadata["inputs"][key] = sha
        pin = CACHE / (key+".sha256")
        check(sha==pin.read_text().strip() if pin.exists() else sha==engine.REFERENCE_SHA256[key],key)
    for name in ("unique_pairs","published_overlap","opportunities","external_pairs","flank_cohort",
                 *(s+"_"+k for s in "hm" for k in ("distal_erv","outgroup","matches"))):
        metadata["inputs"][name+".tsv"] = engine.digest(SRC / (name+".tsv"))
    dump(OUT / "environment.json",metadata)
    flow = benchmark()
    source = list(rows("unique_pairs.tsv"))
    data = {sp:species(sp) for sp in "hm"}
    attrition(source,data,flow)
    regional(source,data)
    metadata.update(finished=engine.stamp(),status="complete")
    dump(OUT / "environment.json",metadata)
    print("Sensitivity analyses complete.",flush=True)


if __name__=="__main__":
    main()
