"""Offline publication checks for the integrated manuscript and its input tables."""
import csv
from collections import Counter, defaultdict
from hashlib import sha256
from io import TextIOWrapper
from pathlib import Path
from zipfile import ZipFile
import re
import fitz

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
DOCUMENT = HERE / 'Trophoblast_Chromatin.pdf'

def check(condition, message):
    if not condition:
        raise ValueError(message)

def verify_files():
    # Keep the manuscript release separate from the historical release hashes.
    # This lets readers verify either edition without touching an earlier file.
    paths = set()
    for line in (HERE/'SHA256SUMS.txt').read_text(encoding='utf-8').splitlines():
        digest, name = line.split('  ', 1)
        check(sha256((HERE/name).read_bytes()).hexdigest() == digest, name)
        paths.add(name)
    check({'Manuscript.md','Supplement.md',DOCUMENT.name,'build.py','charts.py',
           'verify.py','requirements.txt', *(f'figures/Figure_{n}.pdf' for n in range(1,7))}
          <= paths, 'Incomplete publication manifest')
    print(f'{len(paths)} integrated release files verified')

def csv_rows(z, key):
    with z.open(key+'.csv') as stream:
        yield from csv.DictReader(TextIOWrapper(stream,encoding='utf-8-sig'))

def verify_estimates():
    # Reconstruct the expected and observed matrices independently, without
    # importing the analysis or rendering code. The comparison uses a fixed
    # denominator even for the new localized and shared-peak diagnostics.
    with ZipFile(PROJECT/'manuscript/Additional_file_2.zip') as z:
        prefix='revision/partition/'
        rows=list(csv_rows(z,prefix+'gene_states'))
        n=len(rows)
        check(n==9176 and len({r['stratum'] for r in rows})==124,'Paired denominator')
        estimates={(r['readout'],r['term']):float(r['per1000'])
                   for r in csv_rows(z,prefix+'estimates')}
        for mode in ('broad','localized','unshared'):
            groups=defaultdict(list)
            for row in rows:
                groups[row['stratum']].append((int(row[mode+'h']),int(row[mode+'m'])))
            obs=Counter()
            expected=Counter()
            for group in groups.values():
                h=Counter(i for i,j in group)
                m=Counter(j for i,j in group)
                obs.update(group)
                for i in h:
                    for j in m:
                        expected[i,j]+=h[i]*m[j]/len(group)
            def residual(i,j):
                return 1000*(obs[i,j]-expected[i,j])/n
            double=residual(2,2)-residual(1,1)
            human=residual(2,3)-residual(1,3)
            mouse=residual(3,2)-residual(3,1)
            single=human+mouse
            for name,value in [('D',double+single),('both_informative',double),
                               ('human_only',human),('mouse_only',mouse),('one_informative',single)]:
                check(abs(value-estimates[mode,name])<1e-8,mode+' '+name)
            if mode=='broad':
                check((obs[2,2],obs[1,1],obs[1,2]+obs[2,1],obs[3,3])==(8,6,6,154),'Exclusive calls')
                check((round(single,2),round(double,2),round(double+single,2))==(1.52,0.20,1.72),'Abstract')
            print(f'{mode:10}  one species {single:8.4f}  both {double:8.4f}  total {single+double:8.4f}')
        # Derive the distance plot again from actual matched sites. This catches
        # drift between the two historical archives at the position level.
        with ZipFile(PROJECT/'concise/Article_source.zip') as a:
            d=list(csv.DictReader(TextIOWrapper(a.open('data/Fig3_distance.tsv')),delimiter='\t'))
        for species in 'hm':
            address={r[species] for r in rows}
            counts=Counter()
            for row in csv_rows(z,'core/'+species+'_matches'):
                if row['gene'] not in address:
                    continue
                pos=(int(row['erv_start'])+int(row['erv_end'])-1)//2
                dist=abs(pos-int(row['control']))
                counts[dist,'all_pairs']+=1
                counts[dist,'marked_ERV']+=int(row['erv_active'])
                counts[dist,'both']+=int(row['erv_active'])*int(row['control_active'])
            for row in d:
                if row['species']==species:
                    for k in ['all_pairs','marked_ERV','both']:
                        check(counts[1000*int(row['kb']),k]==int(row[k]),'Distance bin '+k)
        print('Distance plots agree with matched sites in both genomes')

def verify_appendix():
    # Compare every original tabular cell, including the distance thresholds
    # underneath Table S1. Normalize signs, since the source mixes two glyphs.
    def normalized(row):
        return tuple(v.replace('−','-').strip() for v in row)
    legacy=Counter()
    with fitz.open(PROJECT/'manuscript/Additional_file_1.pdf') as doc:
        for page in doc:
            for block in page.get_text('dict')['blocks']:
                if block.get('type')!=0:
                    continue
                lines=block['lines']
                if round(lines[0]['spans'][0]['size'],1) in (8.5,8.6):
                    legacy[normalized(''.join(sp['text'] for sp in l['spans']) for l in lines)]+=1
    supplement=(HERE/'Supplement.md').read_text(encoding='utf-8')
    updated=Counter(normalized(line.strip('|').split('|')) for line in supplement.splitlines()
                    if line.startswith('| ') and not line.startswith('| ---'))
    check(sum(legacy.values())>85 and not legacy-updated, f'Lost rows {legacy-updated}')
    print(f'{sum(legacy.values())} source rows including headers retained in the supplement')

def verify_pdf():
    md=(HERE/'Manuscript.md').read_text(encoding='utf-8')
    supplement=(HERE/'Supplement.md').read_text(encoding='utf-8')
    cited={int(k) for cluster in re.findall(r' \[([0-9, ]+)\]',md+supplement)
           for k in cluster.split(',')}
    check(cited==set(range(1,37)), 'Bibliography mismatch')
    links=set(re.findall(r'\]\((https://[^)]+)\)',md))
    with fitz.open(DOCUMENT) as d:
        check(len(d)==19 and len(d.get_toc())==19, 'Article and appendix page count')
        check('Technical supplement' in d[10].get_text(),'Appendix start')
        uris=set()
        for index,page in enumerate(d):
            for x0,y0,x1,y1,t,*_ in page.get_text('words'):
                check(41<=x0<=x1<=554 and 10<=y0<=y1<=825 and '�' not in t,
                      f'Page {index+1} margin or glyph issue: {t}')
                check(y1<800 or y0>804,'Footer collision')
            for link in page.get_links():
                if link['kind']==fitz.LINK_URI:
                    uris.add(link['uri'])
                else:
                    check(0<=int(link['page'])<=18+(link['kind']==fitz.LINK_NAMED),
                          'Missing internal destination')
            if index<6:
                with fitz.open(HERE/'figures'/f'Figure_{index+1}.pdf') as art:
                    # Each embedded panel has the exact text of its vector master.
                    flatten=lambda s:re.sub(r'\s+','',s)
                    check(flatten(art[0].get_text()) in flatten(page.get_text()),'Figure text')
        check(links==uris and len(links)==39, 'Missing links')
        # Check that all supplementary data rows made it through typesetting.
        body=''.join(''.join(p.get_text().split()) for p in list(d)[10:])
        for line in supplement.splitlines():
            if line.startswith('| ') and not line.startswith('| ---'):
                check(''.join(line.replace('|','').split()) in body,line)
        print('10 article pages, 9 supplement pages, 6 vector figures and 36 linked references verified')

if __name__=='__main__':
    verify_files()
    verify_estimates()
    verify_appendix()
    verify_pdf()
