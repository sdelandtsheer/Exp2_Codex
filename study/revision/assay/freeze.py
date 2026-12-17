"""Lock revision definitions, identifiers and hashes before exposing pair-level responses."""
from collect import *
plan="""# Exploratory assay substitution freeze

The expansion follows the original regional and paired analyses. This document fixes rules before rescoring any endpoint in these alternative tracks. Initial format checks inspected the first two intervals per track and series metadata.

## Inputs and eligibility

- Discovery is the six series BED tracks from [GSE200761](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200761) for CT27 hTSC and EGFP mTSC CUT&Tag. The source opportunity and match TSVs, autosome dictionaries, and definition of linked components are frozen. No new locus, donor, family or gene selection.
- Mouse replacement uses [GSE316712](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316712), [GSM9458912](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9458912) H3K27ac, GSM9458913 H3K4me1 and GSM9458914 H3K4me3, with IgG sample GSM9458915. Each sample has B6 mTSC metadata. [Amante et al.](https://doi.org/10.26508/lsa.202603923), Results Fig. 1 / S1A, Methods cell culture and Data availability distinguish a newly derived C57BL/6 line from the GFP TSC profiles reused from GSE200761. Use only these three B6 sample BEDs. Exclude tissue, differentiated cells, the GFP line, perturbation experiments and M. pahari. Records indicate Mus musculus mm10, CUT&Tag, Bowtie2 with MAPQ >=2 and GoPeaks. No separate perturbation or differentiation label. One peak set per mark. Replacing the mouse side changes both line and processing, within a related research group.
- Human replacement uses [GSE212265](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE212265), CT27 baseline stem ChIP-seq, TSC H3K27ac GSM6522548–49, H3K4me1 GSM7596519–20 and H3K4me3 GSM6522558. Input GSM6522578. Use one series TSC peak set per mark. Exclude EVT, time-course differentiation, TF and other assays. [Kim et al.](https://doi.org/10.1038/s41467-024-45669-2) describe Bowtie2 hg38, MAPQ >10, MACS3, score and redundant-region filters. CT27 overlaps both discovery and GSE208361, which that paper links via TFAP2C reuse from GSE208539. Check acetylation peak identity against the previous ChIP resource. Distinct accessions cannot prove distinct material. Human substitutions are technical sensitivity only.
- Eligibility requires correct species or line, untreated stem label, all three marks in compatible coordinates, valid intervals on all 22 human or 19 mouse autosomes and >=1000 distinct autosomal intervals per mark. Inspect missing, malformed, nonautosomal and duplicate records. Fail the affected branch if canonical rows are invalid or an autosome is absent. Accept tabular human peak columns 1–3 as BED-like chromosome, start, end using the same zero-based half-open convention as the earlier CT27 peak file. The deposit does not explicitly attest the origin of its text coordinates. Add a sensitivity using start minus one for the three human tracks together, holding end fixed, to bracket one-based closed source coordinates.

## Prespecified comparisons

Reconstruct the original three-mark endpoint and validate all eligible site calls against archived labels. Hold the original 50 kb gene frame, expression, original nonrepeat background indicators, opportunity bins, midpoint assignments and 2–5 kb matched controls fixed. Use every eligible fragment (distance strictly below 50,000 bp) and point. Midpoint = floor((start+end-1)/2). A positive point overlaps H3K27ac AND H3K4me1 AND NOT H3K4me3. Collapse by any positive per gene. Assay absence is a missing peak call, not a proof of inactivity. Do not select only common positives, alter matching or recompute adjustment covariates after substitution.

Test discovery, B6 mouse only, CT27 ChIP only and both, with human coordinate sensitivity for both relevant variants. For each frame, compute R per 1,000 pairs = 1000*(observed joint - sum_stratum(H*M/N))/N_total. On the matched frame reuse its matched opportunity bins, and report both arms, D = R_ERV - R_control, and within-frame differences from discovery. Positive D means more residual joint positives at ERV positions. Assess stability without significance selection or a claim that the contrast has zero expectation under a common regional effect.

Use 10,000 paired component bootstrap draws, seed 20261216. Define components on the full regional frame by joining pairs with TSS separation <100 kb on the same chromosome in either species, with transitive closure. Draw all regional components with replacement and restrict their weights to matched records. This shares the same draws across frames, scenarios and both arms, preserving links through any unmatched pairs. Refit conditional margins on each draw, report paired percentile 2.5/97.5 bounds and changes. Record losses and gains at site and gene level. Use no raw sequence data. No targeted independent two-species validation is claimed.
"""
if __name__=="__main__":
    files=[here/"processed_sources.json",base/"validation.py",here/"freeze.py"]
    files+=[base/"audit"/"analysis"/(name+".tsv") for name in ("opportunities","h_matches","m_matches","h_distal_erv","m_distal_erv")]
    for sp in "hm":
        files.extend(base/"cache"/(sp+suffix) for suffix in marks+["sizes"])
        files.extend(here/(sp+m+".gz") for m in marks)
    files.append(base/"cache"/"h_external")
    files+=[src/n for n in ["PMC13736139.html","PMC10861538.html","GSE316712.txt","GSE212265.txt"]]
    files+=[src/("GSM"+str(i)+".txt") for i in [9458912,9458913,9458914,6522548,6522549,7596519,7596520,6522558,6522578,7036266,7036267,6043313,6043321]]
    files.append(here/"GSM9458915.txt")
    with open("PLAN.md","x",encoding="utf-8") as f: f.write(plan)
    files.append(here/"PLAN.md")
    manifest={str(p.relative_to(base)):sha(p) for p in files}
    with open("freeze.json","x",encoding="utf-8") as f:
        json.dump(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),hashes=manifest),f,indent=2)
    print("Freeze",sha(here/"freeze.json"))

