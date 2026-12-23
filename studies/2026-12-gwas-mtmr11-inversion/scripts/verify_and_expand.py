import json
import re
import pandas as pd
import numpy as np
from collections import defaultdict

PATH = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/gwas/gwas-catalog-download-associations-alt-full.tsv"
cols = [
    "PUBMEDID", "FIRST AUTHOR", "DATE", "STUDY", "DISEASE/TRAIT",
    "CHR_ID", "CHR_POS", "MAPPED_GENE", "UPSTREAM_GENE_DISTANCE", "DOWNSTREAM_GENE_DISTANCE",
    "STRONGEST SNP-RISK ALLELE", "SNPS", "CONTEXT", "INTERGENIC",
    "RISK ALLELE FREQUENCY", "P-VALUE", "PVALUE_MLOG",
    "OR or BETA", "95% CI (TEXT)", "MAPPED_TRAIT", "STUDY ACCESSION"
]
df = pd.read_csv(PATH, sep="\t", usecols=cols, low_memory=False)
df["PVALUE_MLOG"] = pd.to_numeric(df["PVALUE_MLOG"], errors="coerce")
df["CHR_POS_NUM"] = pd.to_numeric(df["CHR_POS"], errors="coerce")
df12 = df[df["PVALUE_MLOG"] >= 12.0].copy()

# 1. Audit Hashimoto / Graves / Hypothyroidism / T1D vs Skin Cancer / BCC / SCC / Melanoma at the 5 loci
print("="*80)
print("AUDIT 1: AUTOIMMUNE THYROID / T1D vs SKIN CANCER / BCC AT 5 IMMUNE LOCI")
print("="*80)
target_snps = ["rs72928038", "rs3087243", "rs2476601", "rs6679677", "rs10424978", "rs10425559", "rs706778", "rs706779", "rs4409785"]
target_traits = [
    "Hashimoto thyroiditis", "Graves disease", "hypothyroidism", "type 1 diabetes mellitus",
    "skin cancer", "basal cell carcinoma", "squamous cell carcinoma", "cutaneous melanoma", "keratinocyte carcinoma"
]
sub1 = df12[df12["SNPS"].isin(target_snps) & df12["MAPPED_TRAIT"].isin(target_traits)].sort_values(["SNPS", "MAPPED_TRAIT", "PVALUE_MLOG"], ascending=[True, True, False])
for (snp, tr), grp in sub1.groupby(["SNPS", "MAPPED_TRAIT"]):
    r = grp.iloc[0]
    print(f"{snp:11s} | {r['MAPPED_GENE']:22s} | {tr:24s} | {r['STRONGEST SNP-RISK ALLELE']:14s} | RAF={str(r['RISK ALLELE FREQUENCY']):6s} | eff={str(r['OR or BETA']):7s} | CI={str(r['95% CI (TEXT)']):30s} | p=1e-{r['PVALUE_MLOG']:5.1f} | PMID={r['PUBMEDID']}")

# 2. Check ALL surprising pure disease pairs from disease_pairs_deep.json (filtering out thyroid/liver/metabolic/skin-vitiligo/stroke-AF)
print("\n" + "="*80)
print("AUDIT 2: SURPRISING PURE DISEASE-DISEASE PAIRS (NON-OBVIOUS DOMAINS)")
print("="*80)
with open("/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/gwas/disease_pairs_deep.json") as f:
    ddeep = json.load(f)

# Load all 241 pairs by re-filtering? No, top 60 are in top_pairs. Let's inspect which of top 60 are non-obvious!
obvious_kw = ["hypothyroidism", "thyroid", "steatotic", "keratosis", "cardioembolic", "vitiligo", "hyperlipidemia", "hypercholesterolemia", "biliary", "cirrhosis", "diabetic", "gestational", "morbid obesity", "gout"]
for r in ddeep["top_pairs"]:
    s = (r["t1"] + " " + r["t2"]).lower()
    if any(k in s for k in obvious_kw):
        continue
    print(f"[{r['d1']} <-> {r['d2']}] {r['t1']} ({r['n1']}) <-> {r['t2']} ({r['n2']}) | k={r['shared_loci']}, p={r['hypergeom_p']:.2e} | dir={r['n_c']}C/{r['n_a']}A | spmid={r['shared_pmids']} | genes={list(r['loc_genes'].values())[:6]}")

# 3. Audit exact SNP colocalization in 6:164Mb, 12:83-84Mb, X:110Mb, and X:8Mb
print("\n" + "="*80)
print("AUDIT 3: SPATIAL STRUCTURE OF DEEP GENE DESERTS & CHRX HUBS")
print("="*80)
for label, ch, pmin, pmax in [
    ("6:164Mb (RN7SL366P-C6orf118)", "6", 163_500_000, 165_500_000),
    ("12:83-84Mb (RPL6P25-SLC6A15)", "12", 82_800_000, 84_900_000),
    ("X:110Mb (CRIPTO3-M6PRP1 / TMEM164)", "X", 109_500_000, 111_000_000),
    ("11:95Mb (rs4409785 desert)", "11", 95_000_000, 96_000_000),
]:
    sub = df12[(df12["CHR_ID"] == ch) & (df12["CHR_POS_NUM"] >= pmin) & (df12["CHR_POS_NUM"] <= pmax) & (~df12["MAPPED_TRAIT"].str.contains(",", na=False))]
    # Group by MAPPED_TRAIT, get top SNP and position
    print(f"\n--- {label} (total p<=1e-12 rows: {len(sub)}, unique traits: {sub['MAPPED_TRAIT'].nunique()}) ---")
    top_t = sub.sort_values("PVALUE_MLOG", ascending=False).drop_duplicates("MAPPED_TRAIT").head(20)
    for row in top_t.itertuples(index=False):
        print(f"  pos={int(row.CHR_POS_NUM):10,d} | {row.SNPS:13s} | p=1e-{row.PVALUE_MLOG:5.1f} | {str(row._10):14s} | {str(row._17):7s} {str(row._18):25s} | {row.MAPPED_TRAIT}")

# 4. Audit MTMR11 rs11205303 and SOS2 rs72681869 exact rows for key clinical traits
print("\n" + "="*80)
print("AUDIT 4: EXACT ROWS FOR MTMR11 (rs11205303) & SOS2 (rs72681869)")
print("="*80)
for snp, traits in [
    ("rs11205303", ["body height", "aortic stenosis", "carpal tunnel syndrome", "spinal stenosis", "mammographic density measurement", "cerebral cortex area attribute", "pulmonary artery root diameter", "body fat distribution"]),
    ("rs72681869", ["aspartate aminotransferase measurement", "glomerular filtration rate", "sex hormone-binding globulin measurement", "serum creatinine amount", "essential hypertension", "chronic kidney disease", "kidney failure", "urate measurement", "HbA1c measurement", "brain attribute", "testosterone measurement", "bilirubin measurement"])
]:
    print(f"\n--- {snp} ---")
    sub = df12[(df12["SNPS"] == snp) & (df12["MAPPED_TRAIT"].isin(traits))].sort_values(["MAPPED_TRAIT", "PVALUE_MLOG"], ascending=[True, False]).drop_duplicates("MAPPED_TRAIT")
    for row in sub.itertuples(index=False):
        print(f"  {row.MAPPED_TRAIT:42s} | {str(row._10):14s} | RAF={str(row._14):6s} | eff={str(row._17):7s} | CI={str(row._18):30s} | p=1e-{row.PVALUE_MLOG:5.1f} | PMID={row.PUBMEDID}")
