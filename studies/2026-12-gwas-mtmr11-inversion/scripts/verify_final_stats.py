import json
import pandas as pd
import numpy as np
from scipy.stats import hypergeom, binomtest

PATH = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/gwas/gwas-catalog-download-associations-alt-full.tsv"
cols = [
    "PUBMEDID", "FIRST AUTHOR", "DATE", "DISEASE/TRAIT", "CHR_ID", "CHR_POS",
    "MAPPED_GENE", "STRONGEST SNP-RISK ALLELE", "SNPS", "CONTEXT", "INTERGENIC",
    "RISK ALLELE FREQUENCY", "P-VALUE", "PVALUE_MLOG", "OR or BETA", "95% CI (TEXT)",
    "MAPPED_TRAIT", "STUDY ACCESSION"
]
df = pd.read_csv(PATH, sep="\t", usecols=cols, low_memory=False)
df["PVALUE_MLOG"] = pd.to_numeric(df["PVALUE_MLOG"], errors="coerce")
df["CHR_POS_NUM"] = pd.to_numeric(df["CHR_POS"], errors="coerce")
df["OR_BETA_NUM"] = pd.to_numeric(df["OR or BETA"], errors="coerce")

is_mhc = (df["CHR_ID"] == "6") & (df["CHR_POS_NUM"] >= 24_000_000) & (df["CHR_POS_NUM"] <= 36_000_000)
df12 = df[(df["PVALUE_MLOG"] >= 12.0) & (~is_mhc) & (df["CHR_POS_NUM"].notna())].copy()
df12["LOCUS_1MB"] = df12["CHR_ID"].astype(str) + ":" + (df12["CHR_POS_NUM"] // 1_000_000).astype(int).astype(str) + "Mb"

# Strict direction parser: ONLY assign direction if OR_BETA_NUM is NOT NA!
def parse_strict_dir(row):
    s = str(row["STRONGEST SNP-RISK ALLELE"])
    if "-" not in s:
        return None, 0
    al = s.rsplit("-", 1)[1].strip().upper()
    if al not in {"A", "C", "G", "T"}:
        return None, 0
    val = row["OR_BETA_NUM"]
    if pd.isna(val):
        return al, 0  # DO NOT GUESS DIRECTION WHEN EFFECT SIZE IS MISSING
    ci_l = str(row["95% CI (TEXT)"]).lower() if pd.notna(row["95% CI (TEXT)"]) else ""
    if "decrease" in ci_l:
        return al, -1
    elif "increase" in ci_l:
        return al, 1
    else:
        # Odds ratio
        if val > 1.0:
            return al, 1
        elif 0 < val < 1.0:
            return al, -1
        return al, 0

parsed = [parse_strict_dir(r) for _, r in df12[df12["MAPPED_TRAIT"].isin([
    "Hashimoto thyroiditis", "Graves disease", "hypothyroidism", "type 1 diabetes mellitus",
    "skin cancer", "basal cell carcinoma", "squamous cell carcinoma", "cutaneous melanoma", "keratinocyte carcinoma"
])].iterrows()]

sub = df12[df12["MAPPED_TRAIT"].isin([
    "Hashimoto thyroiditis", "Graves disease", "hypothyroidism", "type 1 diabetes mellitus",
    "skin cancer", "basal cell carcinoma", "squamous cell carcinoma", "cutaneous melanoma", "keratinocyte carcinoma"
])].copy()
sub["ALLELE"] = [p[0] for p in parsed]
sub["DIR"] = [p[1] for p in parsed]
sub_valid = sub[sub["DIR"] != 0].copy()

# Check exact shared non-MHC SNPs between autoimmune thyroid/T1D and skin cancers (with non-null effect sizes!)
auto_traits = ["Hashimoto thyroiditis", "Graves disease", "hypothyroidism", "type 1 diabetes mellitus"]
skin_traits = ["skin cancer", "basal cell carcinoma", "squamous cell carcinoma", "cutaneous melanoma", "keratinocyte carcinoma"]

print("=== STRICT NON-NULL EFFECT-SIZE AUDIT: AUTOIMMUNE THYROID/T1D vs SKIN CANCERS ===")
for at in auto_traits:
    for st in skin_traits:
        a_df = sub_valid[sub_valid["MAPPED_TRAIT"] == at].sort_values("PVALUE_MLOG", ascending=False).drop_duplicates("SNPS")
        s_df = sub_valid[sub_valid["MAPPED_TRAIT"] == st].sort_values("PVALUE_MLOG", ascending=False).drop_duplicates("SNPS")
        merged = a_df.merge(s_df, on="SNPS", suffixes=("_auto", "_skin"))
        if len(merged) < 3:
            continue
        # Deduplicate by 1Mb locus
        merged["min_p"] = np.minimum(merged["PVALUE_MLOG_auto"], merged["PVALUE_MLOG_skin"])
        merged = merged.sort_values("min_p", ascending=False).drop_duplicates("LOCUS_1MB_auto")
        if len(merged) < 3:
            continue
        antag, conc = 0, 0
        details = []
        for _, r in merged.iterrows():
            al1, d1 = r["ALLELE_auto"], r["DIR_auto"]
            al2, d2 = r["ALLELE_skin"], r["DIR_skin"]
            if al1 == al2:
                rel = "CONC" if d1 == d2 else "ANTAG"
            else:
                rel = "ANTAG" if d1 == d2 else "CONC"
            if rel == "ANTAG": antag += 1
            else: conc += 1
            details.append(f"{r['LOCUS_1MB_auto']} {r['SNPS']}({r['MAPPED_GENE_auto']}) {rel} [p=1e-{r['PVALUE_MLOG_auto']:.1f}/1e-{r['PVALUE_MLOG_skin']:.1f}]")
        bp = binomtest(max(antag, conc), antag + conc, 0.5).pvalue
        print(f"{at:24s} <-> {st:22s} | {antag}A/{conc}C (binom p={bp:.4f})")
        for d in details:
            print("   ", d)

# Also check pooled autoimmune thyroid (Hashimoto OR Graves OR hypothyroidism) vs pooled skin cancer (skin cancer OR BCC OR SCC OR melanoma)
a_pool = sub_valid[sub_valid["MAPPED_TRAIT"].isin(["Hashimoto thyroiditis", "Graves disease", "hypothyroidism"])].sort_values("PVALUE_MLOG", ascending=False).drop_duplicates("SNPS")
s_pool = sub_valid[sub_valid["MAPPED_TRAIT"].isin(skin_traits)].sort_values("PVALUE_MLOG", ascending=False).drop_duplicates("SNPS")
mp = a_pool.merge(s_pool, on="SNPS", suffixes=("_auto", "_skin"))
mp["min_p"] = np.minimum(mp["PVALUE_MLOG_auto"], mp["PVALUE_MLOG_skin"])
mp = mp.sort_values("min_p", ascending=False).drop_duplicates("LOCUS_1MB_auto")
antag, conc = 0, 0
print(f"\n=== POOLED AUTOIMMUNE THYROID vs POOLED SKIN CANCER (non-MHC, p<=1e-12, exact SNP, non-null eff) ===")
for _, r in mp.iterrows():
    al1, d1 = r["ALLELE_auto"], r["DIR_auto"]
    al2, d2 = r["ALLELE_skin"], r["DIR_skin"]
    rel = ("CONC" if d1 == d2 else "ANTAG") if al1 == al2 else ("ANTAG" if d1 == d2 else "CONC")
    if rel == "ANTAG": antag += 1
    else: conc += 1
    print(f"  {r['LOCUS_1MB_auto']:9s} {r['SNPS']:12s} ({r['MAPPED_GENE_auto']:22s}) | {r['MAPPED_TRAIT_auto']:21s} ({al1}:{d1:+d}, p=1e-{r['PVALUE_MLOG_auto']:5.1f}) vs {r['MAPPED_TRAIT_skin']:20s} ({al2}:{d2:+d}, p=1e-{r['PVALUE_MLOG_skin']:5.1f}) -> {rel}")
bp_pool = binomtest(antag, antag + conc, 0.5).pvalue
print(f"TOTAL POOLED: {antag} ANTAG / {conc} CONC out of {antag+conc} independent non-MHC loci (binomial p = {bp_pool:.6f})")
