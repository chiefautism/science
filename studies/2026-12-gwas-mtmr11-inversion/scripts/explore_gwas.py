import pandas as pd
import numpy as np
from collections import Counter

PATH = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/gwas/gwas-catalog-download-associations-alt-full.tsv"

cols = [
    "PUBMEDID", "DATE", "DISEASE/TRAIT", "CHR_ID", "CHR_POS",
    "REPORTED GENE(S)", "MAPPED_GENE", "STRONGEST SNP-RISK ALLELE",
    "SNPS", "SNP_ID_CURRENT", "CONTEXT", "INTERGENIC",
    "RISK ALLELE FREQUENCY", "P-VALUE", "PVALUE_MLOG",
    "OR or BETA", "95% CI (TEXT)", "MAPPED_TRAIT", "MAPPED_TRAIT_URI",
    "STUDY ACCESSION"
]

df = pd.read_csv(PATH, sep="\t", usecols=cols, low_memory=False)
print(f"Total rows: {len(df):,}")
print(f"Unique studies: {df['STUDY ACCESSION'].nunique():,}")
print(f"Unique SNPs: {df['SNPS'].nunique():,}")
print(f"Unique MAPPED_TRAIT: {df['MAPPED_TRAIT'].nunique():,}")
print(f"Unique MAPPED_GENE: {df['MAPPED_GENE'].nunique():,}")

df["PVALUE_MLOG"] = pd.to_numeric(df["PVALUE_MLOG"], errors="coerce")
df["CHR_POS_NUM"] = pd.to_numeric(df["CHR_POS"], errors="coerce")

print(f"\nPVALUE_MLOG >= 7.3 (5e-8): {(df['PVALUE_MLOG'] >= 7.3).sum():,}")
print(f"PVALUE_MLOG >= 12 (1e-12): {(df['PVALUE_MLOG'] >= 12).sum():,}")
print(f"PVALUE_MLOG >= 20 (1e-20): {(df['PVALUE_MLOG'] >= 20).sum():,}")

# Check chromosome distribution
print("\nCHR_ID value counts (top 26):")
print(df["CHR_ID"].value_counts().head(26))

# Check 95% CI (TEXT) patterns for direction
ci = df["95% CI (TEXT)"].fillna("")
print("\nDirection patterns in 95% CI (TEXT):")
print("  contains 'increase':", ci.str.contains("increase", case=False).sum())
print("  contains 'decrease':", ci.str.contains("decrease", case=False).sum())
print("  neither (likely OR or NR):", (~ci.str.contains("increase|decrease", case=False)).sum())

# Sample rows with OR vs BETA
print("\nSample rows without increase/decrease (OR?):")
sub_or = df[~ci.str.contains("increase|decrease", case=False) & df["OR or BETA"].notna()]
print(sub_or[["DISEASE/TRAIT", "MAPPED_TRAIT", "STRONGEST SNP-RISK ALLELE", "OR or BETA", "95% CI (TEXT)"]].head(10).to_string())

print("\nSample rows with decrease:")
sub_dec = df[ci.str.contains("decrease", case=False)]
print(sub_dec[["DISEASE/TRAIT", "MAPPED_TRAIT", "STRONGEST SNP-RISK ALLELE", "OR or BETA", "95% CI (TEXT)"]].head(5).to_string())

# Check top 30 MAPPED_TRAIT at p < 1e-12
df12 = df[df["PVALUE_MLOG"] >= 12]
print("\nTop 30 MAPPED_TRAIT at p <= 1e-12:")
print(df12["MAPPED_TRAIT"].value_counts().head(30))
