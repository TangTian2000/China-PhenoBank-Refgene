# Code for statistics and plotting
# Summarize ClinVar annotation results by MAF
import re
import sys
import math
import pandas as pd
IN  = sys.argv[1] if len(sys.argv) > 1 else "Clin_2snp_withMAF_nosix.txt"
OUT = sys.argv[2] if len(sys.argv) > 2 else None
MAF_COL = "MAF" 
CLN_COL = "CLNSIG"
P_TOKENS  = {"Pathogenic", "Pathogenic,_low_penetrance"}
LP_TOKENS = {"Likely_pathogenic", "Likely_pathogenic,_low_penetrance"}
def split_tokens(v):
    v = str(v).strip()
    if not v:
        return []
    return [t.strip() for t in re.split(r"[|/]", v) if t.strip()]
def classify_clnsig(v):
    tk = split_tokens(v)
    has_p  = any(t in P_TOKENS for t in tk)
    has_lp = any(t in LP_TOKENS for t in tk)
    if has_p and has_lp:
        return "P/LP"
    if has_p:
        return "P"
    if has_lp:
        return "LP"
    return "other"
def to_maf_bin(x):
    try:
        m = float(x)
    except (TypeError, ValueError):
        return "NA"
    if not math.isfinite(m):
        return "NA"
    if m < 0.005:
        return "<0.5%"
    if m <= 0.05:
        return "0.5%-5%"
    return ">5%"
df = pd.read_csv(IN, sep="\t", dtype=str, keep_default_na=False)
if CLN_COL not in df.columns:
    cand = [c for c in df.columns if "clin" in c.lower()]
    if not cand:
        sys.exit("ClinVar classification column not found. Actual header: " + "\t".join(df.columns))
    CLN_COL = cand[0]
    print(f"[info] ClinVar column automatically identified as: {CLN_COL}")

if MAF_COL not in df.columns:
    sys.exit("MAF column not found. Actual header: " + "\t".join(df.columns))

df["class"]   = df[CLN_COL].map(classify_clnsig)
df["maf_bin"] = df[MAF_COL].map(to_maf_bin)

# ---- Cross-tabulation ----
order = ["<0.5%", "0.5%-5%", ">5%"]
tab = pd.crosstab(df["maf_bin"], df["class"]).reindex(order, fill_value=0)
for c in ["P", "LP", "P/LP", "other"]:
    if c not in tab.columns:
        tab[c] = 0
tab = tab[["P", "LP", "P/LP", "other"]]

tab["P+LP"] = tab["P"] + tab["LP"] + tab["P/LP"]
tab["Total"] = tab[["P", "LP", "P/LP", "other"]].sum(axis=1)

print("\n==== MAF Bins × ClinVar Classification (Number of Variants) ====")
print(tab.to_string())

print("\n==== Summary ====")
print(f"Pathogenic (including P/LP combinations and low penetrance): {int(tab['P'].sum())}")
print(f"Likely Pathogenic (LP only)        : {int(tab['LP'].sum())}")
print(f"P/LP combinations (Pathogenic/Likely_pathogenic): {int(tab['P/LP'].sum())}")
print(f"P + LP total                       : {int(tab['P+LP'].sum())}")
print(f"Total number of variants (sum of all four categories): {int(tab['Total'].sum())}")

n_na = int((df["maf_bin"] == "NA").sum())
if n_na:
    print(f"\n[Note] Number of rows with MAF values that could not be converted to numeric: {n_na} (not included in the three bins above)")
print("\n==== CLNSIG Values in This File → Classification ====")
cnt = df.groupby([CLN_COL, "class"]).size().reset_index(name="n")
for v, c, n in cnt.sort_values(by=[CLN_COL]).itertuples(index=False):
    print(f"  {v:65s} -> {c:6s}  n={n}")

sus = df.loc[(df["class"] == "other")
             & df[CLN_COL].str.contains("athogenic", case=False, na=False), CLN_COL]
if len(sus):
    print("\n[Warning] The following values were classified as other but contain 'pathogenic'. Check delimiters or capitalization:")
    for v, n in sus.value_counts().items():
        print(f"  n={n:<6d} {v}")
if OUT:
    tab.to_csv(OUT, sep="\t")
print(f"\nCross-tabulation saved: {OUT}")
