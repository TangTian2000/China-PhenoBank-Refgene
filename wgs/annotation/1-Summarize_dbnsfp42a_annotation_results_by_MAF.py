# Summarize dbnsfp42a annotation results by MAF
import os
import math
import sys
import pandas as pd
import numpy as np
IN  = sys.argv[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else None

df = pd.read_csv(IN, sep="\t", dtype=str, keep_default_na=False)
print(f"[info] Rows read: {len(df)}, columns: {len(df.columns)}")

MAF_COL = "MAF"
if MAF_COL not in df.columns:
    cand = [c for c in df.columns if c.upper() == "MAF"]
    if not cand:
        sys.exit("MAF column not found. Actual header: " + "\t".join(df.columns))
    MAF_COL = cand[0]
print(f"[info] MAF column: {MAF_COL}")

SIFT_COL = next((c for c in df.columns if c.startswith("SIFT_") and c.endswith("_pred")), None)
DIV_COL  = next((c for c in df.columns if c == "Polyphen2_HDIV_pred"), None)
VAR_COL  = next((c for c in df.columns if c == "Polyphen2_HVAR_pred"), None)
MT_COL   = next((c for c in df.columns if c.startswith("MutationTaster_") and c.endswith("_pred")), None)

print("\n==== Column Identification Results ====")
print(f"SIFT column:             {SIFT_COL}")
print(f"Polyphen2_HDIV column:   {DIV_COL}")
print(f"Polyphen2_HVAR column:   {VAR_COL}")
print(f"MutationTaster column:   {MT_COL}")

# ========== MAF binning ==========
def to_maf_bin(x):
    try:
        m = float(x)
    except (TypeError, ValueError):
        return "NA"
    if not math.isfinite(m) or m < 0 or m > 1:
        return "NA"
    if m < 0.005:  return "<0.5%"
    if m <= 0.05:  return "0.5%-5%"
    return ">5%"

df["maf_bin"] = df[MAF_COL].map(to_maf_bin)

# ========== Damaging 0/1 flag for each tool ==========
def has_token(series, token):
    return (series.fillna("")
            .str.split(r"[;,|]")
            .apply(lambda toks: token in toks))

flags = {}

def add_flag(label, bool_series):
    flags[label] = bool_series.astype(int)
    if int(flags[label].sum()) == 0:
        print(f"[Warning] {label}: No damaging predictions in the entire table. Check whether this column is empty or contains only '.' placeholders")

if SIFT_COL:
    add_flag("SIFT deleterious (D)", has_token(df[SIFT_COL], "D"))

if DIV_COL or VAR_COL:
    polyphen_d = pd.Series(False, index=df.index)
    polyphen_p = pd.Series(False, index=df.index)
    if DIV_COL:
        polyphen_d |= has_token(df[DIV_COL], "D")
        polyphen_p |= has_token(df[DIV_COL], "P")
    if VAR_COL:
        polyphen_d |= has_token(df[VAR_COL], "D")
        polyphen_p |= has_token(df[VAR_COL], "P")
    add_flag("Polyphen2 prob dam (D)", polyphen_d)
    add_flag("Polyphen2 poss dam (P+)", polyphen_d | polyphen_p)

if MT_COL:
    add_flag("MutationTaster disease (D/A)",
             has_token(df[MT_COL], "D") | has_token(df[MT_COL], "A"))

if not flags:
    sys.exit("No dbNSFP prediction columns detected. Check the header")

flags["Consensus any damaging"] = (sum(flags.values()) > 0).astype(int)

order = ["<0.5%", "0.5%-5%", ">5%", "NA"]
tab_parts = []

for label, is_dam in flags.items():
    s = is_dam.groupby(df["maf_bin"]).sum().rename(label)
    tab_parts.append(s)

tab = pd.concat(tab_parts, axis=1).reindex(order, fill_value=0).fillna(0)
tab["Total rows"] = df["maf_bin"].value_counts().reindex(order, fill_value=0)
tab = tab.astype(int)

print("\n==== dbNSFP Damaging Functional Predictions × MAF Bins ====")
print(tab.to_string())

print("\n==== Damaging Proportion (Within Each MAF Bin) ====\n")
pct = tab.copy()
den = pct["Total rows"].astype(float).replace(0, np.nan)

for c in flags:
    vals = (pct[c] / den * 100).round(1)
    pct[c] = vals.apply(lambda x: f"{x:.1f}%" if pd.notna(x) else "NA")

print(pct.to_string())

if OUT:
    tab.to_csv(OUT, sep="\t", index_label="maf_bin")
    print(f"\nRaw counts saved: {OUT}")

    base, _ext = os.path.splitext(OUT)
    pct_path = base + "_pct.tsv"
    pct.reset_index().to_csv(pct_path, sep="\t", index=False)
