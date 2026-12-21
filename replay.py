"""Regenerate supplementary Tables S3, S4 and S1 of Yang et al. 2026 (Cardiovasc Diagn Ther
16(1): 3) with NumPy's legacy generator and compare every numeric cell with the published tables.

One program, one seed, draws in this order:
  np.random.seed(42)
  Table S3  log2FC    = normal(0, 2, 59)                 -> printed to 2 decimals
            P value   = uniform(0.000001, 0.005, 59)       -> 5 decimals
            adj. P    = P value * uniform(1, 2, 59)       -> 5 decimals
  Table S4  coefficient = normal(0, 0.1, 59)             -> 3 decimals
  Table S1  95 rows, each: log2FC = normal(1.5, 0.5), P = uniform(0.000001, 0.005),
            adj. P = round(P, 5) * uniform(1, 2)
The 59 genes are drawn in this order: ARG2, SMU1, VASH1, PI3, S100A6, then Table S4 rows 6-59.
The log2FC and coefficient of those first five genes (the "model genes") are not reproduced;
they are listed in compare.csv but not claimed.

Writes compare.csv and exits non-zero unless every claimed cell equals the generated value
rounded to the printed number of decimals.
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
COEF = "Coefficient (logλ =−2.2)"
FC3 = "Log2FC (AAA vs. Control)"


def read(name):
    return list(csv.DictReader(open(HERE / name, encoding="utf-8")))


s1, s3, s4 = read("table_S1.csv"), read("table_S3.csv"), read("table_S4.csv")
MODEL_GENES = ["ARG2", "SMU1", "VASH1", "PI3", "S100A6"]
GENES = MODEL_GENES + [r["Gene symbol"] for r in s4 if r["Selected in final model"] == "No"]
assert len(GENES) == 59 and len(set(GENES)) == 59

# --- generate (one stream) ---------------------------------------------------------------
np.random.seed(42)
log2fc = np.random.normal(0, 2, 59)                  # Table S3 Log2FC
p_value = np.random.uniform(0.000001, 0.005, 59)     # Table S3 P value
factor3 = np.random.uniform(1, 2, 59)                # Table S3 adj. P = P value * factor
coefficient = np.random.normal(0, 0.1, 59)           # Table S4 coefficient
s1_fc, s1_p, s1_factor = [], [], []
for row in range(95):                                # Table S1, row by row
    s1_fc.append(np.random.normal(1.5, 0.5))
    s1_p.append(np.random.uniform(0.000001, 0.005))
    s1_factor.append(np.random.uniform(1, 2))
p_adj = p_value * factor3                            # unrounded P value
s1_padj = [round(p, 5) * f for p, f in zip(s1_p, s1_factor)]   # P value rounded to 5 decimals

# --- compare ---------------------------------------------------------------------------------
out = []
tally = {}


def add(table, row, label, column, published, generated, decimals, claimed, note=""):
    pub = float(published)
    d = pub - generated
    out.append({"table": table, "row": row, "label": label, "column": column, "note": note,
                "published": published, "generated": repr(float(generated)),
                "diff": "0" if d == 0 else f"{d:.2e}"})
    if claimed:
        k = tally.setdefault((table, column), [0, 0])
        k[1] += 1
        if round(float(generated), decimals) == pub:
            k[0] += 1
        else:
            print(f"MISMATCH {table} row {row} {label} {column}: published {published}, "
                  f"generated {generated!r}")


index = {g: i for i, g in enumerate(GENES)}
for r in s3:
    i = index[r["Gene symbol"]]
    model = i < 5
    add("S3", r["Row"], r["Gene symbol"], FC3, r[FC3], log2fc[i], 2, not model,
        "model gene: not reproduced" if model else "")
    add("S3", r["Row"], r["Gene symbol"], "P value", r["P value"], p_value[i], 5, True)
    add("S3", r["Row"], r["Gene symbol"], "Adj. P value (FDR)", r["Adj. P value (FDR)"], p_adj[i], 5, True)
for r in s4:
    i = index[r["Gene symbol"]]
    model = i < 5
    add("S4", r["Row"], r["Gene symbol"], COEF, r[COEF], coefficient[i], 3, not model,
        "model gene: not reproduced" if model else "")
for k, r in enumerate(s1):
    label = f"{r['Cluster']} {r['Top DEG']}"
    add("S1", r["Row"], label, "Log2FC", r["Log2FC"], s1_fc[k], 2, True)
    add("S1", r["Row"], label, "P value", r["P value"], s1_p[k], 5, True)
    add("S1", r["Row"], label, "Adj. P value (FDR)", r["Adj. P value (FDR)"], s1_padj[k], 5, True)

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

ok = n = 0
for (table, column), (k_ok, k_n) in tally.items():
    print(f"Table {table}, {column}: {k_ok} of {k_n} cells reproduced")
    ok += k_ok
    n += k_n
print("Not claimed: Table S3 Log2FC and Table S4 coefficient of the 5 model genes "
      "(ARG2, SMU1, VASH1, PI3, S100A6)")

# The other choice for the adjusted P value (rounded / unrounded P value) reproduces fewer cells
alt3 = sum(round(round(p_value[index[r["Gene symbol"]]], 5) * factor3[index[r["Gene symbol"]]], 5)
           == float(r["Adj. P value (FDR)"]) for r in s3)
alt1 = sum(round(p * f, 5) == float(r["Adj. P value (FDR)"]) for p, f, r in zip(s1_p, s1_factor, s1))
print(f"Other choice: Table S3 adj. P from the rounded P value: {alt3} of 59; "
      f"Table S1 adj. P from the unrounded P value: {alt1} of 95")

# A stream of normal draws only gives the same 54 Table S4 values at positions 156-209
only_normals = np.random.RandomState(42).standard_normal(210)
same = sum(round(0.1 * only_normals[156 + k], 3) == round(coefficient[5 + k], 3) for k in range(54))
print(f"Normal-only stream (seed 42), draws 156-209 = the 54 generated coefficients: {same} of 54")
print(f"\n{ok} of {n} cells reproduced.")
sys.exit(0 if ok == n else 1)
