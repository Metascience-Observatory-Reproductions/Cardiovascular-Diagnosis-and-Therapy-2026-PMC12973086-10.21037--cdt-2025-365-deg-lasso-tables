"""Consistency checks on the supplementary tables of Yang et al. 2026 that need no generator.

Inputs: table_S1.csv, table_S2.csv, table_S3.csv, table_S4.csv (transcribed from the
supplementary PDF cdt-16-01-3-supplementary.pdf, pages 3-6).
"""

import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def read(name):
    return list(csv.DictReader(open(HERE / name, encoding="utf-8")))


s1, s2, s3, s4 = (read(f"table_S{k}.csv") for k in (1, 2, 3, 4))
COEF = "Coefficient (logλ =−2.2)"

# 1. LASSO zeros ---------------------------------------------------------------------------
print("1. Table S4: coefficients of genes not selected by LASSO")
sel = [(r["Gene symbol"], float(r[COEF])) for r in s4 if r["Selected in final model"] == "Yes"]
nos = [(r["Gene symbol"], float(r[COEF])) for r in s4 if r["Selected in final model"] == "No"]
print(f"   genes marked Yes: {len(sel)}; marked No: {len(nos)}")
print(f"   No-genes with a coefficient of exactly 0: {sum(c == 0 for _, c in nos)} of {len(nos)}")
min_sel = min(abs(c) for _, c in sel)
bigger = [(g, c) for g, c in nos if abs(c) >= min_sel]
print(f"   smallest |coefficient| among selected genes: {min_sel} ({[g for g, c in sel if abs(c) == min_sel][0]})")
print(f"   No-genes with |coefficient| >= that: {len(bigger)}: {bigger}")
nc = np.array([c for _, c in nos])
print(f"   No-gene coefficients: mean {nc.mean():.4f}, SD {nc.std(ddof=1):.4f}, "
      f"min {nc.min()}, max {nc.max()}")

# 2. Row order and Regulation of Table S3 ----------------------------------------------------
print("\n2. Table S3 row order and the Regulation column")
gen_order = ["ARG2", "SMU1", "VASH1", "PI3", "S100A6"] + [r["Gene symbol"] for r in s4
                                                         if r["Selected in final model"] == "No"]
fc3 = {r["Gene symbol"]: float(r["Log2FC (AAA vs. Control)"]) for r in s3}
reg3 = {r["Gene symbol"]: r["Regulation"] for r in s3}
sign_ok = sum((fc3[g] > 0) == (reg3[g] == "Up") for g in gen_order)
print(f"   Regulation is 'Up' exactly when Log2FC > 0: {sign_ok} of {len(gen_order)} genes")
expected = [g for g in gen_order if reg3[g] == "Down"] + [g for g in gen_order if reg3[g] == "Up"]
printed = [r["Gene symbol"] for r in s3]
print(f"   Table S3 rows = the 'Down' genes, then the 'Up' genes, each in the order")
print(f"   ARG2, SMU1, VASH1, PI3, S100A6, then Table S4 rows 6-59: {printed == expected}")
print(f"   Table S3 has {sum(r['Regulation'] == 'Down' for r in s3)} 'Down' rows and "
      f"{sum(r['Regulation'] == 'Up' for r in s3)} 'Up' rows")
print(f"   Table S4 rows 1-5 list the model genes as {', '.join(r['Gene symbol'] for r in s4[:5])}")

# 3. Table S3 gene list against Table S2 -----------------------------------------------------
print("\n3. Table S3 ('intersecting macrophage-related genes (Table S2) with bulk RNA-seq DEGs')")
s2_genes = {r["Gene symbol"] for r in s2}
s3_genes = [r["Gene symbol"] for r in s3]
missing = [g for g in s3_genes if g not in s2_genes]
print(f"   Table S2 lists {len(s2)} genes ({len(s2_genes)} distinct)")
print(f"   Table S3 genes not in Table S2: {len(missing)} of {len(s3_genes)}: {', '.join(missing)}")
print(f"   (CXCL8 appears in Table S2 under its alias IL8: {'IL8' in s2_genes})")
print(f"   Table S4 lists the same {len(s4)} genes as Table S3: "
      f"{set(r['Gene symbol'] for r in s4) == set(s3_genes)}")

# 4. Direction in the main text against Table S3 ---------------------------------------------
print("\n4. Regulation in Table S3 against the Results text")
reg = {r["Gene symbol"]: r["Regulation"] for r in s3}
for g, said in [("TREM2", "Up"), ("S100A8", "Up"), ("SMU1", "Up"),
                ("CALB1", "Down"), ("GLRX", "Down"), ("CCL18", "Down"), ("PLTP", "Down"), ("BMP2", "Down")]:
    flag = "same" if reg[g] == said else "DIFFERENT"
    print(f"   {g:7s} text: {'upregulated' if said == 'Up' else 'downregulated':14s} Table S3: {reg[g]:5s} {flag}")

# 5. P values and FDR-adjusted P values ------------------------------------------------------
print("\n5. P values and adjusted P values in Tables S1 and S3")
print("   (Benjamini-Hochberg adjusted P values never decrease as the P value increases within")
print("   one family of tests: one cluster in Table S1, the one bulk comparison in Table S3)")


def order_violations(rows):
    p = [float(r["P value"]) for r in rows]
    q = [float(r["Adj. P value (FDR)"]) for r in rows]
    n = len(p)
    bad = sum(1 for i in range(n) for j in range(n) if p[i] < p[j] and q[i] > q[j])
    ties = sum(1 for i in range(n) for j in range(i + 1, n) if p[i] == p[j] and q[i] != q[j])
    return bad, ties


for name, rows in (("Table S1", s1), ("Table S3", s3)):
    p = np.array([float(r["P value"]) for r in rows])
    q = np.array([float(r["Adj. P value (FDR)"]) for r in rows])
    ratio = q / p
    print(f"   {name}: {len(p)} rows; P from {p.min():g} to {p.max():g}; "
          f"adjusted/P from {ratio.min():.3f} to {ratio.max():.3f}")
    if name == "Table S1":
        fams = {}
        for r in rows:
            fams.setdefault(r["Cluster"], []).append(r)
        res = [order_violations(v) for v in fams.values()]
        n_bad = sum(1 for b, _ in res if b)
        print(f"      within-cluster pairs with smaller P but larger adjusted P: {sum(b for b, _ in res)}, "
              f"in {n_bad} of {len(fams)} clusters")
    else:
        bad, ties = order_violations(rows)
        print(f"      pairs with smaller P but larger adjusted P: {bad}; "
              f"pairs with equal P but different adjusted P: {ties}")

# 6. Number of clusters ----------------------------------------------------------------------
print("\n6. Clusters in Table S1")
clusters = sorted({r["Cluster"] for r in s1}, key=lambda c: int(c.rsplit("_", 1)[1]))
print(f"   {len(clusters)} clusters ({clusters[0]} to {clusters[-1]}), "
      f"{len(s1)} rows, {len(s1) // len(clusters)} genes per cluster")
