# Reproducing data in "Comprehensive analysis for the role of macrophage-driven genes in abdominal aortic aneurysm" with a random number generator

**Summary**

- **511 numeric cells** in three supplementary tables are reproduced exactly by one short NumPy
  program seeded with `np.random.seed(42)`:
  - Table S3 (59 macrophage-related DEGs): log2 fold change, P value and FDR-adjusted P value;
  - Table S4: the LASSO coefficient of every gene marked "No";
  - Table S1 (95 single-cell cluster DEGs): log2 fold change, P value and adjusted P value.
- The recipe: log2FC = `normal(0, 2)` (Table S3) or `normal(1.5, 0.5)` (Table S1); P value =
  `uniform(0.000001, 0.005)`; adjusted P = P × `uniform(1, 2)`; coefficient = `normal(0, 0.1)`.
- The only numbers not reproduced are the log2FC and coefficient of the five model genes (ARG2,
  SMU1, VASH1, PI3, S100A6). Their P values and adjusted P values are reproduced.
- The paper presents the tables as results of its analyses of public datasets: DEGs from
  scRNA-seq and bulk RNA-seq, and LASSO coefficients from glmnet. No sentence says that any value
  was simulated.
- In Table S4, none of the 54 genes that LASSO did not select has a zero coefficient, although
  LASSO at a fixed λ sets every unselected gene's coefficient to exactly zero.

**Paper.** Yang L., Zhou Q., Zhao G., Chen S., Gou W., Hu Z. "Comprehensive analysis for the
role of macrophage-driven genes in abdominal aortic aneurysm." *Cardiovascular Diagnosis and
Therapy* 2026; 16(1): 3.
[doi:10.21037/cdt-2025-365](https://doi.org/10.21037/cdt-2025-365) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC12973086).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Open the article
   ([doi:10.21037/cdt-2025-365](https://doi.org/10.21037/cdt-2025-365), or
   [Europe PMC](https://europepmc.org/article/PMC/PMC12973086)) and download its supplementary
   file `cdt-16-01-3-supplementary.pdf`. The values are in three tables of that PDF:
   - page 3, "Table S1 Differentially expressed genes (DEGs) identified for each single-cell
     cluster": columns "Log2FC", "P value" and "Adj. P value (FDR)", all 95 rows;
   - page 5, "Table S3 Macrophage-related differentially expressed genes": columns "Log2FC (AAA vs.
     Control)", "P value" and "Adj. P value (FDR)", all 59 rows;
   - page 6, "Table S4 Five core diagnostic genes selected by LASSO regression and the full list
     of 59 macrophage-related DEGs": column "Coefficient (logλ =−2.2)", all 59 rows.

   `table_S1.csv`, `table_S3.csv` and `table_S4.csv` in this repository transcribe those tables
   (with the PDF's minus sign "−" written as "-"); `table_S2.csv` transcribes the gene list of
   Table S2 (page 4).
2. **Get the code.**

   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Cardiovascular-Diagnosis-and-Therapy-2026-PMC12973086-10.21037--cdt-2025-365-deg-lasso-tables.git
   cd Cardiovascular-Diagnosis-and-Therapy-2026-PMC12973086-10.21037--cdt-2025-365-deg-lasso-tables
   ```
3. **Install.** Python 3, then:

   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's legacy `RandomState` (`np.random.seed`), whose stream has not changed
   between NumPy versions.
4. **Run the replay.**

   ```
   python replay.py
   ```
   It prints:

   ```
   Table S3, P value: 59 of 59 cells reproduced
   Table S3, Adj. P value (FDR): 59 of 59 cells reproduced
   Table S3, Log2FC (AAA vs. Control): 54 of 54 cells reproduced
   Table S4, Coefficient (logλ =−2.2): 54 of 54 cells reproduced
   Table S1, Log2FC: 95 of 95 cells reproduced
   Table S1, P value: 95 of 95 cells reproduced
   Table S1, Adj. P value (FDR): 95 of 95 cells reproduced
   Not claimed: Table S3 Log2FC and Table S4 coefficient of the 5 model genes (ARG2, SMU1, VASH1, PI3, S100A6)
   Other choice: Table S3 adj. P from the rounded P value: 34 of 59; Table S1 adj. P from the unrounded P value: 65 of 95
   Normal-only stream (seed 42), draws 156-209 = the 54 generated coefficients: 54 of 54

   511 of 511 cells reproduced.
   ```
   Success is the last line `511 of 511 cells reproduced.` and exit status 0. It writes
   `compare.csv`: for every numeric cell of the three tables, the published value, the generated
   value and their difference (the ten model-gene cells are listed with the note "model gene: not
   reproduced").
5. **Check it by hand, without this repository's code.** In any Python session with NumPy:

   ```python
   import numpy as np
   np.random.seed(42)
   log2fc = np.random.normal(0, 2, 59)
   p_value = np.random.uniform(0.000001, 0.005, 59)
   print(np.round(log2fc[5:9], 2))
   print(np.round(p_value[:5], 5))
   ```
   Output:

   ```
   [-0.47  3.16  1.53 -0.94]
   [0.00166 0.00032 0.00156 0.00163 0.00365]
   ```
   In Table S3, the first line is the Log2FC of TREM2 (row 3, −0.47), S100A8 (row 38, 3.16), CALB1
   (row 39, 1.53) and GLRX (row 4, −0.94). The second line is the P value of ARG2 (row 1,
   0.00166), SMU1 (row 2, 0.00032), VASH1 (row 35, 0.00156), PI3 (row 36, 0.00163) and S100A6
   (row 37, 0.00365).

## Tables

The three tables are described as results of the paper's own analyses:

- **Table S1.** Footnote: "This table lists all DEGs for the 19 clusters obtained from scRNA-seq
  analysis, including gene symbols, average log2 fold change, adjusted P values, and
  cluster-specific enrichment information." The Results say: "A new supplementary table with DEGs
  for each cluster has been added (Table S1)."
- **Table S3.** Footnote: "This table presents the 59 genes obtained by intersecting
  macrophage-related genes (Table S2) with bulk RNA-seq DEGs, along with their expression changes
  and statistical metrics."
- **Table S4.** Footnote: "This table includes the five final model genes (ARG2, S100A6, VASH1,
  PI3, and SMU1), their LASSO coefficients, and the full panel of 59 macrophage-related DEGs
  included in the feature selection process." The Methods ("Construction and validation of the
  diagnostic model") say: "LASSO regression was performed using the glmnet package, and the
  optimal model was selected under the lambda.1se parameter." and "At the optimal penalty
  parameter (logλ =−2.2), five hub genes were retained in the final diagnostic model."

The Methods name the data: "Three AAA-related datasets were downloaded from the GEO database",
GSE166676 (scRNA-seq) and GSE47472 and GSE57691 (bulk). The Statistical analysis section says "All
statistical analyses were performed using R version 4.3.2." We found no statement in the article
or the supplement that any table value was simulated.

## Finding

```python
import numpy as np

np.random.seed(42)                       # one seed for all three tables

# The 59 "macrophage-related DEGs" in the order the draws are made:
# the five model genes first, then Table S4 rows 6-59
genes = [
    "ARG2", "SMU1", "VASH1", "PI3", "S100A6",
    "TREM2", "S100A8", "CALB1", "GLRX", "CCL18", "PLTP", "BMP2", "CXCL9", "CXCL10",
    "CXCL11", "IL1B", "TNF", "NLRP3", "CD68", "CD163", "CCL2", "CCL3", "CCL4",
    "CCL5", "CCL7", "CCL20", "CXCL2", "CXCL3", "CXCL5", "CXCL8", "MMP2", "MMP9",
    "MMP12", "MMP14", "VCAM1", "ICAM1", "ITGAM", "ITGB2", "HLA-DRA", "HLA-DRB1", "CD80",
    "CD86", "CD40", "STAT1", "STAT3", "IRF5", "IRF8", "NFkB1", "RELB", "JUNB",
    "FOS", "FOSB", "SOCS1", "SOCS3", "IL6", "IL10", "TGFB1", "CX3CR1", "CCR2",
]

# Table S3: Log2FC, P value and adjusted P value, one column at a time
log2fc = np.random.normal(0, 2, 59)
p_value = np.random.uniform(0.000001, 0.005, 59)
p_adj = p_value * np.random.uniform(1, 2, 59)

# Table S4: "Coefficient (logλ =−2.2)"
coefficient = np.random.normal(0, 0.1, 59)

# The five model genes: the published values, which are not generated
log2fc[:5] = [-1.52, -1.87, 2.15, 1.63, 1.95]             # ARG2, SMU1, VASH1, PI3, S100A6
coefficient[:5] = [-0.274, 0.382, 0.416, 0.298, -0.351]   # ARG2, SMU1, VASH1, PI3, S100A6

# Table S3 rows: the "Down" genes, then the "Up" genes, each in the order above
regulation = ["Up" if x > 0 else "Down" for x in log2fc]
for direction in ["Down", "Up"]:
    for i in range(59):
        if regulation[i] == direction:
            print("S3", genes[i], round(log2fc[i], 2), round(p_value[i], 5), round(p_adj[i], 5), direction)

# Table S4 rows: ARG2, S100A6, VASH1, PI3, SMU1 (marked "Yes"), then the other 54 ("No")
s4_rows = [0, 4, 2, 3, 1] + list(range(5, 59))
for i in s4_rows:
    print("S4", genes[i], round(coefficient[i], 3), "Yes" if i < 5 else "No")

# Table S1: 95 rows (19 clusters of 5 genes), three draws per row
for row in range(1, 96):
    log2fc_s1 = np.random.normal(1.5, 0.5)
    p_s1 = np.random.uniform(0.000001, 0.005)
    p_adj_s1 = round(p_s1, 5) * np.random.uniform(1, 2)
    print("S1 row", row, round(log2fc_s1, 2), round(p_s1, 5), round(p_adj_s1, 5))
```

The program prints every row of Tables S3, S4 and S1 as published, in the published order.

- **Table S3, 172 cells.** Log2FC is `normal(0, 2)` rounded to 2 decimals (54 of 59 genes; the
  five model genes differ). P value is `uniform(0.000001, 0.005)` and adjusted P value is the
  unrounded P value times `uniform(1, 2)`, both rounded to 5 decimals (59 of 59 each). The
  "Regulation" column is the sign of the log2FC. The rows are the "Down" genes followed by the
  "Up" genes, each group in the order of the draws (`checks.py`, item 2).
- **Table S4, 54 cells.** Each coefficient is `normal(0, 0.1)` rounded to 3 decimals. All 54
  genes marked "No" are reproduced, in table order.
- **Table S1, 285 cells.** The same stream continues one row at a time: log2FC =
  `normal(1.5, 0.5)` (2 decimals), P value = `uniform(0.000001, 0.005)`, and adjusted P value =
  the P value **rounded to 5 decimals** times `uniform(1, 2)` (5 decimals). 95 of 95 rows.
- **Draw order.** Table S3's three columns, then Table S4, then Table S1. Every draw from the seed
  onward is used; there are no gaps.
- **Not generated.** The log2FC and coefficient of the five model genes. Their drawn values
  (in `compare.csv`) were replaced: for example, S100A6's drawn log2FC is −0.47 ("Down"), while
  the table prints 1.95 ("Up").
- The printed tables drop trailing zeros (Table S4 prints TNF as `0.19`; Table S1 prints
  `0.0063`).

Run and check it as described in "How to reproduce".

## Published vs generated values

Values marked * are the five model genes' cells that are not reproduced. `compare.csv` has every
cell.

**Table S3** (59 rows)

| Row | Gene symbol | Log2FC (AAA vs. Control) published | generated | P value published | generated | Adj. P value (FDR) published | generated |
|---|---|---|---|---|---|---|---|
| 1 | ARG2 | −1.52 | 0.99* | 0.00166 | 0.00166 | 0.00207 | 0.00207 |
| 2 | SMU1 | −1.87 | −0.28* | 0.00032 | 0.00032 | 0.00048 | 0.00048 |
| 3 | TREM2 | −0.47 | −0.47 | 0.00319 | 0.00319 | 0.00513 | 0.00513 |
| | *rows 4–33* | | | | | | |
| 34 | CX3CR1 | −0.62 | −0.62 | 0.00486 | 0.00486 | 0.00917 | 0.00917 |
| 35 | VASH1 | 2.15 | 1.30* | 0.00156 | 0.00156 | 0.00202 | 0.00202 |
| 36 | PI3 | 1.63 | 3.05* | 0.00163 | 0.00163 | 0.00209 | 0.00209 |
| 37 | S100A6 | 1.95 | −0.47* | 0.00365 | 0.00365 | 0.00378 | 0.00378 |
| 38 | S100A8 | 3.16 | 3.16 | 0.00444 | 0.00444 | 0.00667 | 0.00667 |
| | *rows 39–58* | | | | | | |
| 59 | CCR2 | 0.66 | 0.66 | 0.00481 | 0.00481 | 0.00857 | 0.00857 |

**Table S4** (59 rows)

| Row | Gene symbol | Coefficient (logλ =−2.2) published | generated |
|---|---|---|---|
| 1 | ARG2 | −0.274 | 0.098* |
| 2 | S100A6 | −0.351 | −0.071* |
| 3 | VASH1 | 0.416 | 0.023* |
| 4 | PI3 | 0.298 | 0.029* |
| 5 | SMU1 | 0.382 | −0.068* |
| 6 | TREM2 | 0.187 | 0.187 |
| 7 | S100A8 | 0.047 | 0.047 |
| 8 | CALB1 | −0.119 | −0.119 |
| | *rows 9–57* | | |
| 58 | CX3CR1 | 0.052 | 0.052 |
| 59 | CCR2 | 0.385 | 0.385 |

**Table S1** (95 rows)

| Row | Cluster, top DEG | Log2FC published | generated | P value published | generated | Adj. P value (FDR) published | generated |
|---|---|---|---|---|---|---|---|
| 1 | Macrophage_cluster_0 TREM2 | 1.79 | 1.79 | 0.00351 | 0.00351 | 0.0063 | 0.00630 |
| 2 | Macrophage_cluster_0 APOE | 2.07 | 2.07 | 0.00445 | 0.00445 | 0.00595 | 0.00595 |
| 3 | Macrophage_cluster_0 C1QC | 1.11 | 1.11 | 0.00289 | 0.00289 | 0.00299 | 0.00299 |
| | *rows 4–93* | | | | | | |
| 94 | Macrophage_cluster_18 CXCL3 | 1.83 | 1.83 | 0.00064 | 0.00064 | 0.00074 | 0.00074 |
| 95 | Macrophage_cluster_18 CCL3 | 1.68 | 1.68 | 0.00091 | 0.00091 | 0.00122 | 0.00122 |

## Supporting observations (`python checks.py`)

1. **The genes LASSO did not select have non-zero coefficients.** None of the 54 genes marked "No"
   has a coefficient of exactly 0, which LASSO at a single λ would give. CCR2 (0.385, "No") has a
   larger coefficient than ARG2 (−0.274), which is marked "Yes".
2. **Table S3's row order follows the draw order.** "Regulation" is "Up" exactly when the log2FC
   is positive (59 of 59). The 34 "Down" rows come first and the 25 "Up" rows follow, each group
   in the draw order: ARG2, SMU1, VASH1, PI3, S100A6, then Table S4 rows 6–59. The model genes
   take their places by the published (replaced) log2FC: VASH1, PI3 and S100A6 sit among the "Up"
   rows.
3. **Table S3 lists genes that are not in Table S2.** Table S3 is described as "the 59 genes
   obtained by intersecting macrophage-related genes (Table S2) with bulk RNA-seq DEGs". 26 of its
   59 genes are not among Table S2's 573 genes. They include SMU1, which the Highlight box calls
   "a key macrophage-related gene". One of the 26, CXCL8, is in Table S2 under its alias IL8.
4. **The Results text and Table S3 give opposite directions for four genes.** The Results say
   "TREM2, S100A8, and SMU1 were markedly upregulated in AAA, whereas CALB1, GLRX, CCL18, PLTP,
   and BMP2 were downregulated (Figure 2D)". Table S3 marks TREM2 and SMU1 "Down" and CALB1 and
   CCL18 "Up". The other four genes agree.
5. **Adjusted P values are not ordered like Benjamini–Hochberg values.** Within one family of
   tests, FDR-adjusted P values never decrease as the P value increases.
   - Table S3 (one bulk comparison): 144 pairs of genes have the smaller P value but the larger
     adjusted P value. 4 pairs share a P value but have different adjusted P values.
   - Table S1: 23 such pairs within clusters, in 13 of the 19 clusters.
   - In both tables, every adjusted P value is between 1.01 and 2.00 times its P value, as the
     recipe gives.
6. **Cluster count.** Table S1 lists 19 clusters (Macrophage_cluster_0 to _18) of 5 genes each,
   and its footnote says "the 19 clusters". The Figure 1 legend describes "18 cell clusters".

## Figures

The reproduced values are tables, not plotted points. Figure 2D (heat map of the 59 genes) and
Figure 4A (LASSO coefficient paths) are drawn from the same analyses but show no individually
readable values; the article is CC BY-NC-ND 4.0. No figure overlay was made.

## Not explained

- **The ten model-gene cells** (log2FC and coefficient of ARG2, SMU1, VASH1, PI3, S100A6) are not
  reproduced. The stream's draws at those positions differ from the printed values
  (`compare.csv`, note "model gene: not reproduced").
- **Gene and cluster labels.** The program reproduces the numbers, not which genes appear in
  Tables S1, S3 and S4.
- **Other values in the paper.** We did not test values that appear only in raster figures
  (ROC curves, box plots, RT-qPCR bars, Mendelian randomization estimates).

## Open checks

- Whether the GEO datasets named in the Methods (GSE166676, GSE47472, GSE57691) give the
  published log2FC, P values and LASSO coefficients when reanalysed.
- Whether figures in the article (Figure 2D heat map, Figure 4 LASSO and ROC panels, Figure 5
  expression box plots) match values drawn from the same stream.
- Whether a corrected supplement or a code repository exists.

## Technical notes

- The legacy normal generator makes normals in pairs and keeps the second for the next call.
  Table S3 draws 59 normals (an odd number), so the first Table S4 coefficient (ARG2's, later
  replaced) is the kept second normal of that pair. The 118 uniforms in between use 32-bit words
  164–399 of the Mersenne Twister stream.
- The screen matched the 54 Table S4 values as draws 156–209 of a seed-42 stream that has only
  normal draws (`replay.py` checks this: 54 of 54). They are the same values because a
  normal-only stream uses 32-bit words 0–399 for its first 152 normals, the same words this
  program uses for its 59 normals and 118 uniforms. From there both streams give the same
  normals.
- In Table S3, the adjusted P value uses the unrounded P value. In Table S1 it uses the P value
  rounded to 5 decimals. The other choice reproduces 34 of 59 (Table S3) and 65 of 95 (Table S1)
  adjusted P values (`replay.py`).
- The automated screen found Table S4 first, then the Table S3 P values as an order-free match
  (uniform draws 82–140, the 59 values in a different order). Tables S1 and S3 follow from
  reconstructing the program.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-file screen, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the
  values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | cdt-16-01-3-supplementary.pdf [page 6], c | `np.random.seed(42)`, then `np.random.normal(0, 0.1, 210)` | — | 156–209 | 54 of 54 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this file |
| `table_S1.csv`, `table_S3.csv`, `table_S4.csv` | Tables S1, S3 and S4, all rows, transcribed from pages 3, 5 and 6 of the supplementary PDF |
| `table_S2.csv` | the 573 gene symbols of Table S2 (page 4), used by `checks.py` |
| `replay.py` | regenerates every numeric cell with NumPy and writes `compare.csv` |
| `compare.csv` | table, row, label, column, published, generated and difference for every numeric cell |
| `checks.py` | the supporting observations above |
| `requirements.txt` | `numpy` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Footnote, Funding). "This study was supported by the Natural Science Foundation of Ningxia Province, China (Nos. 2024AAC03555, 2022AAC03512, and 2022AAC03527)."
