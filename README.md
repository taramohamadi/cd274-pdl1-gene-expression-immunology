# Differential Expression Analysis of CD274 (PD-L1) and Related Immune Signatures in Cancer

> Educational portfolio project on public data. It makes **no clinical claims**.

## Question
Is *CD274* expressed differently in non-small cell lung cancer (NSCLC) tumors compared with adjacent normal lung tissue?

## Biological background
*CD274* encodes PD-L1. When PD-L1 binds the PD-1 receptor on activated T cells, it dampens T-cell activity. This checkpoint helps limit tissue damage, and tumors can exploit it to evade immune attack. Antibodies that block PD-1 or PD-L1 are used to treat several cancers, including some NSCLC.

## Dataset
[GSE19188](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE19188): 91 NSCLC tumors and 65 adjacent normal lung samples, Affymetrix HG-U133 Plus 2.0 (GPL570).
Hou J. et al. (2010), *PLoS ONE* 5(4): e10312. https://doi.org/10.1371/journal.pone.0010312

## Methods
1. Download data with GEOparse; apply log2 transformation if needed.
2. Average all probes of each gene; drop multi-gene probes. The series values are centered around zero per probe. Both *CD274* probes are also reported separately. (An earlier version picked one probe by highest mean, which is not meaningful for centered data.)
3. Welch's t-test per gene with Benjamini-Hochberg FDR correction. DEGs: FDR < 0.05 and |log2FC| >= 1.
4. For *CD274*: an additional Mann-Whitney U test and a violin/box plot.
5. For a small immune gene set: group differences and Spearman correlation with *CD274* within tumors.

## Results
<!-- RESULTS:START -->
**CD274 was significantly lower in tumors, but the change is below the |log2FC| >= 1 threshold (modest effect).**

- Samples: 91 tumor, 65 normal
- CD274 log2FC (Tumor - Normal): -0.781
- Welch t-test FDR: 8.19e-07; Mann-Whitney U p-value: 2.81e-06
- Genes up in tumor: 466; down in tumor: 924

CD274 probes tested separately (unadjusted Welch p-values):

| Probe | log2FC | p-value |
|---|---|---|
| 227458_at | -1.38 | 1.50e-10 |
| 223834_at | -0.18 | 8.79e-02 |

| Gene | log2FC | FDR | Spearman rho with CD274 (tumors) |
|---|---|---|---|
| CD274 | -0.78 | 8.19e-07 | - |
| PDCD1 | 0.07 | 1.35e-01 | 0.16 |
| PDCD1LG2 | -0.05 | 4.68e-01 | 0.53 |
| CTLA4 | 0.30 | 2.43e-05 | 0.49 |
| CD8A | -0.74 | 3.43e-05 | 0.62 |
| GZMB | -0.56 | 7.31e-03 | 0.67 |
| IFNG | 0.03 | 8.87e-01 | 0.55 |
| STAT1 | 0.60 | 2.72e-05 | 0.51 |
<!-- RESULTS:END -->

![CD274 expression](cd274_violin_boxplot.png)

![Volcano plot](volcano_plot.png)

## Interpretation
- **CD274 mRNA was lower in tumors** than in adjacent normal lung (log2FC -0.78, about 40% lower; FDR 8.2e-07). The change is below the two-fold DEG threshold, and the two groups overlap considerably.
- **The size of the effect depends on the probe.** `227458_at` shows a clear decrease (log2FC -1.38), while `223834_at` shows only a small, non-significant one (log2FC -0.18, p = 0.088). Both point in the same direction.
- **Lower bulk mRNA does not mean PD-L1 is unimportant in these tumors.** Normal lung is rich in macrophages, which can express PD-L1, so differences in cell composition may contribute. This dataset cannot test that. Expression also varies widely between tumors.
- **Within tumors, CD274 correlates with immune genes**, including *GZMB* (rho 0.67), *CD8A* (0.62), *IFNG* (0.55), *PDCD1LG2* (0.53) and *STAT1* (0.51). This fits the idea that PD-L1 rises in immune-infiltrated, interferon-gamma-active tumors, but correlation does not show causation and may partly reflect immune cell content.
- *CD8A* and *GZMB* were lower in tumors, while *STAT1* and *CTLA4* were higher.
- mRNA level is not PD-L1 protein level. Clinical PD-L1 testing uses immunohistochemistry.

## Limitations
- One dataset, with no independent validation.
- The series values are pre-processed and centered; they are assumed to be on a log2 scale.
- Tumor/normal pairing of patients is not modeled.
- Welch's t-test is used for simplicity; `limma` is the common choice for microarrays.
- Histological subtypes are pooled.
- The data cannot predict response to immunotherapy.

## Reproduce
```bash
pip install -r requirements.txt
python analysis.py
```
