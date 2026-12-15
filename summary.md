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
