"""CD274 (PD-L1) expression in NSCLC tumor vs. adjacent normal lung (GEO: GSE19188)."""
from pathlib import Path

import GEOparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

GEO_ID = "GSE19188"
GENE = "CD274"
IMMUNE_GENES = ["CD274", "PDCD1", "PDCD1LG2", "CTLA4", "CD8A", "GZMB", "IFNG", "STAT1"]
FDR_CUT, LFC_CUT = 0.05, 1.0
RESULTS, FIGURES = Path("results"), Path("figures")


def bh_fdr(p):
    """Benjamini-Hochberg adjusted p-values."""
    p = np.asarray(p, dtype=float)
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(p)
    out[order] = np.clip(ranked, 0, 1)
    return out


def get_group(gsm):
    """Read the sample group from the 'tissue type' annotation."""
    for item in gsm.metadata.get("characteristics_ch1", []):
        key, _, value = item.partition(":")
        if key.strip().lower() == "tissue type":
            value = value.strip().lower()
            if value == "tumor":
                return "Tumor"
            if value in ("healthy", "normal"):
                return "Normal"
    return None


def load_data():
    gse = GEOparse.get_GEO(geo=GEO_ID, destdir="data", silent=True)
    groups = pd.Series({name: get_group(g) for name, g in gse.gsms.items()}).dropna()
    counts = groups.value_counts()
    print("Samples per group:", counts.to_dict())
    if counts.get("Tumor", 0) < 3 or counts.get("Normal", 0) < 3:
        raise SystemExit("Groups not detected. Check the sample annotations.")

    expr = gse.pivot_samples("VALUE")[groups.index].apply(pd.to_numeric, errors="coerce").dropna()

    # Put the data on a log2 scale if it is not already
    if expr.to_numpy().min() < 0:
        print("Negative values found: data treated as already log-transformed.")
    elif np.quantile(expr.to_numpy(), 0.99) > 100:
        print("Linear scale detected: applying log2(x + 1).")
        expr = np.log2(expr + 1)
    else:
        print("Data already on a log scale.")

    gpl = next(iter(gse.gpls.values())).table
    symbols = gpl.set_index("ID")["Gene Symbol"].dropna().astype(str).str.strip()
    symbols = symbols[(symbols != "") & ~symbols.str.contains("///")]
    return expr, groups, symbols


def collapse_to_genes(expr, symbols):
    """Average all probes of a gene. This series is centered per probe, so picking
    the probe with the highest mean would be essentially random."""
    common = expr.index.intersection(symbols.index)
    return expr.loc[common].groupby(symbols.loc[common].rename("gene")).mean()


def differential_expression(genes, groups):
    tumor = genes[groups.index[groups == "Tumor"]]
    normal = genes[groups.index[groups == "Normal"]]
    _, p = stats.ttest_ind(tumor, normal, axis=1, equal_var=False)
    res = pd.DataFrame({
        "mean_tumor": tumor.mean(axis=1),
        "mean_normal": normal.mean(axis=1),
        "log2FC": tumor.mean(axis=1) - normal.mean(axis=1),
        "p_value": p,
    }, index=genes.index).dropna()
    res["FDR"] = bh_fdr(res["p_value"])
    res["status"] = "Not significant"
    res.loc[(res.FDR < FDR_CUT) & (res.log2FC >= LFC_CUT), "status"] = "Up in tumor"
    res.loc[(res.FDR < FDR_CUT) & (res.log2FC <= -LFC_CUT), "status"] = "Down in tumor"
    return res.sort_values("FDR")


def plot_volcano(res):
    fig, ax = plt.subplots(figsize=(7, 6))
    colors = {"Not significant": "#bbbbbb", "Up in tumor": "#c0392b", "Down in tumor": "#2471a3"}
    y = -np.log10(res.FDR.clip(lower=1e-300))
    for status, color in colors.items():
        m = res.status == status
        ax.scatter(res.log2FC[m], y[m], s=6, c=color, alpha=0.6, label=f"{status} ({m.sum()})")
    x0, y0 = res.log2FC[GENE], y[GENE]
    ax.scatter(x0, y0, s=60, c="#f1c40f", edgecolors="black", zorder=3)
    ax.annotate(GENE, (x0, y0), xytext=(12, 18), textcoords="offset points",
                fontweight="bold", arrowprops={"arrowstyle": "->"})
    for v in (-LFC_CUT, LFC_CUT):
        ax.axvline(v, ls="--", lw=0.8, c="grey")
    ax.axhline(-np.log10(FDR_CUT), ls="--", lw=0.8, c="grey")
    ax.set(xlabel="log2 fold change (Tumor - Normal)", ylabel="-log10(FDR)",
           title=f"{GEO_ID}: NSCLC tumor vs. normal lung")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGURES / "volcano_plot.png", dpi=200)
    plt.close(fig)


def plot_cd274(genes, groups, row):
    data = [genes.loc[GENE, groups.index[groups == g]].to_numpy() for g in ("Normal", "Tumor")]
    fig, ax = plt.subplots(figsize=(5, 6))
    ax.violinplot(data, showextrema=False)
    ax.boxplot(data, widths=0.2, showfliers=False)
    rng = np.random.default_rng(0)
    for i, values in enumerate(data, start=1):
        ax.scatter(rng.normal(i, 0.05, len(values)), values, s=8, alpha=0.5, c="black")
    ax.set_xticks([1, 2], [f"Normal (n={len(data[0])})", f"Tumor (n={len(data[1])})"])
    ax.set(ylabel=f"{GENE} expression (log2)",
           title=f"{GENE} (PD-L1)\nlog2FC = {row.log2FC:.2f}, FDR = {row.FDR:.2e}")
    fig.tight_layout()
    fig.savefig(FIGURES / "cd274_violin_boxplot.png", dpi=200)
    plt.close(fig)


def immune_table(genes, groups, res):
    """Related immune genes: group difference and correlation with CD274 inside tumors."""
    tumors = groups.index[groups == "Tumor"]
    rows = []
    for g in IMMUNE_GENES:
        if g not in res.index:
            continue
        rho = np.nan
        if g != GENE:
            rho = stats.spearmanr(genes.loc[GENE, tumors], genes.loc[g, tumors])[0]
        rows.append({"gene": g, "log2FC": res.log2FC[g], "FDR": res.FDR[g],
                     "spearman_rho_with_CD274_in_tumors": rho})
    return pd.DataFrame(rows)


def write_summary(genes, groups, res, immune):
    row = res.loc[GENE]
    tumor = genes.loc[GENE, groups.index[groups == "Tumor"]]
    normal = genes.loc[GENE, groups.index[groups == "Normal"]]
    mw_p = stats.mannwhitneyu(tumor, normal).pvalue
    direction = "higher" if row.log2FC > 0 else "lower"
    if row.FDR >= FDR_CUT:
        verdict = "No statistically significant difference in CD274 expression was detected."
    elif abs(row.log2FC) < LFC_CUT:
        verdict = (f"CD274 was significantly {direction} in tumors, but the change is below "
                   f"the |log2FC| >= {LFC_CUT:g} threshold (modest effect).")
    else:
        verdict = f"CD274 was significantly {direction} in tumors than in normal lung."

    lines = [
        f"**{verdict}**", "",
        f"- Samples: {(groups == 'Tumor').sum()} tumor, {(groups == 'Normal').sum()} normal",
        f"- CD274 log2FC (Tumor - Normal): {row.log2FC:.3f}",
        f"- Welch t-test FDR: {row.FDR:.2e}; Mann-Whitney U p-value: {mw_p:.2e}",
        f"- Genes up in tumor: {(res.status == 'Up in tumor').sum()}; "
        f"down in tumor: {(res.status == 'Down in tumor').sum()}", "",
        "CD274 probes tested separately (unadjusted Welch p-values):", "",
        "| Probe | log2FC | p-value |",
        "|---|---|---|",
        *[f"| {r.Index} | {r.log2FC:.2f} | {r.p_value:.2e} |"
          for r in pd.read_csv(RESULTS / "cd274_probes.csv", index_col="probe").itertuples()], "",
        "| Gene | log2FC | FDR | Spearman rho with CD274 (tumors) |",
        "|---|---|---|---|",
    ]
    for r in immune.itertuples():
        rho = r.spearman_rho_with_CD274_in_tumors
        lines.append(f"| {r.gene} | {r.log2FC:.2f} | {r.FDR:.2e} | "
                     f"{'-' if pd.isna(rho) else f'{rho:.2f}'} |")
    text = "\n".join(lines)
    (RESULTS / "summary.md").write_text(text + "\n", encoding="utf-8")

    readme = Path("README.md")
    if readme.exists():
        content = readme.read_text(encoding="utf-8")
        start, end = "<!-- RESULTS:START -->", "<!-- RESULTS:END -->"
        if start in content and end in content:
            head, rest = content.split(start, 1)
            tail = rest.split(end, 1)[1]
            readme.write_text(f"{head}{start}\n{text}\n{end}{tail}", encoding="utf-8")
    print("\n" + text)


def main():
    RESULTS.mkdir(exist_ok=True)
    FIGURES.mkdir(exist_ok=True)
    Path("data").mkdir(exist_ok=True)
    expr, groups, symbols = load_data()
    genes = collapse_to_genes(expr, symbols)
    if GENE not in genes.index:
        raise SystemExit(f"{GENE} not found in the platform annotation.")
    res = differential_expression(genes, groups)

    res.to_csv(RESULTS / "differential_expression_all_genes.csv", index_label="gene")
    res[res.status != "Not significant"].head(50).to_csv(RESULTS / "top50_DEGs.csv", index_label="gene")

    # Transparency: test every CD274 probe separately as a sensitivity check
    probes = [p for p in symbols.index[symbols == GENE] if p in expr.index]
    per_probe = differential_expression(expr.loc[probes], groups)
    per_probe[["mean_tumor", "mean_normal", "log2FC", "p_value"]].to_csv(
        RESULTS / "cd274_probes.csv", index_label="probe")

    immune = immune_table(genes, groups, res)
    immune.to_csv(RESULTS / "immune_genes.csv", index=False)
    plot_volcano(res)
    plot_cd274(genes, groups, res.loc[GENE])
    write_summary(genes, groups, res, immune)


if __name__ == "__main__":
    main()
