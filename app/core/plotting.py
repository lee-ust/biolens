"""Publication-grade figures generated deterministically with matplotlib."""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from app.config import MATPLOTLIB_DPI

PALETTE = {
    "teal": "#0d9488",
    "navy": "#0f172a",
    "indigo": "#4f46e5",
    "amber": "#d97706",
    "rose": "#e11d48",
    "slate": "#64748b",
    "light": "#f1f5f9",
}
sns.set_theme(style="whitegrid", rc={
    "figure.dpi": MATPLOTLIB_DPI,
    "savefig.dpi": MATPLOTLIB_DPI,
    "axes.edgecolor": "#cbd5e1",
    "axes.labelcolor": "#1e293b",
    "xtick.color": "#475569",
    "ytick.color": "#475569",
    "font.sans-serif": ["DejaVu Sans", "Arial"],
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
})


def _setup_axes(ax, title: str, xlabel: str = "", ylabel: str = "") -> None:
    ax.set_title(title, pad=10, color=PALETTE["navy"])
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def _save(fig, out_dir: Path, filename: str) -> str:
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / filename
    fig.savefig(path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return f"figures/{filename}"


def plot_pca(pca: dict[str, Any], groups: dict[str, str], out_dir: Path,
             filename: str = "pca.png", title: str = "Principal Component Analysis") -> str | None:
    samples = pca.get("samples", [])
    scores = pca.get("scores", {})
    if len(samples) < 3 or "PC1" not in scores or "PC2" not in scores:
        return None
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    unique_groups = sorted({groups.get(s, "sample") for s in samples})
    cmap = plt.get_cmap("tab10")
    for i, grp in enumerate(unique_groups):
        xs = [scores["PC1"][idx] for idx, s in enumerate(samples) if groups.get(s, "sample") == grp]
        ys = [scores["PC2"][idx] for idx, s in enumerate(samples) if groups.get(s, "sample") == grp]
        ax.scatter(xs, ys, s=85, color=cmap(i % 10), label=grp, edgecolors="white", linewidths=0.8, alpha=0.9)
    for idx, s in enumerate(samples):
        ax.annotate(s, (scores["PC1"][idx], scores["PC2"][idx]), fontsize=7.5,
                    xytext=(4, 4), textcoords="offset points", color="#334155")
    evr = pca.get("explained_variance_ratio", [0, 0])
    _setup_axes(ax, title, f"PC1 ({evr[0] * 100:.1f}% variance)", f"PC2 ({evr[1] * 100:.1f}% variance)")
    ax.legend(frameon=False, fontsize=8.5, title="Group")
    return _save(fig, out_dir, filename)


def plot_correlation_heatmap(corr: pd.DataFrame, out_dir: Path,
                             filename: str = "sample_correlation.png") -> str | None:
    if corr.empty or corr.shape[0] < 2:
        return None
    fig, ax = plt.subplots(figsize=(max(5.2, 0.45 * len(corr) + 2.2), max(4.5, 0.42 * len(corr) + 2)))
    sns.heatmap(corr, annot=len(corr) <= 16, fmt=".2f", cmap="viridis", vmin=0.4, vmax=1.0,
                square=True, linewidths=0.5, ax=ax, cbar_kws={"label": "Correlation"})
    _setup_axes(ax, "Sample-to-Sample Correlation")
    ax.tick_params(axis="x", rotation=45, labelsize=8)
    ax.tick_params(axis="y", rotation=0, labelsize=8)
    return _save(fig, out_dir, filename)


def plot_library_sizes(lib_sizes: pd.Series, out_dir: Path,
                       filename: str = "library_sizes.png") -> str | None:
    if lib_sizes.empty:
        return None
    fig, ax = plt.subplots(figsize=(max(6.5, 0.55 * len(lib_sizes) + 2), 4.0))
    vals = lib_sizes.astype(float)
    colors = [PALETTE["teal"] if v >= vals.median() * 0.5 else PALETTE["amber"] for v in vals]
    ax.bar(range(len(vals)), vals.values, color=colors, edgecolor="white")
    ax.set_xticks(range(len(vals)))
    ax.set_xticklabels([str(x) for x in vals.index], rotation=45, ha="right", fontsize=8)
    for idx, v in enumerate(vals.values):
        ax.text(idx, v, f"{v / 1e6:.2f}M" if v >= 1e6 else f"{v:,.0f}",
                ha="center", va="bottom", fontsize=7.5, color="#334155")
    _setup_axes(ax, "Library Size / Total Counts per Sample", "Sample", "Total counts")
    ax.set_ylim(0, float(vals.max()) * 1.18)
    return _save(fig, out_dir, filename)


def plot_volcano(de: pd.DataFrame, out_dir: Path,
                 filename: str = "volcano.png", lfc_col: str = "log2FC", q_col: str = "q_value") -> str | None:
    if de.empty or lfc_col not in de or q_col not in de:
        return None
    df = de.copy()
    lfc = pd.to_numeric(df[lfc_col], errors="coerce")
    q = pd.to_numeric(df[q_col], errors="coerce").clip(lower=1e-300)
    y = -np.log10(q)
    sig = (q < 0.05) & (lfc.abs() >= 1.0)
    up = sig & (lfc > 0)
    down = sig & (lfc < 0)
    fig, ax = plt.subplots(figsize=(7.5, 5.4))
    ax.scatter(lfc[~sig], y[~sig], s=14, color="#94a3b8", alpha=0.45, label="Not significant", linewidths=0)
    ax.scatter(lfc[up], y[up], s=22, color=PALETTE["rose"], alpha=0.85, label="Up-regulated", linewidths=0)
    ax.scatter(lfc[down], y[down], s=22, color=PALETTE["teal"], alpha=0.85, label="Down-regulated", linewidths=0)
    ax.axvline(-1, color="#94a3b8", linestyle="--", linewidth=0.8)
    ax.axvline(1, color="#94a3b8", linestyle="--", linewidth=0.8)
    ax.axhline(-math.log10(0.05), color="#94a3b8", linestyle="--", linewidth=0.8)
    top = df[sig].assign(_y=y[sig]).sort_values("_y", ascending=False).head(8)
    for feature, row in top.iterrows():
        ax.annotate(str(feature)[:18], (row[lfc_col], row["_y"]), fontsize=7.2,
                    xytext=(3, 3), textcoords="offset points", color="#1e293b")
    _setup_axes(ax, "Volcano Plot (FDR < 0.05, |log2FC| ≥ 1)", "log2 Fold Change", "-log10(FDR q-value)")
    ax.legend(frameon=False, fontsize=8.5, loc="upper right")
    return _save(fig, out_dir, filename)


def plot_ma(de: pd.DataFrame, out_dir: Path,
            filename: str = "ma_plot.png", mean_col: str = "mean_norm_log2",
            lfc_col: str = "log2FC", q_col: str = "q_value") -> str | None:
    if de.empty or mean_col not in de or lfc_col not in de or q_col not in de:
        return None
    sig = de[q_col] < 0.05
    fig, ax = plt.subplots(figsize=(7.2, 5.0))
    ax.scatter(de[mean_col][~sig], de[lfc_col][~sig], s=12, color="#94a3b8", alpha=0.45, linewidths=0)
    ax.scatter(de[mean_col][sig], de[lfc_col][sig], s=18, color=PALETTE["indigo"], alpha=0.8, linewidths=0)
    ax.axhline(0, color="#475569", linewidth=0.9)
    _setup_axes(ax, "MA Plot (Normalized Expression)", "Mean normalized log2 expression", "log2 Fold Change")
    return _save(fig, out_dir, filename)


def plot_top_features(de: pd.DataFrame, out_dir: Path,
                      filename: str = "top_features.png", n: int = 15,
                      lfc_col: str = "log2FC", q_col: str = "q_value") -> str | None:
    if de.empty or lfc_col not in de:
        return None
    top = de.sort_values(q_col if q_col in de else lfc_col).head(n)
    if "q_value" in top:
        top = de.assign(_abs=de[lfc_col].abs()).sort_values("_abs", ascending=False).head(n)
    fig, ax = plt.subplots(figsize=(7.6, max(4.0, 0.34 * len(top) + 1.6)))
    colors = [PALETTE["rose"] if v > 0 else PALETTE["teal"] for v in top[lfc_col]]
    ax.barh([str(x)[:24] for x in top.index], top[lfc_col], color=colors)
    ax.invert_yaxis()
    ax.axvline(0, color="#475569", linewidth=0.8)
    _setup_axes(ax, f"Top {len(top)} Differential Features", "log2 Fold Change", "Feature")
    return _save(fig, out_dir, filename)


def plot_gc_length_hist(lengths: list[int], gc_values: list[float], out_dir: Path,
                        filename: str = "contig_stats.png") -> str | None:
    if not lengths:
        return None
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.9))
    axes[0].hist(lengths, bins=min(40, max(8, int(math.sqrt(len(lengths))))), color=PALETTE["teal"], alpha=0.85)
    axes[0].set_xscale("log")
    _setup_axes(axes[0], "Contig Length Distribution", "Length (bp, log)", "Count")
    if gc_values:
        axes[1].hist(gc_values, bins=min(40, max(8, int(math.sqrt(len(gc_values))))), color=PALETTE["indigo"], alpha=0.85)
        _setup_axes(axes[1], "GC Content Distribution", "GC (%)", "Count")
    else:
        axes[1].axis("off")
    fig.tight_layout()
    return _save(fig, out_dir, filename)


def plot_fastq_quality(per_base_quality: list[float], per_base_gc: list[float],
                       read_lengths: list[int], out_dir: Path,
                       filename: str = "fastq_quality.png") -> str | None:
    if not per_base_quality:
        return None
    x = np.arange(1, len(per_base_quality) + 1)
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.9))
    axes[0].plot(x, per_base_quality, color=PALETTE["teal"], linewidth=2)
    axes[0].axhline(28, color=PALETTE["amber"], linestyle="--", linewidth=1, label="Q28 threshold")
    axes[0].set_ylim(0, max(42, max(per_base_quality) + 3))
    _setup_axes(axes[0], "Mean Phred Quality by Position", "Cycle (bp)", "Mean Q score")
    axes[0].legend(frameon=False, fontsize=8)
    if per_base_gc:
        axes[1].plot(np.arange(1, len(per_base_gc) + 1), per_base_gc, color=PALETTE["indigo"], linewidth=2)
        _setup_axes(axes[1], "GC Content by Position", "Cycle (bp)", "GC (%)")
    else:
        axes[1].hist(read_lengths, bins=20, color=PALETTE["indigo"], alpha=0.85)
        _setup_axes(axes[1], "Read Length Distribution", "Length (bp)", "Reads")
    fig.tight_layout()
    return _save(fig, out_dir, filename)


def plot_vcf_summary(stats: dict[str, Any], out_dir: Path,
                     filename: str = "variant_profile.png") -> str | None:
    counts = {
        "SNV": stats.get("snv", 0),
        "Insertion": stats.get("insertion", 0),
        "Deletion": stats.get("deletion", 0),
        "MNP / Other": stats.get("mnp", 0) + stats.get("other", 0),
    }
    chrom = stats.get("per_chromosome", {})
    if not any(counts.values()) and not chrom:
        return None
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.9))
    if any(counts.values()):
        axes[0].bar(list(counts), list(counts.values()), color=[PALETTE["teal"], PALETTE["indigo"], PALETTE["amber"], PALETTE["slate"]])
        _setup_axes(axes[0], "Variant Classes", "", "Count")
        axes[0].tick_params(axis="x", labelsize=8)
    else:
        axes[0].axis("off")
    if chrom:
        top = dict(sorted(chrom.items(), key=lambda kv: kv[1], reverse=True)[:15])
        axes[1].barh(list(top.keys())[::-1], list(top.values())[::-1], color=PALETTE["indigo"])
        _setup_axes(axes[1], "Variants by Contig / Chromosome", "Count", "Contig")
    else:
        axes[1].axis("off")
    fig.tight_layout()
    return _save(fig, out_dir, filename)


def plot_alpha_diversity(alpha: pd.DataFrame, out_dir: Path,
                         filename: str = "alpha_diversity.png") -> str | None:
    if alpha.empty:
        return None
    metrics = [c for c in ("observed_features", "shannon", "simpson", "chao1") if c in alpha.columns]
    if not metrics:
        return None
    n = len(metrics)
    fig, axes = plt.subplots(1, n, figsize=(3.5 * n, 3.8))
    if n == 1:
        axes = [axes]
    for ax, metric in zip(axes, metrics):
        vals = alpha[metric].astype(float)
        ax.bar(range(len(vals)), vals.values, color=PALETTE["teal"], alpha=0.85)
        ax.set_xticks(range(len(vals)))
        ax.set_xticklabels([str(x) for x in vals.index], rotation=45, ha="right", fontsize=7.5)
        _setup_axes(ax, metric.replace("_", " ").title(), "", "Index")
        for idx, v in enumerate(vals.values):
            ax.text(idx, v, f"{v:.2f}", ha="center", va="bottom", fontsize=7)
    fig.tight_layout()
    return _save(fig, out_dir, filename)


def plot_pcoa(pcoa_data: dict[str, Any], groups: dict[str, str], out_dir: Path,
              filename: str = "pcoa.png", title: str = "Beta Diversity (PCoA)") -> str | None:
    coords = pcoa_data.get("coordinates", {})
    if len(coords) < 2:
        return None
    x, y = coords["PCoA1"], coords["PCoA2"]
    samples = list(x.keys())
    fig, ax = plt.subplots(figsize=(7.2, 5.0))
    unique_groups = sorted({groups.get(s, "sample") for s in samples})
    cmap = plt.get_cmap("tab10")
    for i, grp in enumerate(unique_groups):
        sel = [s for s in samples if groups.get(s, "sample") == grp]
        ax.scatter([x[s] for s in sel], [y[s] for s in sel], s=85, color=cmap(i % 10),
                   label=grp, edgecolors="white", linewidths=0.8)
    for s in samples:
        ax.annotate(s, (x[s], y[s]), fontsize=7.5, xytext=(4, 4), textcoords="offset points")
    evr = pcoa_data.get("explained_variance_ratio", [0, 0])
    _setup_axes(ax, title, f"PCoA1 ({evr[0] * 100:.1f}%)", f"PCoA2 ({evr[1] * 100:.1f}%)")
    ax.legend(frameon=False, fontsize=8.5, title="Group")
    return _save(fig, out_dir, filename)


def plot_numeric_distributions(df: pd.DataFrame, out_dir: Path,
                               filename: str = "numeric_distributions.png", top_n: int = 9) -> str | None:
    num = df.select_dtypes(include=[np.number])
    if num.empty:
        return None
    cols = list(num.columns)[:top_n]
    n = len(cols)
    ncols = min(3, n)
    nrows = math.ceil(n / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.0 * ncols, 3.0 * nrows))
    axes_arr = np.atleast_1d(axes).ravel()
    for ax, col in zip(axes_arr, cols):
        vals = num[col].dropna()
        ax.hist(vals, bins=min(30, max(6, int(vals.nunique() ** 0.5) or 6)), color=PALETTE["teal"], alpha=0.85)
        _setup_axes(ax, str(col)[:28], "Value", "Frequency")
    for ax in axes_arr[n:]:
        ax.axis("off")
    fig.tight_layout()
    return _save(fig, out_dir, filename)
