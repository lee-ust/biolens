"""Statistical primitives used across bioinformatics workflows."""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats as sps
from scipy.spatial.distance import pdist, squareform


def benjamini_hochberg(pvalues: np.ndarray | list[float]) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment (q-values)."""
    p = np.asarray(pvalues, dtype=float)
    q = np.full_like(p, np.nan)
    valid = np.isfinite(p)
    n = int(valid.sum())
    if n == 0:
        return q
    ranked_idx = np.argsort(p[valid])
    ordered = p[valid][ranked_idx]
    adjusted = ordered * n / np.arange(1, n + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0.0, 1.0)
    out = np.empty(n, dtype=float)
    out[ranked_idx] = adjusted
    q[valid] = out
    return q


def deseq_size_factors(counts: pd.DataFrame) -> pd.Series:
    """DESeq2-style median-of-ratios size factors on positive features."""
    mat = counts.astype(float)
    positive = mat[(mat > 0).all(axis=1)]
    if positive.empty:
        lib = mat.sum(axis=0)
        return lib / (lib.mean() if lib.mean() > 0 else 1.0)
    log_geo = np.log(positive).mean(axis=1)
    log_ratios = np.log(positive).sub(log_geo, axis=0)
    factors = np.exp(log_ratios.median(axis=0))
    factors = factors.replace(0, np.nan).fillna(1.0)
    return factors / np.exp(np.log(factors).mean())


def cpm(counts: pd.DataFrame) -> pd.DataFrame:
    lib = counts.sum(axis=0).replace(0, np.nan)
    return counts.div(lib, axis=1) * 1_000_000.0


def log2_normalized(counts: pd.DataFrame, pseudocount: float = 1.0) -> pd.DataFrame:
    sf = deseq_size_factors(counts)
    normalized = counts.div(sf, axis=1)
    return np.log2(normalized + pseudocount)


def pca(matrix: pd.DataFrame, n_components: int = 3) -> dict[str, Any]:
    """PCA on features x samples matrix (samples as observations)."""
    x = matrix.T.astype(float)
    x = x.loc[:, x.var(numeric_only=True) > 0] if isinstance(x, pd.DataFrame) else x
    arr = np.asarray(x, dtype=float)
    arr = np.nan_to_num(arr, nan=0.0)
    if arr.shape[0] < 2 or arr.shape[1] == 0:
        return {"samples": [], "explained_variance_ratio": [], "scores": {}, "loadings": {}}
    arr = arr - arr.mean(axis=0)
    # Keep samples > features case stable via SVD
    u, s, vt = np.linalg.svd(arr, full_matrices=False)
    k = min(n_components, len(s))
    var = (s ** 2) / np.sum(s ** 2) if np.sum(s ** 2) > 0 else np.zeros_like(s)
    scores = u[:, :k] * s[:k]
    return {
        "samples": [str(i) for i in x.index],
        "explained_variance_ratio": [round(float(v), 5) for v in var[:k]],
        "scores": {
            f"PC{i + 1}": [round(float(v), 5) for v in scores[:, i]]
            for i in range(k)
        },
    }


def correlation_matrix(matrix: pd.DataFrame, method: str = "spearman") -> pd.DataFrame:
    return matrix.astype(float).corr(method=method)


def shannon_diversity(counts: np.ndarray) -> float:
    arr = np.asarray(counts, dtype=float)
    arr = arr[arr > 0]
    if arr.size == 0:
        return 0.0
    p = arr / arr.sum()
    return float(-(p * np.log(p)).sum())


def simpson_diversity(counts: np.ndarray) -> float:
    arr = np.asarray(counts, dtype=float)
    total = arr.sum()
    if total <= 0:
        return 0.0
    p = arr / total
    return float(1.0 - (p ** 2).sum())


def chao1(counts: np.ndarray) -> float:
    arr = np.asarray(counts, dtype=float)
    arr = arr[arr > 0]
    s_obs = len(arr)
    f1 = int((arr == 1).sum())
    f2 = int((arr == 2).sum())
    if f2 > 0:
        return float(s_obs + (f1 * f1) / (2.0 * f2))
    return float(s_obs + f1 * (f1 - 1) / 2.0)


def bray_curtis(matrix: pd.DataFrame) -> pd.DataFrame:
    arr = matrix.astype(float).T.to_numpy()
    return pd.DataFrame(squareform(pdist(arr, metric="braycurtis")),
                        index=matrix.columns, columns=matrix.columns)


def jaccard(matrix: pd.DataFrame) -> pd.DataFrame:
    arr = (matrix.astype(float).T.to_numpy() > 0).astype(float)
    return pd.DataFrame(squareform(pdist(arr, metric="jaccard")),
                        index=matrix.columns, columns=matrix.columns)


def pcoa(distance: pd.DataFrame, n_components: int = 2) -> dict[str, Any]:
    """Classical multidimensional scaling of a distance matrix."""
    d = np.asarray(distance, dtype=float)
    n = d.shape[0]
    if n < 3:
        return {"explained_variance_ratio": [0.0, 0.0], "coordinates": {}}
    j = np.eye(n) - np.ones((n, n)) / n
    b = -0.5 * j @ (d ** 2) @ j
    eigvals, eigvecs = np.linalg.eigh(b)
    order = np.argsort(eigvals)[::-1]
    eigvals = np.maximum(eigvals[order], 0)
    eigvecs = eigvecs[:, order]
    total = eigvals.sum()
    k = min(n_components, len(eigvals))
    coords = eigvecs[:, :k] * np.sqrt(eigvals[:k])
    labels = [str(c) for c in distance.index]
    return {
        "explained_variance_ratio": [round(float(v / total), 5) if total > 0 else 0.0
                                     for v in eigvals[:k]],
        "coordinates": {
            f"PCoA{j + 1}": {labels[i]: round(float(coords[i, j]), 5) for i in range(n)}
            for j in range(k)
        },
    }


def assembly_n50(lengths: list[int]) -> dict[str, Any]:
    """Compute standard assembly contiguity statistics."""
    arr = sorted((int(x) for x in lengths), reverse=True)
    if not arr:
        return {"total_length": 0, "n_contigs": 0, "longest": 0, "shortest": 0,
                "mean_length": 0, "median_length": 0, "N50": 0, "L50": 0, "N90": 0, "L90": 0}
    total = sum(arr)
    cum, n50, l50, n90, l90 = 0, 0, 0, 0, 0
    for idx, length in enumerate(arr, start=1):
        cum += length
        if n50 == 0 and cum >= total / 2:
            n50, l50 = length, idx
        if n90 == 0 and cum >= total * 0.9:
            n90, l90 = length, idx
    return {
        "total_length": total,
        "n_contigs": len(arr),
        "longest": arr[0],
        "shortest": arr[-1],
        "mean_length": round(float(np.mean(arr)), 2),
        "median_length": round(float(np.median(arr)), 2),
        "N50": n50,
        "L50": l50,
        "N90": n90,
        "L90": l90,
    }


def welch_test(group_a: np.ndarray, group_b: np.ndarray) -> tuple[float, float]:
    a = np.asarray(group_a, dtype=float)
    b = np.asarray(group_b, dtype=float)
    if len(a) < 2 or len(b) < 2:
        return 0.0, 1.0
    if np.std(a) == 0 and np.std(b) == 0:
        diff = float(np.mean(a) - np.mean(b))
        return (math.copysign(12.0, diff) if diff != 0 else 0.0), (1e-6 if diff != 0 else 1.0)
    t, p = sps.ttest_ind(a, b, equal_var=False)
    if not np.isfinite(p):
        return 0.0, 1.0
    return float(t), float(p)


def log2_fold_change(mean_a: float, mean_b: float) -> float:
    return float(mean_a - mean_b)


def format_bp(n: float) -> str:
    for unit in ("bp", "kb", "Mb", "Gb"):
        if abs(n) < 1000 or unit == "Gb":
            return f"{n:.2f} {unit}" if unit != "bp" else f"{int(n):,} bp"
        n /= 1000.0
    return f"{n:.2f} Gb"
