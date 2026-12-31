"""Exploratory analysis for arbitrary tabular / omics datasets."""
from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA as SkPCA
from sklearn.ensemble import IsolationForest

from app.core import plotting
from app.core.parsers import read_delimited, resolve_input
from app.workflows.base import WorkflowResult


def run_generic_table(files: list[dict[str, Any]], run_dir: Path,
                      params: dict[str, Any] | None = None) -> dict[str, Any]:
    """Profile unknown tabular datasets: schema, missingness, distributions, PCA, outliers."""
    params = params or {}
    run_dir.mkdir(parents=True, exist_ok=True)
    candidates = [f for f in files if f["kind"] in ("table", "numeric_matrix")]
    if not candidates:
        candidates = [f for f in files if f["kind"] in ("csv", "tsv", "txt", "json", "jsonl", "xlsx", "xls")]
    if not candidates:
        raise ValueError("No tabular file found for exploratory analysis")
    candidates.sort(key=lambda f: f["size_bytes"], reverse=True)
    chosen = candidates[0]
    path = resolve_input(run_dir, chosen)
    df = read_delimited(path, chosen.get("delimiter"))
    if df.empty:
        raise ValueError("Table is empty")

    n_rows, n_cols = df.shape
    num = df.select_dtypes(include=[np.number])
    cat = df.select_dtypes(exclude=[np.number])
    missing = df.isna().sum()
    missing_pct = 100.0 * missing.sum() / max(1, n_rows * n_cols)
    duplicates = int(df.duplicated().sum())

    schema = pd.DataFrame({
        "column": [str(c) for c in df.columns],
        "dtype": [str(t) for t in df.dtypes],
        "non_null": [int(df[c].notna().sum()) for c in df.columns],
        "missing_pct": [round(100.0 * df[c].isna().mean(), 2) for c in df.columns],
        "n_unique": [int(df[c].nunique(dropna=True)) for c in df.columns],
        "example": [str(df[c].dropna().iloc[0])[:60] if df[c].notna().any() else "" for c in df.columns],
    }).set_index("column")

    describe = num.describe().T.round(4) if not num.empty else pd.DataFrame()
    result = WorkflowResult("generic_table", "Exploratory Data Analysis (Tabular)")
    result.add_summary(
        **{
            "Rows": n_rows,
            "Columns": n_cols,
            "Numeric cols": int(num.shape[1]),
            "Missing (%)": round(missing_pct, 2),
        }
    )
    result.add_metric(
        table_file=chosen["name"],
        n_rows=n_rows,
        n_columns=n_cols,
        n_numeric_columns=int(num.shape[1]),
        n_categorical_columns=int(cat.shape[1]),
        missing_pct=round(missing_pct, 2),
        duplicate_rows=duplicates,
        column_types={str(c): str(t) for c, t in df.dtypes.items()},
    )

    if missing_pct > 20:
        result.add_flag("warn", "Missingness", f"{missing_pct:.1f}% of cells are missing; imputation or column pruning recommended.")
    else:
        result.add_flag("pass", "Completeness", f"Only {missing_pct:.1f}% of cells are missing.")
    if duplicates > 0:
        result.add_flag("warn", "Duplicate rows", f"{duplicates:,} fully duplicated rows detected.")
    else:
        result.add_flag("pass", "Uniqueness", "No fully duplicated rows detected.")
    if num.empty:
        result.add_flag("info", "Data types", "No numeric columns detected; only categorical profiling performed.")

    figures_dir = run_dir / "figures"
    result.add_figure("Numeric Feature Distributions",
                      plotting.plot_numeric_distributions(df, figures_dir),
                      "Histogram overview of numeric columns.")
    result.add_table("column_schema", schema, run_dir, caption="Column types, missingness and cardinality.")
    if not describe.empty:
        result.add_table("numeric_summary", describe, run_dir, caption="Descriptive statistics for numeric columns.")

    if num.shape[1] >= 2 and num.shape[0] >= 10:
        clean = num.dropna(axis=1, how="all").fillna(num.median(numeric_only=True))
        standardized = (clean - clean.mean()) / clean.std().replace(0, 1)
        n_comp = min(3, standardized.shape[1], standardized.shape[0] - 1)
        skpca = SkPCA(n_components=n_comp).fit(standardized.to_numpy())
        scores = skpca.transform(standardized.to_numpy())
        pca_dict = {
            "samples": [str(i) for i in df.index[:min(200, len(df))]],
            "explained_variance_ratio": [round(float(v), 5) for v in skpca.explained_variance_ratio_],
            "scores": {
                f"PC{i + 1}": [round(float(v), 5) for v in scores[:min(200, len(df)), i]]
                for i in range(n_comp)
            },
        }
        result.add_metric(pca=pca_dict)
        if n_comp >= 2:
            dummy_groups = {str(i): "observation" for i in df.index[:min(200, len(df))]}
            result.add_figure("PCA of Observations",
                              plotting.plot_pca(pca_dict, dummy_groups, figures_dir, "pca_generic.png",
                                                "PCA of Standardized Numeric Features"),
                              "Global structure and outliers in standardized numeric space.")
        try:
            iso = IsolationForest(contamination="auto", random_state=42).fit_predict(standardized.to_numpy())
            n_outliers = int((iso == -1).sum())
            result.add_metric(isolation_forest_outliers=n_outliers,
                              outlier_pct=round(100.0 * n_outliers / max(1, len(df)), 2))
            if n_outliers / max(1, len(df)) > 0.1:
                result.add_flag("warn", "Outliers",
                                f"Isolation Forest flagged {n_outliers} ({100 * n_outliers / len(df):.1f}%) unusual observations.")
        except Exception:  # noqa: BLE001
            pass

    result.set_insights_input({
        "assay": "Generic tabular dataset",
        "n_rows": n_rows,
        "n_columns": n_cols,
        "missing_pct": round(missing_pct, 2),
        "duplicate_rows": duplicates,
        "n_numeric_columns": int(num.shape[1]),
        "quality_flags": result.data["quality_flags"],
        "warnings": result.data["warnings"],
    })
    return result.save(run_dir)
