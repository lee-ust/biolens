"""Optional R statistical cross-validation bridge.

Runs an independent R analysis (base R + stats + ggplot2 when available) on a
count/abundance matrix and compares key statistics against the Python pipeline.
Failures are non-fatal: the Python results remain authoritative.
"""
from __future__ import annotations

import json
import subprocess
from collections import Counter
from pathlib import Path
from typing import Any

import pandas as pd

from app.config import rscript_executable

R_SCRIPT = r"""
suppressWarnings({
args <- commandArgs(trailingOnly = TRUE)
in_file <- args[1]
out_file <- args[2]
group_a <- args[3]
group_b <- args[4]
df <- read.csv(in_file, row.names = 1, check.names = FALSE)
df <- as.matrix(df)
storage.mode(df) <- "numeric"
# Drop zero-variance rows
df <- df[rowSums(df) > 0, , drop = FALSE]
sf <- apply(df, 2, function(x) { p <- x[x > 0]; if (length(p) < 2) return(1); exp(median(log(p) - rowMeans(log(df[rowSums(df > 0) == ncol(df), , drop = FALSE])))) })
sf[!is.finite(sf) | sf <= 0] <- 1
sf <- sf / exp(mean(log(sf)))
norm <- log2(sweep(df, 2, sf, "/") + 1)
ca <- intersect(group_a, colnames(norm))
cb <- intersect(group_b, colnames(norm))
res <- list(r_version = R.version.string, n_features = nrow(norm), n_samples = ncol(norm))
if (length(ca) >= 2 && length(cb) >= 2) {
  pvals <- apply(norm, 1, function(r) tryCatch(t.test(r[ca], r[cb])$p.value, error = function(e) 1))
  pvals[is.na(pvals)] <- 1
  qvals <- p.adjust(pvals, method = "BH")
  lfc <- rowMeans(norm[, ca, drop = FALSE]) - rowMeans(norm[, cb, drop = FALSE])
  res$n_significant_r <- sum(qvals < 0.05 & abs(lfc) >= 1)
  res$median_pvalue <- median(pvals)
  res$min_qvalue <- min(qvals)
  res$top_r_features <- rownames(norm)[order(qvals)[1:min(10, length(qvals))]]
}
if (ncol(norm) >= 3) {
  pc <- tryCatch(prcomp(t(norm), scale. = TRUE), error = function(e) NULL)
  if (!is.null(pc)) res$r_pca_var <- as.numeric(pc$sdev^2 / sum(pc$sdev^2))[1:min(3, length(pc$sdev))]
}
writeLines(jsonlite::toJSON(res, auto_unbox = TRUE, na = "null"), out_file)
})
"""


def run_r_crosscheck(matrix: pd.DataFrame, groups: dict[str, str], run_dir: Path) -> dict[str, Any] | None:
    """Run R verification on a numeric matrix; return parsed JSON or None."""
    rscript = rscript_executable()
    if not rscript:
        return None
    # Check jsonlite availability in R
    has_jsonlite = subprocess.run(
        [rscript, "-e", "cat(requireNamespace('jsonlite', quietly=TRUE))"],
        capture_output=True, text=True, timeout=30,
    ).stdout.strip() == "TRUE"
    if not has_jsonlite:
        return None

    tmp_dir = run_dir / "_r_bridge"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    in_csv = tmp_dir / "matrix.csv"
    out_json = tmp_dir / "r_result.json"
    script_r = tmp_dir / "verify.R"
    matrix.head(8000).to_csv(in_csv, encoding="utf-8")
    script_r.write_text(R_SCRIPT, encoding="utf-8")
    top_groups = [g for g, _ in Counter(groups.values()).most_common(2)]
    if len(top_groups) < 2:
        return None
    group_a = [c for c in matrix.columns if groups.get(c) == top_groups[0]]
    group_b = [c for c in matrix.columns if groups.get(c) == top_groups[1]]
    try:
        proc = subprocess.run(
            [rscript, str(script_r), str(in_csv), str(out_json),
             ",".join(group_a), ",".join(group_b)],
            capture_output=True, text=True, timeout=180,
            encoding="utf-8", errors="replace",
        )
        if proc.returncode != 0 or not out_json.exists():
            return None
        payload = json.loads(out_json.read_text(encoding="utf-8"))
        return payload if isinstance(payload, dict) else None
    except Exception:  # noqa: BLE001 - optional cross-check must never break analysis
        return None
