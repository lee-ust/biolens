"""RNA-seq workflows: count-matrix differential expression and FASTQ read QC."""
from __future__ import annotations

import math
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.genmod.families import NegativeBinomial

from app.config import MAX_FASTQ_READS
from app.core import plotting
from app.core.parsers import iter_fastq, parse_metadata, read_count_matrix, read_delimited, resolve_input
from app.core.stats_utils import (
    benjamini_hochberg,
    correlation_matrix,
    cpm,
    deseq_size_factors,
    log2_normalized,
    log2_fold_change,
    pca,
    welch_test,
)
from app.workflows.base import WorkflowResult


def _infer_design_groups(columns: list[str], metadata: pd.DataFrame | None,
                         params: dict[str, Any]) -> dict[str, str]:
    explicit = params.get("groups")
    if isinstance(explicit, dict) and len(explicit) >= 2:
        return {str(k): str(v) for k, v in explicit.items()}
    from app.core.parsers import infer_groups
    return infer_groups(columns, metadata)


def _estimate_dispersion(y: np.ndarray, mu: np.ndarray) -> float:
    """Method-of-moments NB dispersion estimate for a single gene."""
    y = np.asarray(y, dtype=float)
    mu = np.asarray(mu, dtype=float)
    mu = np.maximum(mu, 1e-8)
    num = np.sum((y - mu) ** 2 - mu)
    den = np.sum(mu ** 2)
    return float(np.clip(num / den if den > 0 else 0.02, 1e-4, 5.0))


def _nb_glm_pvalue(counts: np.ndarray, group_binary: np.ndarray) -> tuple[float, float]:
    """Wald test for group effect using a per-gene negative-binomial GLM."""
    counts = np.asarray(counts, dtype=float)
    if counts.sum() < 5 or np.std(counts) == 0:
        return 0.0, 1.0
    x = sm.add_constant(group_binary.astype(float), has_constant="add")
    try:
        poisson = sm.GLM(counts, x, family=sm.families.Poisson()).fit(maxiter=30)
        mu = np.maximum(poisson.mu, 1e-8)
        alpha = _estimate_dispersion(counts, mu)
        model = sm.GLM(counts, x, family=NegativeBinomial(alpha=alpha))
        fit = model.fit(maxiter=40)
        coef = float(fit.params[1])
        se = float(fit.bse[1])
        lfc = float(coef / math.log(2.0))
        if not np.isfinite(se) or se <= 1e-9:
            return lfc, 1.0
        z = coef / se
        from scipy.stats import norm
        p = float(2 * (1 - norm.cdf(abs(z))))
        return lfc, float(np.clip(p, 0.0, 1.0))
    except Exception:  # noqa: BLE001 - fall back to Welch test on log counts
        a = np.log2(counts[group_binary == 1] + 1)
        b = np.log2(counts[group_binary == 0] + 1)
        t, p = welch_test(a, b)
        return float(np.mean(a) - np.mean(b)), float(p)


def run_rnaseq_counts(files: list[dict[str, Any]], run_dir: Path,
                      params: dict[str, Any] | None = None) -> dict[str, Any]:
    """Differential expression analysis from a gene/feature x sample count matrix."""
    params = params or {}
    run_dir.mkdir(parents=True, exist_ok=True)
    candidates = [
        f for f in files
        if f["kind"] == "numeric_matrix" and f.get("n_columns", 0) >= 3
    ]
    if not candidates:
        raise ValueError(
            "No numeric feature × sample count matrix detected. Upload a CSV/TSV with a feature "
            "column (e.g. gene_id) plus at least two sample columns; for generic datasets use "
            "Exploratory Tabular Analysis instead."
        )
    candidates.sort(key=lambda f: f["size_bytes"], reverse=True)
    chosen = candidates[0]
    matrix_path = resolve_input(run_dir, chosen)

    counts, id_col = read_count_matrix(matrix_path, chosen.get("delimiter"))
    metadata = None
    for f in files:
        if f["rel_path"] != chosen["rel_path"] and any(
            key in f["rel_path"].lower() for key in ("meta", "sample", "design", "pheno")
        ):
            try:
                metadata = parse_metadata(resolve_input(run_dir, f))
                if metadata is not None:
                    break
            except Exception:  # noqa: BLE001
                continue

    groups = _infer_design_groups(list(counts.columns), metadata, params)
    counts = counts[[c for c in counts.columns if c in groups]]
    if len(counts.columns) < 2:
        raise ValueError("Could not map sample columns to experimental groups")

    # Filter low-expression features
    min_count = int(params.get("min_count") or 10)
    keep = counts.sum(axis=1) >= min_count
    filtered = counts.loc[keep]
    if filtered.empty:
        filtered = counts
    n_features_raw, n_features = int(len(counts)), int(len(filtered))
    sf = deseq_size_factors(filtered)
    norm_log = log2_normalized(filtered)
    cpm_df = cpm(filtered)
    lib_sizes = filtered.sum(axis=0)

    result = WorkflowResult("rnaseq_de", "RNA-seq Differential Expression")
    result.add_summary(
        **{
            "Samples": len(filtered.columns),
            "Features tested": n_features,
            "Groups": len(set(groups.values())),
            "Significant (FDR<0.05)": 0,
        }
    )
    result.add_metric(
        matrix_file=chosen["name"],
        feature_id_column=id_col,
        raw_features=n_features_raw,
        filtered_features=n_features,
        min_total_count=min_count,
        group_assignments=groups,
        library_sizes={str(k): int(v) for k, v in lib_sizes.items()},
        size_factors={str(k): round(float(v), 4) for k, v in sf.items()},
        design_note="Group labels inferred from metadata or sample-name prefixes; verify in UI before drawing biological conclusions.",
    )

    figures_dir = run_dir / "figures"
    result.add_figure("Library Size Distribution",
                      plotting.plot_library_sizes(lib_sizes, figures_dir),
                      "Total assigned counts per sample; large imbalances suggest depth normalization is essential.")
    result.add_figure("Sample Correlation Heatmap",
                      plotting.plot_correlation_heatmap(correlation_matrix(norm_log), figures_dir),
                      "Spearman correlation of normalized log2 expression; replicates should cluster together.")
    pca_res = pca(norm_log)
    result.add_figure("PCA of Samples",
                      plotting.plot_pca(pca_res, groups, figures_dir),
                      "Principal components of normalized expression; PC1/PC2 reveal grouping and batch effects.")
    result.add_metric(pca=pca_res)

    # QC flags
    cv_lib = float(lib_sizes.std() / lib_sizes.mean()) if lib_sizes.mean() > 0 else 0.0
    if cv_lib > 0.5:
        result.add_flag("warn", "Library depth imbalance",
                        f"Library sizes vary substantially (CV={cv_lib:.2f}); size-factor normalization applied.")
    else:
        result.add_flag("pass", "Library depth balance",
                        f"Library sizes are comparable (CV={cv_lib:.2f}).")
    if n_features < n_features_raw * 0.5:
        result.add_flag("warn", "Low-expression filtering",
                        f"{n_features_raw - n_features:,} features ({100 * (1 - n_features / n_features_raw):.1f}%) "
                        f"removed with total count < {min_count}.")
    group_counts = Counter(groups.values())
    if min(group_counts.values()) < 2:
        result.add_flag("warn", "Replication",
                        f"Smallest group has {min(group_counts.values())} sample(s); statistical power and FDR estimates are limited.")
    else:
        result.add_flag("pass", "Replication",
                        f"All groups have ≥2 samples ({dict(group_counts)}).")

    # Differential expression: choose the two largest groups if >2 groups present
    unique_groups = sorted(group_counts, key=lambda g: group_counts[g], reverse=True)
    if len(unique_groups) < 2:
        result.add_flag("warn", "Experimental design",
                        "Only one sample group was detected, so differential expression was skipped. "
                        "Add a metadata file with a group column or explicit group assignments.")
        result.add_warning(
            "Single-group matrix: DE testing skipped; QC, PCA, correlation and normalized counts are still reported."
        )
        result.add_metric(
            comparison="not performed (single group)",
            test_method="not performed",
            n_significant=0,
            n_upregulated=0,
            n_downregulated=0,
            top_upregulated=[],
            top_downregulated=[],
        )
        result.add_table("normalized_counts", norm_log.round(3), run_dir,
                         caption="Size-factor normalized log2 expression matrix.", max_rows=60)
        result.set_insights_input({
            "assay": "RNA-seq count matrix",
            "n_samples": len(filtered.columns),
            "n_features": n_features,
            "groups": dict(group_counts),
            "comparison": "not performed (only one group detected)",
            "library_size_cv": round(cv_lib, 3),
            "pca_variance": pca_res.get("explained_variance_ratio", []),
            "n_significant": 0,
            "n_upregulated": 0,
            "n_downregulated": 0,
            "top_upregulated": [],
            "top_downregulated": [],
            "quality_flags": result.data["quality_flags"],
            "warnings": result.data["warnings"],
        })
        return result.save(run_dir)
    if len(unique_groups) > 2:
        result.add_warning(
            f"More than two groups detected ({unique_groups}); pairwise DE performed on the two largest groups: "
            f"{unique_groups[0]} vs {unique_groups[1]}."
        )
    g_a, g_b = unique_groups[0], unique_groups[1]
    cols_a = [c for c in filtered.columns if groups[c] == g_a]
    cols_b = [c for c in filtered.columns if groups[c] == g_b]
    binary = np.array([1 if c in cols_a else 0 for c in filtered.columns], dtype=int)

    use_nb = len(filtered.columns) >= 6 and n_features <= 6000
    rows = []
    for feature, row in filtered.iterrows():
        vals = row.to_numpy(dtype=float)
        mean_a = float(np.mean(norm_log.loc[feature, cols_a]))
        mean_b = float(np.mean(norm_log.loc[feature, cols_b]))
        if use_nb:
            lfc, p = _nb_glm_pvalue(vals, binary)
        else:
            t, p = welch_test(norm_log.loc[feature, cols_a].to_numpy(),
                              norm_log.loc[feature, cols_b].to_numpy())
            lfc = log2_fold_change(mean_a, mean_b)
        rows.append((feature, lfc, p, mean_a, mean_b, float(cpm_df.loc[feature].mean())))

    de = pd.DataFrame(rows, columns=["feature", "log2FC", "p_value",
                                     "mean_norm_log2", "mean_other_log2", "mean_cpm"]).set_index("feature")
    de["q_value"] = benjamini_hochberg(de["p_value"].to_numpy())
    lfc_cut = float(params.get("lfc_threshold") or 1.0)
    de["significant"] = (de["q_value"] < 0.05) & (de["log2FC"].abs() >= lfc_cut)
    de["direction"] = np.where(de["significant"], np.where(de["log2FC"] > 0, "up", "down"), "ns")
    de = de.sort_values("q_value")
    n_sig = int(de["significant"].sum())
    n_up = int((de["direction"] == "up").sum())
    n_down = int((de["direction"] == "down").sum())

    result.data["summary"]["Significant (FDR<0.05)"] = n_sig
    result.add_metric(
        comparison=f"{g_a} vs {g_b}",
        reference_group=g_b,
        test_method="Negative-binomial GLM Wald test (per-gene MoM dispersion)" if use_nb
                    else "Welch's t-test on DESeq-style size-factor-normalized log2 counts",
        fdr_method="Benjamini-Hochberg",
        lfc_threshold=float(params.get("lfc_threshold") or 1.0),
        n_significant=n_sig,
        n_upregulated=n_up,
        n_downregulated=n_down,
        top_upregulated=[str(x) for x in de[de["direction"] == "up"].head(15).index],
        top_downregulated=[str(x) for x in de[de["direction"] == "down"].head(15).index],
    )
    if n_sig == 0:
        result.add_flag("warn", "Differential signal",
                        "No features pass FDR < 0.05 with |log2FC| ≥ threshold; check replication, group labels and depth.")
    else:
        result.add_flag("pass", "Differential signal",
                        f"{n_sig} features pass FDR < 0.05 and |log2FC| ≥ {lfc_cut} "
                        f"({n_up} up, {n_down} down in {g_a} vs {g_b}).")

    result.add_table("differential_expression", de, run_dir,
                     caption="Full differential expression statistics (BH-adjusted q-values).", max_rows=150)
    result.add_table("normalized_counts", norm_log.round(3), run_dir,
                     caption="Size-factor normalized log2 expression matrix.", max_rows=60)
    result.add_figure("Volcano Plot", plotting.plot_volcano(de, figures_dir),
                      f"Significant features in {g_a} vs {g_b} (red = up, teal = down).")
    result.add_figure("MA Plot", plotting.plot_ma(de, figures_dir),
                      "Fold change vs mean normalized expression; checks intensity-dependent bias.")
    result.add_figure("Top Differential Features",
                      plotting.plot_top_features(de, figures_dir),
                      "Largest absolute fold changes among top-ranked features.")

    result.set_insights_input({
        "assay": "RNA-seq count matrix",
        "n_samples": len(filtered.columns),
        "n_features": n_features,
        "groups": dict(group_counts),
        "comparison": f"{g_a} vs {g_b}",
        "library_size_cv": round(cv_lib, 3),
        "pca_variance": pca_res.get("explained_variance_ratio", []),
        "n_significant": n_sig,
        "n_upregulated": n_up,
        "n_downregulated": n_down,
        "top_upregulated": result.data["metrics"]["top_upregulated"][:10],
        "top_downregulated": result.data["metrics"]["top_downregulated"][:10],
        "quality_flags": result.data["quality_flags"],
        "warnings": result.data["warnings"],
    })
    return result.save(run_dir)



def _empty_fastq_row(f: dict[str, Any], note: str = "") -> dict[str, Any]:
    return {
        "file": f.get("name", "unknown"),
        "reads_analyzed": 0,
        "total_reads_in_file": f.get("n_records"),
        "mean_length_bp": 0.0,
        "min_length_bp": 0,
        "max_length_bp": 0,
        "mean_phred_q": 0.0,
        "q20_pct": 0.0,
        "q30_pct": 0.0,
        "gc_pct": 0.0,
        "n_pct": 0.0,
        "duplicate_pct": 0.0,
        "adapter_hit_pct": 0.0,
        "top_overrepresented_seq": "",
        "parse_note": note,
    }


def run_fastq_qc(files: list[dict[str, Any]], run_dir: Path,
                 params: dict[str, Any] | None = None) -> dict[str, Any]:
    """Streaming per-file FASTQ quality control (no external Java/FastQC needed).

    Tolerant of real-world files: truncated tails, wrapped records, blank lines
    and a repeated header on the '+' line are handled; a broken file is recorded
    as a warning row instead of aborting the whole workflow.
    """
    params = params or {}
    run_dir.mkdir(parents=True, exist_ok=True)
    fastq_files = [f for f in files if f["kind"] == "fastq"]
    if not fastq_files:
        raise ValueError("No FASTQ files found for read QC")
    max_reads = int(params.get("max_reads", MAX_FASTQ_READS))
    adapters = ("AGATCGGAAGAGC", "CTGTCTCTTATA", "ATCACGATG")
    per_file_rows: list[dict[str, Any]] = []
    all_quality: list[list[float]] = []
    global_gc_sums: Counter[int] = Counter()
    global_gc_counts: Counter[int] = Counter()
    all_lengths: list[int] = []
    parse_issues: list[str] = []
    truncated_total = malformed_total = skipped_total = 0

    for f in fastq_files:
        q_sums: Counter[int] = Counter()
        q_counts: Counter[int] = Counter()
        gc_sums: Counter[int] = Counter()
        gc_counts: Counter[int] = Counter()
        base_counts: Counter[str] = Counter()
        lengths: list[int] = []
        unique_seen: set[str] = set()
        unique_checked = 0
        total_bases = 0
        q20 = q30 = 0
        adapter_hits = 0
        n_reads = 0
        seq_sample: Counter[str] = Counter()
        stats: dict[str, int] = {}

        try:
            path = resolve_input(run_dir, f)
        except Exception as exc:  # noqa: BLE001
            parse_issues.append(f"{f.get('name')}: {exc}")
            per_file_rows.append(_empty_fastq_row(f, "input not found"))
            continue

        try:
            for header, seq, qual in iter_fastq(path, max_reads=max_reads, stats=stats):
                n_reads += 1
                lengths.append(len(seq))
                if unique_checked < 20000:
                    unique_checked += 1
                    unique_seen.add(seq)
                if n_reads <= 20000:
                    seq_sample[seq[:60]] += 1
                seq_up = seq.upper()
                for base in seq_up:
                    base_counts[base] += 1
                total_bases += len(seq_up)
                if any(ad in seq_up for ad in adapters):
                    adapter_hits += 1
                for pos, q_char in enumerate(qual):
                    q = ord(q_char) - 33
                    if q < 0:
                        q = 0
                    q_sums[pos] += q
                    q_counts[pos] += 1
                    if q >= 20:
                        q20 += 1
                    if q >= 30:
                        q30 += 1
                for pos in range(0, len(seq_up), 4):
                    window = seq_up[pos:pos + 4]
                    if not window:
                        continue
                    gc = (window.count("G") + window.count("C")) / len(window) * 100.0
                    bucket = pos // 4
                    gc_sums[bucket] += gc
                    gc_counts[bucket] += 1
                    global_gc_sums[bucket] += gc
                    global_gc_counts[bucket] += 1
        except Exception as exc:  # noqa: BLE001 - keep other files usable
            parse_issues.append(f"{f.get('name')}: {type(exc).__name__}: {exc}")

        truncated_total += int(stats.get("truncated_records", 0))
        malformed_total += int(stats.get("malformed_records", 0))
        skipped_total += int(stats.get("skipped_lines", 0))
        if n_reads == 0:
            parse_issues.append(f"{f.get('name')}: no readable FASTQ records")
            per_file_rows.append(_empty_fastq_row(f, "no readable records"))
            continue

        mean_q = float(sum(q_sums.values()) / max(1, sum(q_counts.values())))
        max_len = max(q_counts) if q_counts else 0
        per_base_q = [round(q_sums[i] / q_counts[i], 2) for i in range(max_len) if q_counts.get(i)]
        per_base_gc = [round(gc_sums[i] / gc_counts[i], 2) for i in sorted(gc_counts) if gc_counts[i]]
        gc_pct = 100.0 * (base_counts["G"] + base_counts["C"]) / max(1, total_bases)
        n_pct = 100.0 * base_counts["N"] / max(1, total_bases)
        dup_pct = 100.0 * (1 - len(unique_seen) / max(1, unique_checked))
        all_quality.append(per_base_q)
        all_lengths.extend(lengths)

        per_file_rows.append({
            "file": f["name"],
            "reads_analyzed": n_reads,
            "total_reads_in_file": f.get("n_records"),
            "mean_length_bp": round(float(np.mean(lengths)), 1) if lengths else 0,
            "min_length_bp": min(lengths) if lengths else 0,
            "max_length_bp": max(lengths) if lengths else 0,
            "mean_phred_q": round(mean_q, 2),
            "q20_pct": round(100.0 * q20 / max(1, total_bases), 2),
            "q30_pct": round(100.0 * q30 / max(1, total_bases), 2),
            "gc_pct": round(gc_pct, 2),
            "n_pct": round(n_pct, 3),
            "duplicate_pct": round(dup_pct, 2),
            "adapter_hit_pct": round(100.0 * adapter_hits / max(1, n_reads), 2),
            "top_overrepresented_seq": seq_sample.most_common(1)[0][0][:40] if seq_sample else "",
            "parse_note": "",
        })

    df = pd.DataFrame(per_file_rows)
    valid = df[df["reads_analyzed"] > 0]
    agg_q = [round(float(np.mean([q[i] for q in all_quality if i < len(q)])), 2)
             for i in range(max((len(q) for q in all_quality), default=0))]
    agg_gc = [round(global_gc_sums[i] / global_gc_counts[i], 2)
              for i in sorted(global_gc_counts) if global_gc_counts[i]]
    total_reads = int(df["reads_analyzed"].sum()) if "reads_analyzed" in df else 0
    if valid.empty:
        mean_q = mean_gc = mean_dup = mean_q30 = max_adapter = max_n = 0.0
    else:
        mean_q = float(valid["mean_phred_q"].mean())
        mean_gc = float(valid["gc_pct"].mean())
        mean_q30 = float(valid["q30_pct"].mean())
        mean_dup = float(valid["duplicate_pct"].mean())
        max_adapter = float(valid["adapter_hit_pct"].max())
        max_n = float(valid["n_pct"].max())

    result = WorkflowResult("fastq_qc", "FASTQ Read Quality Control")
    result.add_summary(
        **{
            "FASTQ files": len(fastq_files),
            "Reads analyzed": total_reads,
            "Mean Phred Q": round(mean_q, 2),
            "Mean GC (%)": round(mean_gc, 2),
        }
    )
    result.add_metric(
        per_file=per_file_rows,
        reads_analyzed=total_reads,
        mean_phred_q=round(mean_q, 2),
        mean_gc_pct=round(mean_gc, 2),
        mean_q30_pct=round(mean_q30, 2),
        mean_duplicate_pct=round(mean_dup, 2),
        max_adapter_hit_pct=round(max_adapter, 2),
        parse_issues=parse_issues,
    )
    if total_reads == 0:
        result.add_flag("fail", "Readable reads",
                        "No readable FASTQ records were found in the uploaded files; check the format or upload complete files.")
    else:
        if mean_q < 28:
            result.add_flag("warn", "Base quality", f"Mean Phred Q is {mean_q:.1f} (<28); consider quality trimming.")
        else:
            result.add_flag("pass", "Base quality", f"Mean Phred Q is {mean_q:.1f} — high base-call accuracy.")
        if mean_dup > 30:
            result.add_flag("warn", "Sequence duplication",
                            f"Estimated duplicate rate {mean_dup:.1f}% suggests PCR over-amplification or high-depth amplicon data.")
        else:
            result.add_flag("pass", "Sequence duplication", f"Estimated duplicate rate {mean_dup:.1f}% is acceptable.")
        if max_adapter > 5:
            result.add_flag("warn", "Adapter contamination",
                            f"Adapter motifs detected in up to {max_adapter:.1f}% of reads; trim adapters before alignment.")
        if max_n > 1:
            result.add_flag("warn", "Ambiguous bases",
                            f"N content up to {max_n:.2f}% in one or more files.")
    if parse_issues:
        result.add_flag("warn", "FASTQ parsing",
                        f"{len(parse_issues)} file/record issue(s) tolerated: " + "; ".join(parse_issues[:3]))
    if truncated_total or malformed_total or skipped_total:
        result.add_flag("info", "FASTQ resilience",
                        f"Tolerated {truncated_total} truncated record(s), {malformed_total} malformed record(s) "
                        f"and {skipped_total} stray line(s) without aborting the analysis.")

    result.add_table("fastq_qc_summary", df, run_dir,
                     caption="Per-file read QC metrics (streaming sample capped for runtime).")
    figures_dir = run_dir / "figures"
    result.add_figure("Per-Cycle Quality & GC",
                      plotting.plot_fastq_quality(agg_q, agg_gc, all_lengths, figures_dir),
                      "Mean Phred score and GC content by read position; declining Q toward the 3' end indicates trimming need.")
    result.set_insights_input({
        "assay": "FASTQ raw reads",
        "n_files": len(fastq_files),
        "reads_analyzed": total_reads,
        "mean_phred_q": round(mean_q, 2),
        "mean_gc_pct": round(mean_gc, 2),
        "mean_q30_pct": round(mean_q30, 2),
        "mean_duplicate_pct": round(mean_dup, 2),
        "max_adapter_hit_pct": round(max_adapter, 2),
        "parse_issues": parse_issues[:5],
        "quality_flags": result.data["quality_flags"],
        "warnings": result.data["warnings"],
    })
    return result.save(run_dir)
