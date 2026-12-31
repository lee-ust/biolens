"""Microbiology genomics workflows: amplicon (16S/ITS) profiling and FASTA assembly QC."""
from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from app.core import plotting
from app.core.parsers import infer_groups, iter_fasta, parse_metadata, read_count_matrix, resolve_input
from app.core.stats_utils import (
    benjamini_hochberg,
    bray_curtis,
    chao1,
    cpm,
    jaccard,
    pcoa,
    shannon_diversity,
    simpson_diversity,
    assembly_n50,
    welch_test,
)
from app.workflows.base import WorkflowResult


def run_amplicon_analysis(files: list[dict[str, Any]], run_dir: Path,
                          params: dict[str, Any] | None = None) -> dict[str, Any]:
    """Alpha/beta diversity and differential abundance for marker-gene profiles."""
    params = params or {}
    run_dir.mkdir(parents=True, exist_ok=True)
    candidates = [f for f in files if f["kind"] == "numeric_matrix" and f.get("n_columns", 0) >= 3]
    if not candidates:
        raise ValueError(
            "No numeric ASV/OTU/taxa abundance matrix detected. Upload a feature × sample abundance "
            "table (e.g. asv_id plus sample columns); for generic datasets use Exploratory Tabular Analysis."
        )
    candidates.sort(key=lambda f: f["size_bytes"], reverse=True)
    chosen = candidates[0]
    path = resolve_input(run_dir, chosen)

    counts, id_col = read_count_matrix(path, chosen.get("delimiter"))
    metadata = None
    for f in files:
        if f["rel_path"] != chosen["rel_path"] and any(
            k in f["rel_path"].lower() for k in ("meta", "sample", "design", "group")
        ):
            try:
                metadata = parse_metadata(resolve_input(run_dir, f))
                if metadata is not None:
                    break
            except Exception:  # noqa: BLE001
                continue
    groups = params.get("groups")
    if not isinstance(groups, dict) or len(groups) < 2:
        groups = infer_groups(list(counts.columns), metadata)
    counts = counts[[c for c in counts.columns if c in groups]]
    if len(counts.columns) < 2:
        raise ValueError("Could not determine sample groups for amplicon analysis")

    alpha_rows = []
    for sample in counts.columns:
        vals = counts[sample].to_numpy(dtype=float)
        alpha_rows.append({
            "sample": sample,
            "group": groups[sample],
            "total_reads": int(vals.sum()),
            "observed_features": int((vals > 0).sum()),
            "shannon": round(shannon_diversity(vals), 4),
            "simpson": round(simpson_diversity(vals), 4),
            "chao1": round(chao1(vals), 2),
        })
    alpha = pd.DataFrame(alpha_rows).set_index("sample")

    bc = bray_curtis(counts)
    jac = jaccard(counts)
    bc_pcoa = pcoa(bc)
    jac_pcoa = pcoa(jac)
    rel = counts.div(counts.sum(axis=0).replace(0, np.nan), axis=1) * 100.0
    top_taxa = rel.mean(axis=1).sort_values(ascending=False).head(15)
    taxa_table = rel.loc[top_taxa.index].round(3)

    # Differential abundance between the two largest groups
    group_counts = Counter(groups.values())
    unique_groups = sorted(group_counts, key=lambda g: group_counts[g], reverse=True)
    norm = np.log2(cpm(counts) + 1)
    single_group = len(unique_groups) < 2
    if single_group:
        g_a = g_b = unique_groups[0]
        da_df = pd.DataFrame(columns=["log2FC", "p_value", "q_value", "significant"])
        da_df.index.name = "feature"
    else:
        g_a, g_b = unique_groups[0], unique_groups[1]
        cols_a = [c for c in counts.columns if groups[c] == g_a]
        cols_b = [c for c in counts.columns if groups[c] == g_b]
        da = []
        for feature, row in norm.iterrows():
            t, p = welch_test(row[cols_a].to_numpy(), row[cols_b].to_numpy())
            da.append((feature, float(row[cols_a].mean() - row[cols_b].mean()), p))
        da_df = pd.DataFrame(da, columns=["feature", "log2FC", "p_value"]).set_index("feature")
        da_df["q_value"] = benjamini_hochberg(da_df["p_value"].to_numpy())
        da_df["significant"] = da_df["q_value"] < 0.05
        da_df = da_df.sort_values("q_value")
    comparison_label = f"not performed (single group: {g_a})" if single_group else f"{g_a} vs {g_b}"

    result = WorkflowResult("amplicon", "Microbiome Amplicon Profiling (16S/ITS)")
    result.add_summary(
        **{
            "Samples": len(counts.columns),
            "Features (ASVs/OTUs)": int(counts.shape[0]),
            "Mean Shannon": round(float(alpha["shannon"].mean()), 3),
            "Significant taxa": int(da_df["significant"].sum()),
        }
    )
    result.add_metric(
        abundance_file=chosen["name"],
        feature_id_column=id_col,
        n_samples=len(counts.columns),
        n_features=int(counts.shape[0]),
        groups=dict(group_counts),
        comparison=comparison_label,
        mean_observed_features=round(float(alpha["observed_features"].mean()), 2),
        mean_shannon=round(float(alpha["shannon"].mean()), 4),
        mean_simpson=round(float(alpha["simpson"].mean()), 4),
        mean_chao1=round(float(alpha["chao1"].mean()), 2),
        bray_curtis_pcoa_variance=bc_pcoa.get("explained_variance_ratio", []),
        jaccard_pcoa_variance=jac_pcoa.get("explained_variance_ratio", []),
        n_significant_taxa=int(da_df["significant"].sum()),
        top_taxa=[str(x) for x in top_taxa.head(10).index],
    )
    deps = counts.sum(axis=0)
    cv = float(deps.std() / deps.mean()) if deps.mean() > 0 else 0
    if cv > 0.5:
        result.add_flag("warn", "Sampling depth",
                        f"Read depth varies strongly (CV={cv:.2f}); consider rarefaction or compositional normalization before beta diversity.")
    else:
        result.add_flag("pass", "Sampling depth", f"Sampling depth is balanced (CV={cv:.2f}).")
    if alpha["shannon"].min() == 0:
        result.add_flag("warn", "Alpha diversity", "At least one sample has zero diversity (single taxon or empty library).")
    else:
        result.add_flag("pass", "Alpha diversity",
                        f"Shannon diversity ranges from {alpha['shannon'].min():.2f} to {alpha['shannon'].max():.2f}.")
    if single_group:
        result.add_flag("warn", "Experimental design",
                        "Only one sample group was detected, so differential abundance was skipped. "
                        "Add sample metadata with a group column or explicit group assignments.")
        result.add_warning("Single-group abundance matrix: alpha/beta diversity reported, differential taxa skipped.")

    figures_dir = run_dir / "figures"
    result.add_figure("Alpha Diversity", plotting.plot_alpha_diversity(alpha, figures_dir),
                      "Observed richness, Shannon, Simpson and Chao1 per sample.")
    result.add_figure("Beta Diversity (Bray-Curtis PCoA)",
                      plotting.plot_pcoa(bc_pcoa, groups, figures_dir, "pcoa_bray_curtis.png"),
                      "Compositional dissimilarity between microbial communities.")
    result.add_figure("Beta Diversity (Jaccard PCoA)",
                      plotting.plot_pcoa(jac_pcoa, groups, figures_dir, "pcoa_jaccard.png",
                                         "Beta Diversity (Jaccard PCoA)"),
                      "Presence/absence dissimilarity between microbial communities.")
    result.add_table("alpha_diversity", alpha, run_dir, caption="Per-sample alpha diversity indices.")
    result.add_table("top_taxa_relative_abundance", taxa_table, run_dir,
                     caption="Mean relative abundance (%) of the top 15 features.")
    result.add_table("differential_taxa", da_df, run_dir,
                     caption=f"Differential abundance ({comparison_label}), Welch test + BH FDR.", max_rows=100)
    result.set_insights_input({
        "assay": "16S/ITS amplicon abundance matrix",
        "n_samples": len(counts.columns),
        "n_features": int(counts.shape[0]),
        "groups": dict(group_counts),
        "mean_shannon": round(float(alpha["shannon"].mean()), 3),
        "mean_chao1": round(float(alpha["chao1"].mean()), 2),
        "pcoa_variance": bc_pcoa.get("explained_variance_ratio", []),
        "n_significant_taxa": int(da_df["significant"].sum()),
        "top_taxa": result.data["metrics"]["top_taxa"],
        "quality_flags": result.data["quality_flags"],
        "warnings": result.data["warnings"],
    })
    return result.save(run_dir)


def _kmer_set(seq: str, k: int = 21, step: int = 5) -> set[str]:
    up = seq.upper()
    return {up[i:i + k] for i in range(0, max(0, len(up) - k + 1), step)
            if set(up[i:i + k]) <= set("ACGT")}


def run_assembly_genomics(files: list[dict[str, Any]], run_dir: Path,
                          params: dict[str, Any] | None = None) -> dict[str, Any]:
    """Assembly contiguity, composition and cross-genome k-mer similarity from FASTA."""
    params = params or {}
    run_dir.mkdir(parents=True, exist_ok=True)
    fastas = [f for f in files if f["kind"] == "fasta"]
    if not fastas:
        raise ValueError("No FASTA file found for assembly / genome analysis")
    k = int(params.get("kmer_size") or 21)
    per_genome = []
    kmer_sets: dict[str, set[str]] = {}
    all_contigs = []
    all_gc = []
    top_contigs = []

    for f in fastas:
        path = resolve_input(run_dir, f)
        lengths, gcs = [], []
        total_bases = 0
        base_counts: Counter[str] = Counter()
        seq_chunks = []
        for name, seq in iter_fasta(path):
            length = len(seq)
            lengths.append(length)
            all_contigs.append(length)
            up = seq.upper()
            a, c, g, t = (up.count(b) for b in ("A", "C", "G", "T"))
            for base in ("A", "C", "G", "T", "N"):
                base_counts[base] += up.count(base)
            total_bases += length
            gc = 100.0 * (g + c) / max(1, a + c + g + t)
            gcs.append(gc)
            all_gc.append(gc)
            if length >= 500:
                seq_chunks.append(seq)
            top_contigs.append({"file": f["name"], "contig": name, "length_bp": length, "gc_pct": round(gc, 2)})
        assembly = assembly_n50(lengths)
        n_pct = 100.0 * base_counts["N"] / max(1, total_bases)
        genome_gc = 100.0 * (base_counts["G"] + base_counts["C"]) / max(
            1, base_counts["A"] + base_counts["C"] + base_counts["G"] + base_counts["T"]
        )
        kmers = _kmer_set("".join(seq_chunks)[:5_000_000], k=k)
        kmer_sets[f["name"]] = kmers
        per_genome.append({
            "file": f["name"],
            "contigs": assembly["n_contigs"],
            "total_length_bp": assembly["total_length"],
            "N50_bp": assembly["N50"],
            "L50": assembly["L50"],
            "longest_contig_bp": assembly["longest"],
            "mean_gc_pct": round(float(np.mean(gcs)), 2) if gcs else 0.0,
            "genome_gc_pct": round(genome_gc, 2),
            "N_pct": round(n_pct, 3),
            "distinct_kmers": len(kmers),
        })

    per_genome_df = pd.DataFrame(per_genome).set_index("file")
    top_contigs_df = pd.DataFrame(top_contigs).sort_values("length_bp", ascending=False)
    overall = assembly_n50(all_contigs)
    mean_gc = float(np.mean(all_gc)) if all_gc else 0.0
    max_n = max((row["N_pct"] for row in per_genome), default=0.0)

    result = WorkflowResult("genomics_fasta", "Genome / Assembly Quality & Composition")
    result.add_summary(
        **{
            "FASTA files": len(fastas),
            "Contigs": overall["n_contigs"],
            "Total length (bp)": overall["total_length"],
            "N50 (bp)": overall["N50"],
        }
    )
    result.add_metric(
        per_genome=per_genome,
        overall_assembly=overall,
        mean_gc_pct=round(mean_gc, 2),
        max_ambiguous_N_pct=round(max_n, 3),
        kmer_size=k,
    )
    if overall["n_contigs"] <= 50 and overall["N50"] >= 10000:
        result.add_flag("pass", "Assembly contiguity",
                        f"{overall['n_contigs']} contigs with N50 = {overall['N50']:,} bp — near-complete or high-quality draft.")
    elif overall["n_contigs"] <= 500:
        result.add_flag("info", "Assembly contiguity",
                        f"{overall['n_contigs']} contigs with N50 = {overall['N50']:,} bp — typical draft assembly.")
    else:
        result.add_flag("warn", "Assembly fragmentation",
                        f"{overall['n_contigs']:,} contigs with N50 = {overall['N50']:,} bp — highly fragmented assembly.")
    if max_n > 1:
        result.add_flag("warn", "Ambiguous bases", f"N content up to {max_n:.2f}% in one genome; assembly gaps present.")
    else:
        result.add_flag("pass", "Sequence clarity", f"Ambiguous bases ≤ {max_n:.3f}%.")
    if 30 <= mean_gc <= 65:
        result.add_flag("info", "GC composition", f"Mean GC = {mean_gc:.1f}%, within common bacterial ranges.")
    else:
        result.add_flag("warn", "GC composition", f"Mean GC = {mean_gc:.1f}% is unusual; check for contamination or atypical organism.")

    if len(kmer_sets) >= 2:
        names = list(kmer_sets)
        sim_matrix = pd.DataFrame(index=names, columns=names, dtype=float)
        for a in names:
            for b in names:
                union = len(kmer_sets[a] | kmer_sets[b])
                sim_matrix.loc[a, b] = round(len(kmer_sets[a] & kmer_sets[b]) / union, 5) if union else 0.0
        result.add_metric(kmer_jaccard_similarity=sim_matrix.to_dict(),
                          kmer_similarity_note="k-mer Jaccard is a rough ANI proxy for genome similarity; high values (>0.95) may indicate near-duplicate genomes.")
        result.add_table("genome_kmer_similarity", sim_matrix, run_dir,
                         caption=f"Pairwise {k}-mer Jaccard similarity (rough ANI proxy).")
        max_off = max(float(sim_matrix.loc[a, b]) for i, a in enumerate(names) for j, b in enumerate(names) if i < j)
        if max_off > 0.95:
            result.add_flag("warn", "Possible duplicate genomes",
                            f"Two inputs share {k}-mer Jaccard = {max_off:.3f}; may be near-identical strains or redundant files.")

    figures_dir = run_dir / "figures"
    result.add_figure("Contig Length & GC Distribution",
                      plotting.plot_gc_length_hist(all_contigs, all_gc, figures_dir),
                      "Distribution of contig lengths (log scale) and GC content.")
    result.add_table("assembly_summary", per_genome_df, run_dir,
                     caption="Per-file assembly contiguity and composition statistics.")
    result.add_table("largest_contigs", top_contigs_df.head(50), run_dir,
                     caption="50 largest contigs across all FASTA files.", max_rows=50)
    result.set_insights_input({
        "assay": "Genome / assembly FASTA",
        "n_files": len(fastas),
        "n_contigs": overall["n_contigs"],
        "total_length_bp": overall["total_length"],
        "N50_bp": overall["N50"],
        "mean_gc_pct": round(mean_gc, 2),
        "max_N_pct": round(max_n, 3),
        "quality_flags": result.data["quality_flags"],
        "warnings": result.data["warnings"],
    })
    return result.save(run_dir)
