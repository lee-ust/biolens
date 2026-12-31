"""DNA-seq / variant analysis from VCF files."""
from __future__ import annotations

import re
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from app.core import plotting
from app.core.parsers import iter_vcf, resolve_input
from app.workflows.base import WorkflowResult

TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}


def _classify_variant(ref: str, alt: str) -> str:
    r, a = ref.upper(), alt.upper()
    if "," in a:
        return "multi_allelic"
    if len(r) == 1 and len(a) == 1:
        if r == a:
            return "other"
        return "snv"
    if len(r) > len(a) and a.startswith(r[:1]) or (len(r) > 1 and len(a) == 1):
        return "deletion"
    if len(a) > len(r) and r.startswith(a[:1]) or (len(a) > 1 and len(r) == 1):
        return "insertion"
    if len(r) == len(a) and len(r) > 1:
        return "mnp"
    return "other"


def _parse_info(info: str) -> dict[str, str]:
    out = {}
    for token in info.split(";"):
        if "=" in token:
            k, v = token.split("=", 1)
            out[k] = v
        elif token:
            out[token] = "1"
    return out


def run_vcf_analysis(files: list[dict[str, Any]], run_dir: Path,
                     params: dict[str, Any] | None = None) -> dict[str, Any]:
    """Summarize and QC genetic variants from one or more VCF files."""
    params = params or {}
    run_dir.mkdir(parents=True, exist_ok=True)
    vcfs = [f for f in files if f["kind"] == "vcf"]
    if not vcfs:
        raise ValueError("No VCF file found for variant analysis")
    vcfs.sort(key=lambda f: f["size_bytes"], reverse=True)
    chosen = vcfs[0]
    path = resolve_input(run_dir, chosen)

    headers, records = iter_vcf(path)
    samples: list[str] = []
    contig_header: dict[str, int] = {}
    for line in headers:
        if line.startswith("#CHROM"):
            samples = line.split("\t")[9:]
        elif line.startswith("##contig="):
            m = re.search(r"ID=([^,>]+).*length=(\d+)", line)
            if m:
                contig_header[m.group(1)] = int(m.group(2))

    rows = []
    classes: Counter[str] = Counter()
    filters: Counter[str] = Counter()
    per_chrom: Counter[str] = Counter()
    quals: list[float] = []
    afs: list[float] = []
    depths: list[float] = []
    transitions = transitions_count = 0
    het = hom_ref = hom_alt = 0
    max_rows = int(params.get("max_variants", 100000))

    for idx, rec in enumerate(records):
        if idx >= max_rows:
            break
        if len(rec) < 8:
            continue
        chrom, pos, vid, ref, alt, qual, flt, info = rec[:8]
        kind = _classify_variant(ref, alt)
        classes[kind] += 1
        filters[flt] += 1
        per_chrom[chrom] += 1
        try:
            q = float(qual) if qual not in (".", "") else np.nan
        except ValueError:
            q = np.nan
        if np.isfinite(q):
            quals.append(q)
        info_dict = _parse_info(info)
        af = np.nan
        for af_key in ("AF", "MAF"):
            if af_key in info_dict:
                try:
                    af = float(info_dict[af_key].split(",")[0])
                except ValueError:
                    pass
                break
        if np.isfinite(af):
            afs.append(af)
        dp = info_dict.get("DP")
        if dp:
            try:
                depths.append(float(dp))
            except ValueError:
                pass
        if kind == "snv" and (ref.upper(), alt.upper()) in TRANSITIONS:
            transitions += 1
        if kind == "snv":
            transitions_count += 1
        if len(rec) > 9:
            for sample_field in rec[9:]:
                gt = sample_field.split(":")[0]
                if gt in ("0/1", "1/0", "0|1", "1|0"):
                    het += 1
                elif gt in ("1/1", "1|1"):
                    hom_alt += 1
                elif gt in ("0/0", "0|0"):
                    hom_ref += 1
        if idx < 200:
            rows.append({
                "chrom": chrom, "pos": int(pos) if pos.isdigit() else pos,
                "id": vid, "ref": ref, "alt": alt, "qual": q,
                "filter": flt, "class": kind,
                "AF": af if np.isfinite(af) else "",
                "DP": dp or "",
            })

    total = sum(classes.values())
    tv = transitions
    ti = transitions_count - tv
    ti_tv = (ti / tv) if tv > 0 else float("nan")
    pass_pct = 100.0 * filters.get("PASS", 0) / max(1, total)
    mean_q = float(np.mean(quals)) if quals else 0.0
    q30_pct = 100.0 * sum(1 for q in quals if q >= 30) / max(1, len(quals))

    stats = {
        "total_variants": total,
        "snv": classes.get("snv", 0),
        "insertion": classes.get("insertion", 0),
        "deletion": classes.get("deletion", 0),
        "mnp": classes.get("mnp", 0),
        "multi_allelic": classes.get("multi_allelic", 0),
        "other": classes.get("other", 0) + classes.get("multi_allelic", 0),
        "pass_pct": round(pass_pct, 2),
        "mean_qual": round(mean_q, 2),
        "q30_pct": round(q30_pct, 2),
        "ti_tv_ratio": round(ti_tv, 3) if np.isfinite(ti_tv) else None,
        "transitions": ti,
        "transversions": tv,
        "n_samples": len(samples),
        "sample_names": samples[:20],
        "het_calls": het,
        "hom_alt_calls": hom_alt,
        "hom_ref_calls": hom_ref,
        "het_hom_alt_ratio": round(het / hom_alt, 3) if hom_alt else None,
        "mean_depth": round(float(np.mean(depths)), 2) if depths else None,
        "per_chromosome": dict(per_chrom),
        "filter_counts": dict(filters),
        "af_bins": dict(sorted(Counter(
            f"{int(min(0.999, af) * 10) / 10:.1f}-{(int(min(0.999, af) * 10) + 1) / 10:.1f}"
            for af in afs
        ).items())),
    }

    result = WorkflowResult("dna_vcf", "DNA-seq Variant Analysis (VCF)")
    result.add_summary(
        **{
            "Variants": total,
            "SNVs": stats["snv"],
            "Indels": stats["insertion"] + stats["deletion"],
            "Ti/Tv": stats["ti_tv_ratio"] if stats["ti_tv_ratio"] is not None else "N/A",
        }
    )
    result.add_metric(**stats)
    result.add_metric(vcf_file=chosen["name"], contigs_in_header=len(contig_header),
                      header_reference_length_bp=sum(contig_header.values()))

    if total == 0:
        result.add_flag("fail", "Empty VCF", "No variant records were found in the VCF.")
    else:
        result.add_flag("pass", "Variant records", f"{total:,} parsed variant records from {chosen['name']}.")
    if quals and q30_pct < 80:
        result.add_flag("warn", "Variant quality", f"Only {q30_pct:.1f}% of variants have QUAL ≥ 30; apply hard filtering.")
    elif quals:
        result.add_flag("pass", "Variant quality", f"{q30_pct:.1f}% of variants have QUAL ≥ 30 (mean Q {mean_q:.1f}).")
    if pass_pct < 80 and "PASS" in filters:
        result.add_flag("warn", "Filter flags", f"Only {pass_pct:.1f}% of records are marked PASS.")
    if stats["ti_tv_ratio"] is not None:
        if 2.0 <= stats["ti_tv_ratio"] <= 2.2:
            result.add_flag("pass", "Ti/Tv ratio",
                            f"Ti/Tv = {stats['ti_tv_ratio']:.2f}, consistent with whole-genome germline variation.")
        elif stats["ti_tv_ratio"] >= 3.0:
            result.add_flag("info", "Ti/Tv ratio",
                            f"Ti/Tv = {stats['ti_tv_ratio']:.2f}, elevated — typical of exome/targeted panels or coding regions.")
        else:
            result.add_flag("warn", "Ti/Tv ratio",
                            f"Ti/Tv = {stats['ti_tv_ratio']:.2f}, outside typical ranges; possible artifacts or non-standard calls.")
    if stats["het_hom_alt_ratio"] is not None and not (1.5 <= stats["het_hom_alt_ratio"] <= 2.5):
        result.add_flag("info", "Het/Hom ratio",
                        f"Het/Hom-alt = {stats['het_hom_alt_ratio']:.2f}; very high values suggest contamination, low coverage or inbreeding.")

    figures_dir = run_dir / "figures"
    result.add_figure("Variant Classes & Contig Distribution",
                      plotting.plot_vcf_summary(stats, figures_dir),
                      "Counts by variant class and by chromosome/contig.")
    chrom_df = pd.DataFrame({"chromosome": list(per_chrom.keys()), "variants": list(per_chrom.values())})
    chrom_df["pct"] = (100.0 * chrom_df["variants"] / max(1, total)).round(2)
    chrom_df = chrom_df.sort_values("variants", ascending=False)
    result.add_table("variants_by_contig", chrom_df.set_index("chromosome"), run_dir,
                     caption="Variant counts per chromosome / contig.")
    result.add_table("variant_preview", pd.DataFrame(rows), run_dir,
                     caption="First 200 variant records (full VCF remains in inputs).", max_rows=60)
    result.set_insights_input({
        "assay": "DNA-seq variant calls (VCF)",
        "total_variants": total,
        "snv": stats["snv"],
        "insertion": stats["insertion"],
        "deletion": stats["deletion"],
        "ti_tv_ratio": stats["ti_tv_ratio"],
        "pass_pct": stats["pass_pct"],
        "mean_qual": stats["mean_qual"],
        "n_samples": stats["n_samples"],
        "het_hom_alt_ratio": stats["het_hom_alt_ratio"],
        "quality_flags": result.data["quality_flags"],
        "warnings": result.data["warnings"],
    })
    return result.save(run_dir)
