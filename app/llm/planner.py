"""LLM-assisted workflow planning with self-consistency voting."""
from __future__ import annotations

from typing import Any

from app.llm.heuristics import WORKFLOW_CATALOG, filter_workflows, heuristic_recommend
from app.llm.ollama import OllamaClient

SYSTEM_PROMPT = (
    "You are a senior bioinformatics pipeline architect. Given an inventory of uploaded files "
    "and their sniffed content statistics, choose the most appropriate analysis workflow(s) "
    "from the allowed catalog. Be conservative: do not claim a file is RNA-seq if it looks like "
    "an amplicon/16S table or generic measurements. Return ONLY valid JSON."
)


def recommend_workflows(manifest: dict[str, Any], client: OllamaClient | None = None,
                        user_workflow: str | None = None,
                        n_passes: int | None = None) -> dict[str, Any]:
    """Return workflow plan; user override wins, LLM consults with heuristic grounding."""
    baseline = heuristic_recommend(manifest)
    if user_workflow and user_workflow in WORKFLOW_CATALOG:
        baseline["primary_workflow"] = user_workflow
        baseline["workflows"] = list(dict.fromkeys([user_workflow] + [
            w for w in baseline["workflows"] if w != user_workflow
        ]))
        baseline["user_override"] = True
        baseline["source"] = "user_override"
        return baseline

    client = client or OllamaClient()
    if not client.is_available():
        return baseline

    compact_files = []
    for f in manifest.get("files", []):
        compact_files.append({
            "name": f["name"],
            "kind": f["kind"],
            "size_bytes": f["size_bytes"],
            "n_records": f.get("n_records"),
            "n_columns": f.get("n_columns"),
            "header": (f.get("header") or [])[:15],
            "sample_lines": (f.get("sample_lines") or [])[:3],
        })
    catalog_text = "\n".join(
        f"- {key}: {val['name']} — {val['inputs']}" for key, val in WORKFLOW_CATALOG.items()
    )
    prompt = (
        f"AVAILABLE WORKFLOWS:\n{catalog_text}\n\n"
        f"UPLOADED FILES:\n{compact_files}\n\n"
        f"HEURISTIC BASELINE: {baseline}\n\n"
        "Task: decide the primary workflow and ALL applicable secondary workflows to run. "
        "Return JSON with keys: primary_workflow (string from catalog), workflows (list of strings "
        "from catalog), rationale (1-2 sentences), confidence (0-1 float), "
        "params (object with optional min_count, lfc_threshold, kmer_size)."
    )
    llm_plan = client.self_consistency(
        prompt, system=SYSTEM_PROMPT, n_passes=n_passes or 3,
        required=["primary_workflow", "workflows"],
        vote_keys=["primary_workflow"],
        synthesis=True,
    )
    if not llm_plan:
        return baseline

    valid_ids = set(WORKFLOW_CATALOG)
    primary = str(llm_plan.get("primary_workflow", "")).strip().lower()
    raw_llm = llm_plan.get("workflows", [])
    raw_llm = raw_llm if isinstance(raw_llm, list) else [raw_llm]
    llm_workflows = [str(w).strip().lower() for w in raw_llm if str(w).strip().lower() in valid_ids]
    if primary not in valid_ids:
        primary = baseline["primary_workflow"]
    # Ground the LLM's choices in the actual detected file kinds: e.g. an LLM may
    # not route a plain CSV to RNA-seq when no omics matrix exists.
    workflows = filter_workflows([primary] + llm_workflows, manifest)
    if primary not in workflows:
        primary = baseline["primary_workflow"]
        workflows = list(dict.fromkeys([primary] + workflows))
    # Always ensure file-type mandated workflows are included (FASTQ/VCF/FASTA must not be skipped)
    for f in manifest.get("files", []):
        mapping = {"fastq": "fastq_qc", "vcf": "dna_vcf", "fasta": "genomics_fasta"}
        required = mapping.get(f["kind"])
        if required and required not in workflows:
            workflows.append(required)
    workflows = filter_workflows(workflows, manifest) or list(baseline["workflows"])
    if primary not in workflows:
        primary = baseline["primary_workflow"]
    try:
        confidence = float(llm_plan.get("confidence", 0.7))
        confidence = max(0.0, min(1.0, confidence))
    except (TypeError, ValueError):
        confidence = 0.7
    raw_params = llm_plan.get("params") if isinstance(llm_plan.get("params"), dict) else {}
    params: dict[str, Any] = {}
    for key in ("min_count", "lfc_threshold", "kmer_size"):
        val = raw_params.get(key)
        if val is None:
            continue
        try:
            params[key] = int(val) if key != "lfc_threshold" else float(val)
        except (TypeError, ValueError):
            continue
    return {
        "primary_workflow": primary,
        "workflows": workflows,
        "rationale": str(llm_plan.get("rationale", baseline["rationale"]))[:600],
        "confidence": round(confidence, 2),
        "params": params,
        "source": str(llm_plan.get("_consensus", "llm")),
        "llm_passes": llm_plan.get("_passes", 0),
        "llm_model": llm_plan.get("_model"),
        "baseline_heuristic": baseline["primary_workflow"],
        "detected_kinds": baseline["detected_kinds"],
    }
