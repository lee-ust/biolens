"""CLI entrypoint invoked by Snakemake rules (and by direct fallback execution)."""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Any

# Ensure project root is importable regardless of cwd
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from app.llm.interpreter import interpret_result
from app.llm.ollama import OllamaClient
from app.llm.planner import recommend_workflows
from app.report.html_report import build_html_report
from app.report.pdf_report import build_pdf_report
from app.workflows.dnaseq import run_vcf_analysis
from app.workflows.generic import run_generic_table
from app.workflows.microbiome import run_amplicon_analysis, run_assembly_genomics
from app.workflows.r_bridge import run_r_crosscheck
from app.workflows.rnaseq import run_fastq_qc, run_rnaseq_counts


def _append_log(run_dir: Path, stage: str, message: str, status: str = "running") -> None:
    """Append a stage event without clobbering RunManager's overall status.json."""
    entry = {"stage": stage, "status": status, "message": message, "ts": time.time()}
    with (run_dir / "stages.jsonl").open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(entry, ensure_ascii=False) + "\n")


def _load_manifest(run_dir: Path) -> dict[str, Any]:
    return json.loads((run_dir / "inputs" / "manifest.json").read_text(encoding="utf-8"))


def _pipeline_config(run_dir: Path) -> dict[str, Any]:
    path = run_dir / "pipeline_config.json"
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}


def _llm_options(run_dir: Path) -> dict[str, Any]:
    return _pipeline_config(run_dir).get("llm_options") or {}


def _client(run_dir: Path) -> OllamaClient:
    opts = _llm_options(run_dir)
    return OllamaClient(model=opts.get("llm_model") or None,
                        disabled=not bool(opts.get("consult_llm", True)))


def cmd_plan(args: argparse.Namespace) -> None:
    run_dir = Path(args.run_dir)
    _append_log(run_dir, "plan", "Consulting workflow planner", "running")
    manifest = _load_manifest(run_dir)
    config = _pipeline_config(run_dir)
    opts = config.get("llm_options") or {}
    passes = max(1, min(5, int(opts.get("llm_passes", 3) or 3)))
    user_choice = args.user_workflow if args.user_workflow and args.user_workflow != "auto" else None
    inspect_plan = config.get("inspect_plan")
    reusable = (
        isinstance(inspect_plan, dict)
        and user_choice is None
        and int(inspect_plan.get("llm_passes", 0) or 0) >= 3
        and str(inspect_plan.get("source", "")).startswith("majority")
    )
    if reusable:
        plan = dict(inspect_plan)
        plan["plan_reused"] = True
        _append_log(run_dir, "plan", "Reusing inspected multi-pass LLM plan", "running")
    else:
        plan = recommend_workflows(manifest, _client(run_dir), user_choice, n_passes=passes)
    configured = config.get("workflows", [])
    if configured:
        # Keep the Snakemake DAG authoritative: every file-type-mandated workflow runs.
        # Record the LLM's own view separately for transparency.
        plan["llm_workflows"] = plan["workflows"]
        plan["workflows"] = list(configured)
    else:
        plan["workflows"] = [w for w in plan["workflows"]
                             if w != "generic_table" or len(plan["workflows"]) == 1]
    (run_dir / "plan.json").write_text(json.dumps(plan, indent=2, ensure_ascii=False), encoding="utf-8")
    _append_log(run_dir, "plan", f"Selected: {', '.join(plan['workflows'])}", "completed")


DISPATCH = {
    "rnaseq_de": run_rnaseq_counts,
    "fastq_qc": run_fastq_qc,
    "dna_vcf": run_vcf_analysis,
    "amplicon": run_amplicon_analysis,
    "genomics_fasta": run_assembly_genomics,
    "generic_table": run_generic_table,
}


def cmd_analyze(args: argparse.Namespace) -> None:
    run_dir = Path(args.run_dir)
    workflow = args.workflow
    out_dir = run_dir / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_file = out_dir / f"{workflow}.json"
    _append_log(run_dir, f"analysis:{workflow}", f"Running {workflow}", "running")
    manifest = _load_manifest(run_dir)
    plan = json.loads((run_dir / "plan.json").read_text(encoding="utf-8"))
    params = dict(plan.get("params") or {})
    params.update(json.loads((run_dir / "user_params.json").read_text(encoding="utf-8")))
    started = time.time()
    try:
        result = DISPATCH[workflow](manifest["files"], run_dir, params)
        # Optional R cross-validation for count/abundance matrices
        if workflow in ("rnaseq_de", "amplicon"):
            candidates = [f for f in manifest["files"] if f["kind"] in ("numeric_matrix", "table")]
            if candidates:
                from app.core.parsers import read_count_matrix, resolve_input
                chosen = sorted(candidates, key=lambda f: f["size_bytes"], reverse=True)[0]
                try:
                    p = resolve_input(run_dir, chosen)
                    mat, _ = read_count_matrix(p, chosen.get("delimiter"))
                    r_out = run_r_crosscheck(mat, result.get("metrics", {}).get("group_assignments", {}), run_dir)
                    if r_out:
                        result["metrics"]["r_crosscheck"] = r_out
                except Exception:  # noqa: BLE001
                    pass
        result["runtime_seconds"] = round(time.time() - started, 2)
        result["generated_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
        out_file.write_text(json.dumps(result, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
        _append_log(run_dir, f"analysis:{workflow}",
                    f"Completed {workflow} in {result['runtime_seconds']}s", "completed")
    except Exception as exc:  # noqa: BLE001
        error_payload = {"workflow": workflow, "title": workflow, "error": str(exc),
                         "summary": {}, "metrics": {}, "tables": [], "figures": [], "quality_flags": []}
        out_file.write_text(json.dumps(error_payload, indent=2, ensure_ascii=False), encoding="utf-8")
        _append_log(run_dir, f"analysis:{workflow}", f"Failed: {exc}", "failed")
        raise


def cmd_interpret(args: argparse.Namespace) -> None:
    run_dir = Path(args.run_dir)
    _append_log(run_dir, "interpret", "Generating AI-assisted interpretation", "running")
    plan = json.loads((run_dir / "plan.json").read_text(encoding="utf-8"))
    results = []
    for wf in plan["workflows"]:
        f = run_dir / "results" / f"{wf}.json"
        if f.exists():
            results.append(json.loads(f.read_text(encoding="utf-8")))
    client = _client(run_dir)
    opts = _llm_options(run_dir)
    primary_passes = max(1, min(5, int(opts.get("llm_passes", 3) or 3)))
    insights_by_workflow = {}
    for res in results:
        if "error" in res:
            continue
        # Focus the multi-pass accuracy budget on the primary workflow;
        # secondary workflows still receive a grounded single-pass LLM review.
        passes = primary_passes if res["workflow"] == plan["primary_workflow"] else 1
        _append_log(run_dir, f"interpret:{res['workflow']}",
                    f"Interpreting {res['workflow']} ({passes} pass{'es' if passes > 1 else ''})", "running")
        insights_by_workflow[res["workflow"]] = interpret_result(
            res, res["workflow"], client, n_passes=passes
        )
        _append_log(run_dir, f"interpret:{res['workflow']}",
                    f"Interpreted {res['workflow']}", "completed")
    payload = {
        "primary_workflow": plan["primary_workflow"],
        "model": client.model,
        "ollama_used": client.is_available(),
        "insights_by_workflow": insights_by_workflow,
        "primary_insights": insights_by_workflow.get(plan["primary_workflow"]) or (
            next(iter(insights_by_workflow.values())) if insights_by_workflow else {}
        ),
    }
    (run_dir / "interpretation.json").write_text(
        json.dumps(payload, indent=2, ensure_ascii=False, default=str), encoding="utf-8"
    )
    _append_log(run_dir, "interpret", "Interpretation ready", "completed")


def cmd_report(args: argparse.Namespace) -> None:
    run_dir = Path(args.run_dir)
    _append_log(run_dir, "report", "Rendering HTML and PDF report", "running")
    manifest = _load_manifest(run_dir)
    plan = json.loads((run_dir / "plan.json").read_text(encoding="utf-8"))
    results = []
    for wf in plan["workflows"]:
        f = run_dir / "results" / f"{wf}.json"
        if f.exists():
            results.append(json.loads(f.read_text(encoding="utf-8")))
    interp = json.loads((run_dir / "interpretation.json").read_text(encoding="utf-8"))
    report_data = {
        "run_id": run_dir.name,
        "generated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "manifest": manifest,
        "plan": plan,
        "results": results,
        "interpretation": interp,
    }
    (run_dir / "report_data.json").write_text(
        json.dumps(report_data, indent=2, ensure_ascii=False, default=str), encoding="utf-8"
    )
    html_path = build_html_report(report_data, run_dir)
    pdf_path = build_pdf_report(report_data, run_dir)
    _append_log(run_dir, "report", f"Report ready ({html_path.name}, {pdf_path.name})", "completed")


def cmd_finalize(args: argparse.Namespace) -> None:
    """Portable finalization step (avoids shell redirection differences on Windows)."""
    run_dir = Path(args.run_dir)
    (run_dir / "done.flag").write_text("ok\n", encoding="utf-8")
    _append_log(run_dir, "finalize", "Pipeline finished", "completed")


def cmd_run(args: argparse.Namespace) -> None:
    """Direct (non-Snakemake) execution fallback."""
    run_dir = Path(args.run_dir)
    ns = argparse.Namespace(run_dir=args.run_dir, user_workflow=args.user_workflow)
    cmd_plan(ns)
    plan = json.loads((run_dir / "plan.json").read_text(encoding="utf-8"))
    for wf in plan["workflows"]:
        cmd_analyze(argparse.Namespace(run_dir=args.run_dir, workflow=wf))
    cmd_interpret(ns)
    cmd_report(ns)
    cmd_finalize(ns)
    _append_log(run_dir, "completed", "All analysis steps finished", "completed")


def main() -> None:
    parser = argparse.ArgumentParser(description="BioLens Snakemake pipeline step runner")
    sub = parser.add_subparsers(dest="command", required=True)
    for name in ("plan", "interpret", "report", "finalize", "run"):
        p = sub.add_parser(name)
        p.add_argument("--run-dir", required=True)
        p.add_argument("--user-workflow", default="auto")
    pa = sub.add_parser("analyze")
    pa.add_argument("--run-dir", required=True)
    pa.add_argument("--workflow", required=True)
    args = parser.parse_args()
    {"plan": cmd_plan, "analyze": cmd_analyze, "interpret": cmd_interpret,
     "report": cmd_report, "finalize": cmd_finalize, "run": cmd_run}[args.command](args)


if __name__ == "__main__":
    main()
