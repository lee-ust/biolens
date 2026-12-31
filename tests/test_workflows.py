"""End-to-end tests for all analysis workflows and PDF report generation."""
from __future__ import annotations

import json

from app.core.ingest import build_manifest
from app.llm.heuristics import heuristic_interpret, heuristic_recommend
from app.pipeline.cli_step import DISPATCH
from app.report.html_report import build_html_report
from app.report.pdf_report import build_pdf_report
from examples.generate_demo import ensure_demo_data


def _manifest_from(demo_dir, run_dir):
    staged = []
    for p in sorted(demo_dir.rglob("*")):
        if p.is_file():
            rel = str(p.relative_to(demo_dir))
            dest = run_dir / "inputs" / rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(p.read_bytes())
            staged.append((rel, dest))
    return build_manifest(run_dir, staged)


def test_all_demo_workflows(tmp_path):
    demo = ensure_demo_data("multi", tmp_path / "demo")
    run_dir = tmp_path / "run"
    manifest = _manifest_from(demo, run_dir)
    plan = heuristic_recommend(manifest)
    assert "fastq_qc" in plan["workflows"]
    assert "dna_vcf" in plan["workflows"]
    assert "genomics_fasta" in plan["workflows"]
    assert "rnaseq_de" in plan["workflows"]

    results = []
    for wf in plan["workflows"]:
        result = DISPATCH[wf](manifest["files"], run_dir)
        assert "summary" in result and result["summary"], wf
        assert "quality_flags" in result and result["quality_flags"], wf
        assert "tables" in result and result["tables"], wf
        for fig in result["figures"]:
            assert (run_dir / fig["path"]).exists(), fig["path"]
        results.append(result)

    de = next(r for r in results if r["workflow"] == "rnaseq_de")
    assert de["metrics"]["n_significant"] > 10  # synthetic DE signal recovered

    report_data = {
        "run_id": "test_run",
        "generated_at": "2026-01-01 00:00:00",
        "manifest": manifest,
        "plan": plan,
        "results": results,
        "interpretation": {
            "model": None,
            "primary_insights": heuristic_interpret(de, "rnaseq_de"),
            "insights_by_workflow": {r["workflow"]: heuristic_interpret(r, r["workflow"]) for r in results},
        },
    }
    html = build_html_report(report_data, run_dir)
    pdf = build_pdf_report(report_data, run_dir)
    assert html.exists() and html.stat().st_size > 5000
    assert pdf.exists() and pdf.read_bytes()[:4] == b"%PDF"


def test_amplicon_workflow(tmp_path):
    demo = ensure_demo_data("amplicon", tmp_path / "demo16s")
    run_dir = tmp_path / "run16s"
    manifest = _manifest_from(demo, run_dir)
    plan = heuristic_recommend(manifest)
    assert plan["primary_workflow"] == "amplicon"
    res = DISPATCH["amplicon"](manifest["files"], run_dir)
    assert res["metrics"]["n_samples"] == 6
    assert res["metrics"]["n_features"] == 120
    assert len(res["figures"]) >= 3
