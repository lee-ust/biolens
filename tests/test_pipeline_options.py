"""Tests for pipeline options, plan reuse, provenance and guarded bridges."""
from __future__ import annotations

import json
import argparse
from pathlib import Path

import pandas as pd

from app.llm.heuristics import heuristic_interpret
from app.llm.ollama import OllamaClient
from app.pipeline.cli_step import cmd_finalize, cmd_plan
from app.report.html_report import build_html_report
from app.report.pdf_report import build_pdf_report
from app.workflows.r_bridge import run_r_crosscheck
from examples.generate_demo import ensure_demo_data


def _stub_run(tmp_path: Path):
    demo = ensure_demo_data("rnaseq", tmp_path / "demo")
    run_dir = tmp_path / "run"
    (run_dir / "inputs").mkdir(parents=True)
    staged = []
    for p in sorted(demo.glob("*")):
        if p.is_file():
            dest = run_dir / "inputs" / p.name
            dest.write_bytes(p.read_bytes())
            staged.append((p.name, dest))
    from app.core.ingest import build_manifest
    manifest = build_manifest(run_dir, staged)
    return run_dir, manifest


def test_disabled_ollama_client():
    client = OllamaClient(disabled=True)
    assert client.is_available() is False
    assert client.generate("hello") is None
    assert client.list_models() == []


def test_plan_reuse_and_finalize(tmp_path):
    run_dir, _ = _stub_run(tmp_path)
    inspect_plan = {
        "primary_workflow": "rnaseq_de",
        "workflows": ["rnaseq_de"],
        "rationale": "multi-pass decision",
        "confidence": 0.9,
        "source": "majority_of_3_plus_synthesis",
        "llm_passes": 4,
        "params": {"min_count": 10},
    }
    cfg = {
        "run_dir": str(run_dir).replace("\\", "/"),
        "workflows": ["rnaseq_de"],
        "user_workflow": "auto",
        "inspect_plan": inspect_plan,
        "llm_options": {"consult_llm": False, "llm_passes": 3},
    }
    (run_dir / "pipeline_config.json").write_text(json.dumps(cfg), encoding="utf-8")
    cmd_plan(argparse.Namespace(run_dir=str(run_dir), user_workflow="auto"))
    plan = json.loads((run_dir / "plan.json").read_text(encoding="utf-8"))
    assert plan.get("plan_reused") is True
    assert plan["workflows"] == ["rnaseq_de"]
    assert plan["rationale"] == "multi-pass decision"

    cmd_finalize(argparse.Namespace(run_dir=str(run_dir)))
    assert (run_dir / "done.flag").read_text(encoding="utf-8").strip() == "ok"


def test_pdf_includes_engine_and_per_workflow_insight(tmp_path):
    run_dir, manifest = _stub_run(tmp_path)
    from app.llm.heuristics import heuristic_recommend
    from app.pipeline.cli_step import DISPATCH
    plan = heuristic_recommend(manifest)
    result = DISPATCH["rnaseq_de"](manifest["files"], run_dir)
    insight = heuristic_interpret(result, "rnaseq_de")
    report_data = {
        "run_id": "test_provenance",
        "generated_at": "2026-01-01 00:00:00",
        "manifest": manifest,
        "plan": plan,
        "results": [result],
        "interpretation": {
            "model": "qwen3.5:4b",
            "primary_insights": insight,
            "insights_by_workflow": {"rnaseq_de": insight},
        },
    }
    (run_dir / "engine.json").write_text(json.dumps({"engine": "snakemake"}), encoding="utf-8")
    html = build_html_report(report_data, run_dir)
    pdf = build_pdf_report(report_data, run_dir)
    assert html.exists() and pdf.exists()
    assert pdf.read_bytes()[:4] == b"%PDF"
    assert "snakemake" in html.read_text(encoding="utf-8")


def test_r_bridge_single_group_guard(tmp_path):
    df = pd.DataFrame({"s1": [1, 2, 3], "s2": [4, 5, 6]}, index=["g1", "g2", "g3"])
    assert run_r_crosscheck(df, {"s1": "control", "s2": "control"}, tmp_path) is None


def test_api_history_and_progress(tmp_path, monkeypatch):
    from fastapi.testclient import TestClient
    from app import config
    from app.core import runner
    from app.main import app
    monkeypatch.setattr(config, "RUNS_DIR", tmp_path, raising=False)
    monkeypatch.setattr(runner, "RUNS_DIR", tmp_path, raising=False)
    run = tmp_path / "run_test_001"
    (run / "inputs").mkdir(parents=True)
    (run / "inputs" / "a.csv").write_text("x\n1\n", encoding="utf-8")
    (run / "status.json").write_text(
        json.dumps({"run_id": run.name, "status": "completed", "progress": 95}), encoding="utf-8"
    )
    client = TestClient(app)
    resp = client.get("/api/runs")
    assert resp.status_code == 200
    entries = resp.json()["runs"]
    assert len(entries) == 1
    assert entries[0]["n_files"] == 1
    assert entries[0]["progress"] == 100
