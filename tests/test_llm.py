"""Tests for deterministic planning, JSON extraction and interpretation guardrails."""
from __future__ import annotations

from app.core.ingest import build_manifest
from app.llm.heuristics import heuristic_interpret, heuristic_recommend
from app.llm.ollama import _extract_json, OllamaClient
from app.llm.planner import recommend_workflows


def test_extract_json():
    assert _extract_json('```json\n{"a": 1}\n```') == {"a": 1}
    assert _extract_json('Here is the result: {"workflow": "dna_vcf",} thanks') == {"workflow": "dna_vcf"}
    assert _extract_json("<think>reasoning</think>{\"ok\": true}") == {"ok": True}
    assert _extract_json("no json here") is None


def test_heuristic_interpret_grounded():
    res = {
        "title": "Demo",
        "summary": {"Samples": 4, "Significant": 12},
        "metrics": {},
        "quality_flags": [{"severity": "warn", "check": "Depth", "message": "Uneven depth"}],
        "warnings": [],
    }
    out = heuristic_interpret(res, "rnaseq_de")
    assert out["quality_verdict"] == "REVIEW"
    assert any("Samples: 4" in f for f in out["key_findings"])
    assert len(out["recommended_next_steps"]) >= 3


def test_planner_without_ollama(tmp_path):
    f = tmp_path / "counts.csv"
    f.write_text("gene,s1,s2,s3\nG1,3,4,5\nG2,9,8,7\n", encoding="utf-8")
    manifest = build_manifest(tmp_path, [("counts.csv", f)])
    client = OllamaClient(host="http://127.0.0.1:1", timeout=1)
    plan = recommend_workflows(manifest, client)
    assert plan["primary_workflow"] == "rnaseq_de"
    assert plan["source"] == "deterministic_heuristic"
    assert heuristic_recommend(manifest)["primary_workflow"] == "rnaseq_de"
