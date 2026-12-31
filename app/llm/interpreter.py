"""Multi-pass LLM interpretation grounded in computed statistics."""
from __future__ import annotations

import json
from typing import Any

from app.llm.heuristics import heuristic_interpret
from app.llm.ollama import OllamaClient

SYSTEM_PROMPT = (
    "You are a careful bioinformatics analyst advising a researcher. "
    "Ground every numerical claim strictly in the provided COMPUTED RESULTS. "
    "Never invent p-values, gene names, percentages, or pathway names that are not present. "
    "Be explicit about uncertainty and experimental-design limitations. "
    "Recommend concrete, real, widely used tools/commands for next steps. "
    "Output ONLY a single valid JSON object."
)


def interpret_result(result: dict[str, Any], workflow: str,
                     client: OllamaClient | None = None,
                     n_passes: int | None = None) -> dict[str, Any]:
    """Produce structured insights via self-consistent LLM + deterministic guardrails."""
    fallback = heuristic_interpret(result, workflow)
    client = client or OllamaClient()
    if not client.is_available():
        return fallback

    facts = {
        "title": result.get("title"),
        "summary": result.get("summary"),
        "metrics": result.get("metrics"),
        "quality_flags": result.get("quality_flags"),
        "warnings": result.get("warnings"),
        "tables": [{"title": t["title"], "n_total": t["n_total"], "columns": t["columns"]}
                   for t in result.get("tables", [])],
        "figures": [f["title"] for f in result.get("figures", [])],
    }
    facts_json = json.dumps(facts, ensure_ascii=False, default=str)[:14000]
    prompt = (
        f"COMPUTED RESULTS (authoritative facts):\n{facts_json}\n\n"
        "Produce a JSON object with EXACTLY these keys:\n"
        "  \"executive_summary\": string (3-4 sentences, reference exact numbers),\n"
        "  \"quality_verdict\": one of \"PASS\", \"REVIEW\", \"FAIL\",\n"
        "  \"key_findings\": array of 3-6 concise strings citing exact computed values,\n"
        "  \"biological_interpretation\": string (what the pattern may mean biologically; "
        "explicitly state when the data are insufficient for biological claims),\n"
        "  \"recommended_next_steps\": array of objects with keys "
        "\"priority\" (\"high\"|\"medium\"|\"low\"), \"action\", \"tool\", \"reason\" (3-5 items),\n"
        "  \"caveats_and_risks\": array of 2-5 strings.\n\n"
        "Rules: quality_verdict must agree with the quality_flags (any fail -> FAIL; any warn -> REVIEW). "
        "Do not hallucinate identifiers or statistics. Do not suggest installing cloud services."
    )
    interpretation = client.self_consistency(
        prompt, system=SYSTEM_PROMPT, n_passes=n_passes or 3,
        required=["executive_summary", "quality_verdict", "key_findings", "recommended_next_steps"],
        vote_keys=["quality_verdict"],
        synthesis=True,
    )
    if not interpretation:
        return fallback

    # Guardrails: enforce verdict consistency with computed flags
    flags = result.get("quality_flags", [])
    expected_verdict = "FAIL" if any(f["severity"] == "fail" for f in flags) else (
        "REVIEW" if any(f["severity"] == "warn" for f in flags) else "PASS"
    )
    verdict = str(interpretation.get("quality_verdict", "")).upper()
    if verdict not in ("PASS", "REVIEW", "FAIL"):
        verdict = expected_verdict
    elif verdict != expected_verdict:
        interpretation["verdict_overridden_by_qc"] = True
        verdict = expected_verdict

    steps = interpretation.get("recommended_next_steps")
    if not isinstance(steps, list) or not steps:
        steps = fallback["recommended_next_steps"]
    clean_steps = []
    for step in steps[:6]:
        if isinstance(step, dict):
            clean_steps.append({
                "priority": str(step.get("priority", "medium")).lower(),
                "action": str(step.get("action", ""))[:300],
                "tool": str(step.get("tool", ""))[:400],
                "reason": str(step.get("reason", ""))[:400],
            })
    findings = interpretation.get("key_findings")
    if not isinstance(findings, list) or not findings:
        findings = fallback["key_findings"]
    caveats = interpretation.get("caveats_and_risks")
    if not isinstance(caveats, list) or not caveats:
        caveats = fallback["caveats_and_risks"]

    return {
        "executive_summary": str(interpretation.get("executive_summary", fallback["executive_summary"])),
        "quality_verdict": verdict,
        "key_findings": [str(x) for x in findings[:8]],
        "biological_interpretation": str(
            interpretation.get("biological_interpretation", fallback["biological_interpretation"])
        ),
        "recommended_next_steps": clean_steps,
        "caveats_and_risks": [str(x) for x in caveats[:8]],
        "llm_used": True,
        "consensus": str(interpretation.get("_consensus", "llm")),
        "llm_passes": interpretation.get("_passes", 0),
        "model": interpretation.get("_model"),
    }


def answer_question(question: str, run_context: dict[str, Any],
                    client: OllamaClient | None = None) -> dict[str, Any]:
    """Answer a user question about a completed run with grounded context."""
    client = client or OllamaClient()
    if not client.is_available():
        return {"answer": "Ollama is currently unavailable. Please check the Ollama service and model.",
                "llm_used": False}
    context_json = json.dumps(run_context, ensure_ascii=False, default=str)[:16000]
    prompt = (
        f"RUN CONTEXT (computed results and insights):\n{context_json}\n\n"
        f"USER QUESTION: {question}\n\n"
        "Answer concisely and accurately. Cite exact numbers from the context. "
        "If the data cannot answer the question, say so clearly and suggest what additional "
        "data or analysis would be needed. Avoid inventing gene names, p-values or pathways."
    )
    answer = client.generate(prompt, system=SYSTEM_PROMPT, temperature=0.2, max_tokens=1200)
    return {"answer": answer or "No response from the local model.", "llm_used": bool(answer),
            "model": client.model}
