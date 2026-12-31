"""Standalone HTML report generator (all figures embedded as data URIs)."""
from __future__ import annotations

import base64
import json
from pathlib import Path
from typing import Any

from jinja2 import Environment, FileSystemLoader, select_autoescape

from app.config import TEMPLATES_DIR


def encode_image(run_dir: Path, rel_path: str) -> str:
    path = run_dir / rel_path
    if not path.exists():
        return ""
    data = base64.b64encode(path.read_bytes()).decode("ascii")
    return f"data:image/png;base64,{data}"


def build_html_report(report_data: dict[str, Any], run_dir: Path) -> Path:
    env = Environment(
        loader=FileSystemLoader(str(TEMPLATES_DIR)),
        autoescape=select_autoescape(["html", "xml"]),
    )
    template = env.get_template("report.html")
    results = []
    for res in report_data["results"]:
        if "error" in res:
            continue
        enriched = dict(res)
        enriched["figures"] = [
            {**fig, "data_uri": encode_image(run_dir, fig["path"])}
            for fig in res.get("figures", [])
        ]
        results.append(enriched)
    engine_path = run_dir / "engine.json"
    engine = json.loads(engine_path.read_text(encoding="utf-8")) if engine_path.exists() else {"engine": "unknown"}
    html = template.render(
        report=report_data,
        results=results,
        engine=engine,
        insight=report_data["interpretation"].get("primary_insights", {}),
        insights_by_workflow=report_data["interpretation"].get("insights_by_workflow", {}),
    )
    out = run_dir / "report.html"
    out.write_text(html, encoding="utf-8")
    return out
