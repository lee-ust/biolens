"""Shared result schema and helpers for analysis workflows."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd


class WorkflowResult:
    """Uniform structured result consumed by the UI, LLM interpreter and reports."""

    def __init__(self, workflow: str, title: str):
        self.data: dict[str, Any] = {
            "workflow": workflow,
            "title": title,
            "summary": {},
            "metrics": {},
            "tables": [],
            "figures": [],
            "quality_flags": [],
            "insights_input": {},
            "warnings": [],
        }

    def add_summary(self, **kwargs: Any) -> None:
        self.data["summary"].update(kwargs)

    def add_metric(self, **kwargs: Any) -> None:
        self.data["metrics"].update(kwargs)

    def add_figure(self, title: str, path: str | None, caption: str = "") -> None:
        if path:
            self.data["figures"].append({"title": title, "path": path, "caption": caption})

    def add_flag(self, severity: str, check: str, message: str) -> None:
        self.data["quality_flags"].append(
            {"severity": severity.lower(), "check": check, "message": message}
        )

    def add_warning(self, message: str) -> None:
        self.data["warnings"].append(message)

    def add_table(self, name: str, df: pd.DataFrame, run_dir: Path,
                  caption: str = "", max_rows: int = 100) -> None:
        if df is None or df.empty:
            return
        tables_dir = run_dir / "tables"
        tables_dir.mkdir(parents=True, exist_ok=True)
        csv_path = tables_dir / f"{name}.csv"
        df.to_csv(csv_path, index=True, encoding="utf-8")
        preview = df.head(max_rows).reset_index()
        columns = [str(c) for c in preview.columns]
        rows = []
        for row in preview.itertuples(index=False, name=None):
            formatted = []
            for value in row:
                if isinstance(value, (float,)):
                    try:
                        formatted.append(round(float(value), 5))
                    except (TypeError, ValueError):
                        formatted.append(str(value))
                elif pd.isna(value):
                    formatted.append("")
                else:
                    formatted.append(value)
            rows.append(formatted)
        self.data["tables"].append({
            "title": name.replace("_", " ").title(),
            "filename": csv_path.name,
            "path": f"tables/{csv_path.name}",
            "caption": caption,
            "columns": columns,
            "rows": rows,
            "n_total": int(len(df)),
            "truncated": len(df) > max_rows,
        })

    def set_insights_input(self, payload: dict[str, Any]) -> None:
        self.data["insights_input"] = payload

    def save(self, run_dir: Path) -> dict[str, Any]:
        payload = json.dumps(self.data, indent=2, ensure_ascii=False, default=str)
        results_dir = run_dir / "results"
        if results_dir.exists():
            (results_dir / f"{self.data['workflow']}.json").write_text(payload, encoding="utf-8")
        (run_dir / "result.json").write_text(payload, encoding="utf-8")
        return self.data
