"""Run lifecycle management and Snakemake orchestration."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import threading
import time
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from app.config import BASE_DIR, PIPELINE_DIR, RUNS_DIR, ensure_dirs, snakemake_executable
from app.core.ingest import build_manifest
from app.llm.heuristics import WORKFLOW_CATALOG, heuristic_recommend

PROJECT_ROOT = Path(__file__).resolve().parents[2]


def _safe_rel(name: str) -> str:
    """Prevent path traversal from uploaded filenames."""
    cleaned = name.replace("\\", "/").lstrip("/")
    parts = [p for p in cleaned.split("/") if p not in (".", "..")]
    return "/".join(parts) or "unnamed"


class RunManager:
    def __init__(self) -> None:
        ensure_dirs()
        self._active: dict[str, subprocess.Popen] = {}
        self._lock = threading.Lock()

    def create_run(self, files: list[tuple[str, Path]], user_workflow: str = "auto",
                   params: dict[str, Any] | None = None,
                   inspect_plan: dict[str, Any] | None = None,
                   llm_options: dict[str, Any] | None = None) -> str:
        """Stage uploads, build file manifest, and launch the pipeline asynchronously."""
        run_id = "run_" + datetime.now().strftime("%Y%m%d_%H%M%S") + "_" + uuid.uuid4().hex[:6]
        run_dir = RUNS_DIR / run_id
        inputs_dir = run_dir / "inputs"
        inputs_dir.mkdir(parents=True, exist_ok=True)

        staged: list[tuple[str, Path]] = []
        for rel_name, src in files:
            safe_name = _safe_rel(rel_name)
            dst = inputs_dir / safe_name
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)
            staged.append((safe_name, dst))

        manifest = build_manifest(run_dir, staged)
        baseline = heuristic_recommend(manifest)
        if user_workflow and user_workflow in WORKFLOW_CATALOG:
            workflows = list(dict.fromkeys([user_workflow] + baseline["workflows"]))
        else:
            workflows = baseline["workflows"]
        params = params or {}
        opts = llm_options or {}
        safe_options = {
            "consult_llm": bool(opts.get("consult_llm", True)),
            "llm_passes": max(1, min(5, int(opts.get("llm_passes", 0) or 3))),
            "llm_model": str(opts.get("llm_model") or "") or None,
        }
        config = {
            "run_dir": str(run_dir).replace("\\", "/"),
            "workflows": workflows,
            "user_workflow": user_workflow or "auto",
            "python_exe": sys.executable.replace("\\", "/"),
            "llm_options": safe_options,
            # Persist the inspected LLM plan so the pipeline does not pay for the
            # exact same self-consistency voting a second time.
            "inspect_plan": inspect_plan if isinstance(inspect_plan, dict) else None,
            "created_at": datetime.now(timezone.utc).isoformat(),
        }
        (run_dir / "pipeline_config.json").write_text(
            json.dumps(config, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        (run_dir / "user_params.json").write_text(
            json.dumps(params, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        self._write_status(run_dir, "queued", "Files staged; launching Snakemake workflow", 5)

        thread = threading.Thread(target=self._execute, args=(run_dir, config), daemon=True)
        thread.start()
        return run_id

    def _write_status(self, run_dir: Path, status: str, message: str, progress: int) -> None:
        path = run_dir / "status.json"
        old = {}
        if path.exists():
            try:
                old = json.loads(path.read_text(encoding="utf-8"))
            except Exception:  # noqa: BLE001
                pass
        state = {
            "run_id": run_dir.name,
            "status": status,
            "stage": status,
            "message": message,
            "progress": progress,
            "updated_at": time.time(),
            "started_at": old.get("started_at", time.time()),
            "history": old.get("history", []) + [{"stage": status, "status": status, "message": message, "ts": time.time()}],
        }
        path.write_text(json.dumps(state, indent=2, ensure_ascii=False), encoding="utf-8")

    def _execute(self, run_dir: Path, config: dict[str, Any]) -> None:
        snakemake = snakemake_executable()
        engine = "snakemake"
        # Record the engine before the report step runs so PDF provenance is accurate.
        self._write_engine(run_dir, "snakemake" if snakemake else "direct_python")
        try:
            if snakemake:
                cmd = [
                    snakemake,
                    "--snakefile", str(PIPELINE_DIR / "Snakefile"),
                    "--cores", "1",
                    "--configfile", str(run_dir / "pipeline_config.json"),
                    "--printshellcmds",
                    "--rerun-incomplete",
                    "--rerun-triggers", "mtime",
                    "--shared-fs-usage", "persistence", "sources",
                ]
                self._write_status(run_dir, "running", "Executing Snakemake DAG", 10)
                env = os.environ.copy()
                env["PYTHONIOENCODING"] = "utf-8"
                tmp_dir = BASE_DIR / ".venv" / "_tmp"
                cache_dir = BASE_DIR / ".venv" / "_cache"
                local_appdata = BASE_DIR / ".venv" / "_localappdata"
                for d in (tmp_dir, cache_dir, local_appdata):
                    d.mkdir(parents=True, exist_ok=True)
                env["TMPDIR"] = str(tmp_dir)
                env["TEMP"] = str(tmp_dir)
                env["TMP"] = str(tmp_dir)
                env["XDG_CACHE_HOME"] = str(cache_dir)
                env["LOCALAPPDATA"] = str(local_appdata)
                env["MPLCONFIGDIR"] = str(cache_dir / "matplotlib")
                env["PYTHONPATH"] = str(PROJECT_ROOT) + os.pathsep + env.get("PYTHONPATH", "")
                log_path = run_dir / "snakemake.log"
                with log_path.open("w", encoding="utf-8") as log:
                    proc = subprocess.Popen(
                        cmd, cwd=str(run_dir), stdout=log, stderr=subprocess.STDOUT,
                        env=env, text=True, encoding="utf-8", errors="replace",
                    )
                    with self._lock:
                        self._active[run_dir.name] = proc
                    rc = proc.wait(timeout=5400)
                    with self._lock:
                        self._active.pop(run_dir.name, None)
                if rc != 0 or not (run_dir / "done.flag").exists():
                    raise RuntimeError(f"Snakemake exited with code {rc}; see snakemake.log")
            else:
                engine = "direct_python"
                self._run_direct(run_dir)
            self._write_status(run_dir, "completed", "Analysis and report are ready", 100)
            self._write_engine(run_dir, engine)
        except Exception as exc:  # noqa: BLE001
            if engine == "snakemake":
                # Transparent fallback: direct orchestration still runs the exact same CLI steps
                try:
                    self._write_status(run_dir, "running", f"Snakemake fallback ({exc}); running direct orchestration", 20)
                    self._run_direct(run_dir)
                    self._write_status(run_dir, "completed", "Analysis and report are ready (direct engine)", 100)
                    self._write_engine(run_dir, "direct_python_fallback", str(exc))
                    return
                except Exception as exc2:  # noqa: BLE001
                    exc = exc2
            self._write_status(run_dir, "failed", f"Pipeline failed: {exc}", 100)
            self._write_engine(run_dir, engine, str(exc))

    def _run_direct(self, run_dir: Path) -> None:
        env = os.environ.copy()
        env["PYTHONIOENCODING"] = "utf-8"
        tmp_dir = BASE_DIR / ".venv" / "_tmp"
        cache_dir = BASE_DIR / ".venv" / "_cache"
        local_appdata = BASE_DIR / ".venv" / "_localappdata"
        for d in (tmp_dir, cache_dir, local_appdata):
            d.mkdir(parents=True, exist_ok=True)
        env["TMPDIR"] = str(tmp_dir)
        env["TEMP"] = str(tmp_dir)
        env["TMP"] = str(tmp_dir)
        env["XDG_CACHE_HOME"] = str(cache_dir)
        env["LOCALAPPDATA"] = str(local_appdata)
        env["MPLCONFIGDIR"] = str(cache_dir / "matplotlib")
        env["PYTHONPATH"] = str(PROJECT_ROOT) + os.pathsep + env.get("PYTHONPATH", "")
        cmd = [sys.executable, "-m", "app.pipeline.cli_step", "run",
               "--run-dir", str(run_dir), "--user-workflow", "auto"]
        proc = subprocess.run(cmd, cwd=str(PROJECT_ROOT), capture_output=True,
                              text=True, encoding="utf-8", errors="replace", env=env, timeout=5400)
        (run_dir / "direct_run.log").write_text(
            proc.stdout + "\n--- STDERR ---\n" + proc.stderr, encoding="utf-8"
        )
        if proc.returncode != 0:
            raise RuntimeError(f"Direct pipeline failed (code {proc.returncode}): {proc.stderr[-1000:]}")

    def _write_engine(self, run_dir: Path, engine: str, note: str = "") -> None:
        (run_dir / "engine.json").write_text(
            json.dumps({"engine": engine, "note": note}, indent=2), encoding="utf-8"
        )

    def status(self, run_id: str) -> dict[str, Any] | None:
        run_dir = self._run_dir(run_id)
        if not run_dir:
            return None
        path = run_dir / "status.json"
        if not path.exists():
            return {"run_id": run_id, "status": "unknown", "message": "No status file"}
        state = json.loads(path.read_text(encoding="utf-8"))
        if state.get("status") == "completed":
            state["progress"] = 100
        stages_path = run_dir / "stages.jsonl"
        if stages_path.exists():
            stages = []
            for line in stages_path.read_text(encoding="utf-8").splitlines():
                try:
                    stages.append(json.loads(line))
                except Exception:  # noqa: BLE001
                    continue
            if stages:
                state["history"] = stages
                latest = stages[-1]
                state["stage"] = latest["stage"]
                if state.get("status") == "running":
                    state["message"] = latest.get("message", state.get("message", ""))
                done = sum(1 for s in stages if s.get("status") == "completed")
                cfg = run_dir / "pipeline_config.json"
                n_wf = len(json.loads(cfg.read_text(encoding="utf-8")).get("workflows", [])) if cfg.exists() else 1
                state["progress"] = 100 if state.get("status") == "completed" else (
                    max(5, min(95, round(10 + 85 * done / max(1, n_wf + 4)))))
        return state

    def overview(self, run_id: str) -> dict[str, Any] | None:
        """Assemble everything the UI needs for a completed run."""
        run_dir = self._run_dir(run_id)
        if not run_dir:
            return None
        status = self.status(run_id) or {}
        out: dict[str, Any] = {"run_id": run_id, "status": status}
        for name, key in (
            ("manifest.json", "manifest"),
            ("plan.json", "plan"),
            ("interpretation.json", "interpretation"),
            ("report_data.json", "report_data"),
            ("engine.json", "engine"),
        ):
            p = run_dir / name
            if p.exists():
                try:
                    out[key] = json.loads(p.read_text(encoding="utf-8"))
                except Exception:  # noqa: BLE001
                    pass
        results = []
        for p in sorted((run_dir / "results").glob("*.json")):
            try:
                results.append(json.loads(p.read_text(encoding="utf-8")))
            except Exception:  # noqa: BLE001
                pass
        out["results"] = results
        return out

    def list_runs(self) -> list[dict[str, Any]]:
        runs = []
        for d in sorted(RUNS_DIR.glob("run_*"), reverse=True):
            st = self.status(d.name) or {}
            plan = {}
            if (d / "plan.json").exists():
                try:
                    plan = json.loads((d / "plan.json").read_text(encoding="utf-8"))
                except Exception:  # noqa: BLE001
                    pass
            runs.append({
                "run_id": d.name,
                "status": st.get("status", "unknown"),
                "message": st.get("message", ""),
                "progress": st.get("progress", 0),
                "updated_at": st.get("updated_at", 0),
                "primary_workflow": plan.get("primary_workflow"),
                "n_files": sum(1 for _ in (d / "inputs").glob("*")) if (d / "inputs").exists() else 0,
                "has_pdf": (d / "report.pdf").exists(),
            })
        return runs

    def run_dir(self, run_id: str) -> Path | None:
        return self._run_dir(run_id)

    def _run_dir(self, run_id: str) -> Path | None:
        if not run_id or "/" in run_id or "\\" in run_id or ".." in run_id:
            return None
        candidate = RUNS_DIR / run_id
        return candidate if candidate.exists() and candidate.is_dir() else None


manager = RunManager()
