"""BioLens FastAPI backend: upload, inspect, orchestrate, interpret and export."""
from __future__ import annotations

import json
import shutil
import uuid
import zipfile
from pathlib import Path
from typing import Any

from fastapi import FastAPI, File, Form, HTTPException, UploadFile
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse
from fastapi.staticfiles import StaticFiles

from app.config import (
    MAX_FILES_PER_RUN, MAX_UPLOAD_BYTES, STATIC_DIR, TEMPLATES_DIR, UPLOADS_DIR,
    ensure_dirs, tool_inventory,
)
from app.core.archives import expand_archives
from app.core.ingest import build_manifest, is_internal_upload_path
from app.core.runner import manager
from app.llm.heuristics import WORKFLOW_CATALOG
from app.llm.interpreter import answer_question
from app.llm.ollama import OllamaClient
from app.llm.planner import recommend_workflows

ensure_dirs()
app = FastAPI(title="BioLens", version="1.0.0",
              description="Local AI-assisted bioinformatics analysis workbench")
app.mount("/static", StaticFiles(directory=str(STATIC_DIR)), name="static")


@app.get("/", response_class=HTMLResponse)
def index():
    return (TEMPLATES_DIR / "index.html").read_text(encoding="utf-8")


@app.get("/api/health")
def health():
    client = OllamaClient()
    available = client.is_available()
    return {
        "status": "ok",
        "version": "1.0.0",
        "tools": tool_inventory(),
        "ollama": {"available": available, "model": client.model if available else None,
                   "models": client.list_models()},
        "limits": {"max_upload_bytes": MAX_UPLOAD_BYTES, "max_files": MAX_FILES_PER_RUN},
        "workflows": WORKFLOW_CATALOG,
    }


@app.get("/api/workflows")
def workflows():
    return WORKFLOW_CATALOG


def _cleanup_path(path: Path) -> None:
    """Best-effort removal that can never mask the original error (e.g. locked temp)."""
    try:
        if path.is_dir():
            shutil.rmtree(path, ignore_errors=True)
        elif path.exists():
            path.unlink()
    except BaseException:  # noqa: BLE001
        pass


@app.post("/api/inspect")
async def inspect_upload(files: list[UploadFile] = File(...), consult_llm: bool = Form(True),
                         llm_passes: int = Form(0), llm_model: str = Form("")):
    """Stage uploaded files, sniff formats and recommend a workflow before launching."""
    if not files:
        raise HTTPException(400, "No files uploaded")
    if len(files) > MAX_FILES_PER_RUN:
        raise HTTPException(400, f"Maximum {MAX_FILES_PER_RUN} files per run")
    passes = max(1, min(5, int(llm_passes or 0))) if llm_passes else None
    batch_id = "batch_" + uuid.uuid4().hex[:10]
    batch_dir = UPLOADS_DIR / batch_id
    batch_dir.mkdir(parents=True, exist_ok=True)
    staged: list[tuple[str, Path]] = []
    total = 0
    limit_text = (
        f"{MAX_UPLOAD_BYTES / (1024 ** 3):.1f} GB" if MAX_UPLOAD_BYTES >= 1024 ** 3
        else f"{MAX_UPLOAD_BYTES // (1024 * 1024)} MB"
    )
    try:
        for upload in files:
            name = (upload.filename or "unnamed").replace("\\", "/").lstrip("/")
            parts = [p for p in name.split("/") if p not in (".", "..")]
            safe = "/".join(parts) or "unnamed"
            dst = batch_dir / safe
            dst.parent.mkdir(parents=True, exist_ok=True)
            with dst.open("wb") as out:
                while True:
                    chunk = await upload.read(1 << 20)
                    if not chunk:
                        break
                    total += len(chunk)
                    if total > MAX_UPLOAD_BYTES:
                        raise HTTPException(
                            413,
                            f"Upload too large: '{safe}' exceeds the {limit_text} limit. "
                            "Compress it (.gz/.zip), upload a subset, or raise BIOLENS_MAX_UPLOAD_BYTES.",
                        )
                    out.write(chunk)
            staged.append((safe, dst))
    except HTTPException:
        _cleanup_path(batch_dir)
        raise
    except Exception as exc:  # noqa: BLE001 - surface upload I/O problems as a clean 400
        _cleanup_path(batch_dir)
        raise HTTPException(400, f"Upload failed: {exc}") from exc

    # Expand .zip/.tar archives so zipped read sets or tables are analysable directly.
    expanded, archive_notes = expand_archives(staged, batch_dir)
    manifest = build_manifest(batch_dir, expanded, persist=False)
    if archive_notes:
        manifest["archive_notes"] = archive_notes
    client = OllamaClient(model=llm_model or None, disabled=not consult_llm)
    plan = recommend_workflows(manifest, client, n_passes=passes)
    return {"batch_id": batch_id, "manifest": manifest, "recommendation": plan}


@app.post("/api/runs")
def create_run(payload: dict[str, Any]):
    batch_id = str(payload.get("batch_id", ""))
    if not batch_id or "/" in batch_id or "\\" in batch_id or ".." in batch_id:
        raise HTTPException(400, "Invalid batch_id; upload files first")
    batch_dir = UPLOADS_DIR / batch_id
    if not batch_dir.exists():
        raise HTTPException(404, "Upload batch not found or expired")
    staged = [
        (str(p.relative_to(batch_dir)).replace("\\", "/"), p)
        for p in sorted(batch_dir.rglob("*"))
        if p.is_file()
        and not is_internal_upload_path(str(p.relative_to(batch_dir)).replace("\\", "/"))
    ]
    if not staged:
        raise HTTPException(400, "Upload batch contains no files")
    workflow = str(payload.get("workflow", "auto"))
    params = payload.get("params") or {}
    if not isinstance(params, dict):
        raise HTTPException(400, "params must be an object")
    inspect_plan = payload.get("inspect_plan")
    if inspect_plan is not None and not isinstance(inspect_plan, dict):
        raise HTTPException(400, "inspect_plan must be an object")
    llm_options = payload.get("llm_options") or {}
    if not isinstance(llm_options, dict):
        raise HTTPException(400, "llm_options must be an object")
    try:
        run_id = manager.create_run(staged, user_workflow=workflow, params=params,
                                    inspect_plan=inspect_plan, llm_options=llm_options)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc
    return {"run_id": run_id, "status_url": f"/api/runs/{run_id}/status"}


@app.post("/api/demo")
def create_demo_run(kind: str = "multi"):
    """Generate synthetic sample data and launch a complete demo run."""
    if kind not in ("multi", "amplicon", "rnaseq"):
        raise HTTPException(400, "Unknown demo kind")
    from examples.generate_demo import ensure_demo_data
    demo_dir = ensure_demo_data(kind)
    staged = [(str(p.relative_to(demo_dir)), p) for p in sorted(demo_dir.rglob("*")) if p.is_file()]
    run_id = manager.create_run(staged, user_workflow="auto")
    return {"run_id": run_id, "status_url": f"/api/runs/{run_id}/status", "kind": kind}


@app.get("/api/runs")
def list_runs():
    return {"runs": manager.list_runs()}


@app.get("/api/runs/{run_id}/status")
def run_status(run_id: str):
    st = manager.status(run_id)
    if st is None:
        raise HTTPException(404, "Run not found")
    return st


@app.get("/api/runs/{run_id}")
def run_overview(run_id: str):
    overview = manager.overview(run_id)
    if overview is None:
        raise HTTPException(404, "Run not found")
    return overview


@app.get("/api/runs/{run_id}/files/{rel_path:path}")
def run_file(run_id: str, rel_path: str):
    run_dir = manager.run_dir(run_id)
    if not run_dir:
        raise HTTPException(404, "Run not found")
    target = (run_dir / rel_path).resolve()
    if not str(target).startswith(str(run_dir.resolve())) or not target.is_file():
        raise HTTPException(404, "File not found")
    media = {
        ".png": "image/png", ".csv": "text/csv", ".pdf": "application/pdf",
        ".html": "text/html", ".json": "application/json", ".log": "text/plain",
    }.get(target.suffix, "text/plain")
    # Inline HTML so the report can be previewed directly in the browser;
    # force download for other file types.
    if target.suffix == ".html":
        return FileResponse(target, media_type=media)
    return FileResponse(target, media_type=media, filename=target.name)


@app.get("/api/runs/{run_id}/download/pdf")
def download_pdf(run_id: str):
    run_dir = manager.run_dir(run_id)
    if not run_dir or not (run_dir / "report.pdf").exists():
        raise HTTPException(404, "PDF report not ready")
    return FileResponse(run_dir / "report.pdf", media_type="application/pdf",
                        filename=f"BioLens_{run_id}_report.pdf")


@app.get("/api/runs/{run_id}/download/html")
def download_html(run_id: str):
    run_dir = manager.run_dir(run_id)
    if not run_dir or not (run_dir / "report.html").exists():
        raise HTTPException(404, "HTML report not ready")
    return FileResponse(run_dir / "report.html", media_type="text/html",
                        filename=f"BioLens_{run_id}_report.html")


@app.get("/api/runs/{run_id}/download/zip")
def download_zip(run_id: str):
    run_dir = manager.run_dir(run_id)
    if not run_dir:
        raise HTTPException(404, "Run not found")
    zip_path = run_dir / "BioLens_bundle.zip"
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as bundle:
        for item in run_dir.rglob("*"):
            if not item.is_file() or item.name == zip_path.name or "_tmp" in item.parts:
                continue
            bundle.write(item, item.relative_to(run_dir))
    return FileResponse(zip_path, media_type="application/zip",
                        filename=f"BioLens_{run_id}_bundle.zip")


@app.post("/api/runs/{run_id}/ask")
def ask_question(run_id: str, payload: dict[str, Any]):
    overview = manager.overview(run_id)
    if overview is None:
        raise HTTPException(404, "Run not found")
    question = str(payload.get("question", "")).strip()
    if not question:
        raise HTTPException(400, "Question is required")
    context = {
        "plan": overview.get("plan"),
        "summary": [{k: r.get(k) for k in ("workflow", "title", "summary", "metrics", "quality_flags", "warnings")}
                    for r in overview.get("results", [])],
        "insights": overview.get("interpretation", {}).get("primary_insights", {}),
    }
    return answer_question(question, context, OllamaClient())
