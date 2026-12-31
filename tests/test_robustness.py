"""Regression tests for conservative file sniffing, tolerant FASTQ parsing,
archive expansion and upload safety."""
from __future__ import annotations

import gzip
import io
import tarfile
import zipfile
from pathlib import Path

import pandas as pd
import pytest

from app.core.archives import expand_archives
from app.core.ingest import build_manifest, sniff_file
from app.core.parsers import iter_fastq, read_delimited
from app.llm.heuristics import filter_workflows, heuristic_recommend
from app.workflows.generic import run_generic_table
from app.workflows.rnaseq import run_fastq_qc, run_rnaseq_counts


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _stage(run_dir: Path, files: dict[str, str]) -> dict:
    inputs = run_dir / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    staged = []
    for name, text in files.items():
        target = inputs / name
        target.write_text(text, encoding="utf-8")
        staged.append((name, target))
    return build_manifest(run_dir, staged)


CLINICAL_CSV = (
    "PatientID,Age,Gender,BMI,Smoking,Cholesterol,Glucose,Diagnosis\n"
    "P1,54,0,24.1,0,190.2,95.0,0\n"
    "P2,61,1,28.3,1,210.4,101.3,1\n"
    "P3,47,0,22.8,0,175.0,88.4,0\n"
    "P4,66,1,27.1,1,230.8,110.9,1\n"
    "P5,52,0,25.0,0,185.1,92.2,0\n"
)
SALES_CSV = (
    "date,region,product,units,revenue,cost\n"
    "2024-01-01,North,Widget,12,120.5,80.2\n"
    "2024-01-02,South,Gadget,8,96.0,60.1\n"
    "2024-01-03,East,Widget,15,150.0,99.9\n"
    "2024-01-04,West,Gadget,11,132.0,84.0\n"
)
COUNTS_CSV = (
    "gene_id,ctrl_1,ctrl_2,ctrl_3,treat_1,treat_2,treat_3\n"
    "GENE1,120,135,128,410,460,395\n"
    "GENE2,88,91,95,150,132,141\n"
    "GENE3,300,280,310,260,255,271\n"
    "GENE4,15,12,18,90,84,101\n"
    "GENE5,60,66,58,55,61,59\n"
    "GENE6,9,11,8,7,10,12\n"
)
ASV_CSV = (
    "asv_id,healthy_1,healthy_2,disease_1,disease_2\n"
    "ASV_001,120,135,40,38\n"
    "ASV_002,88,91,150,141\n"
    "ASV_003,300,280,260,271\n"
    "ASV_004,15,12,90,101\n"
)


# ---------------------------------------------------------------------------
# Sniffing & routing
# ---------------------------------------------------------------------------
def test_generic_tables_are_not_labelled_sequencing(tmp_path):
    clinical = _write(tmp_path / "asthma_disease_data.csv", CLINICAL_CSV)
    sales = _write(tmp_path / "sales.csv", SALES_CSV)
    info_clinical = sniff_file(clinical)
    info_sales = sniff_file(sales)
    assert info_clinical.kind == "table"
    assert info_clinical.metadata.get("clinical_like_headers") is True
    assert info_sales.kind == "table"

    for info in (info_clinical, info_sales):
        plan = heuristic_recommend({"files": [info.to_dict()]})
        assert plan["primary_workflow"] == "generic_table"
        assert plan["workflows"] == ["generic_table"]
        assert "rnaseq_de" not in plan["workflows"]
        assert "amplicon" not in plan["workflows"]
        assert "fastq_qc" not in plan["workflows"]


def test_omics_matrices_are_detected_and_routed(tmp_path):
    counts = _write(tmp_path / "rna_seq_counts.csv", COUNTS_CSV)
    asv = _write(tmp_path / "amplicon_16s_asv.csv", ASV_CSV)
    info_counts = sniff_file(counts)
    info_asv = sniff_file(asv)
    assert info_counts.kind == "numeric_matrix"
    assert info_asv.kind == "numeric_matrix"
    assert heuristic_recommend({"files": [info_counts.to_dict()]})["primary_workflow"] == "rnaseq_de"
    assert heuristic_recommend({"files": [info_asv.to_dict()]})["primary_workflow"] == "amplicon"


def test_numeric_matrix_without_omics_vocabulary_routes_to_generic(tmp_path):
    # Numeric, sample-like column names — but no gene/OTU/count vocabulary.
    p = _write(tmp_path / "panel.csv",
               "feature_id,ctrl_1,ctrl_2,ctrl_3\nF1,1.2,1.4,1.1\nF2,2.3,2.1,2.5\nF3,3.1,3.4,3.0\n")
    info = sniff_file(p)
    assert info.kind == "numeric_matrix"
    plan = heuristic_recommend({"files": [info.to_dict()]})
    assert plan["primary_workflow"] == "generic_table"
    assert "rnaseq_de" not in plan["workflows"]


def test_filter_workflows_grounded_in_detected_kinds():
    table_only = {"files": [{"kind": "table"}]}
    assert filter_workflows(["rnaseq_de", "generic_table"], table_only) == ["generic_table"]
    fastq_only = {"files": [{"kind": "fastq"}]}
    assert filter_workflows(["rnaseq_de", "fastq_qc", "generic_table"], fastq_only) == ["fastq_qc"]
    matrix = {"files": [{"kind": "numeric_matrix"}]}
    assert filter_workflows(["rnaseq_de", "amplicon", "fastq_qc"], matrix) == ["rnaseq_de", "amplicon"]


def test_llm_plan_cannot_force_rnaseq_without_matrix(tmp_path):
    from app.llm.planner import recommend_workflows

    class FakeClient:
        def is_available(self) -> bool:
            return True

        def self_consistency(self, *args, **kwargs):
            return {"primary_workflow": "rnaseq_de", "workflows": ["rnaseq_de", "amplicon"],
                    "rationale": "wrong", "confidence": 0.95}

    manifest = {"files": [sniff_file(_write(tmp_path / "clinical.csv", CLINICAL_CSV)).to_dict()]}
    plan = recommend_workflows(manifest, FakeClient())
    assert plan["primary_workflow"] == "generic_table"
    assert plan["workflows"] == ["generic_table"]


# ---------------------------------------------------------------------------
# FASTQ tolerance
# ---------------------------------------------------------------------------
def test_iter_fastq_tolerates_real_world_quirks(tmp_path):
    text = ("@r1 extra\r\nACGT\r\nACGT\r\n+r1 extra\r\nIIII\r\nIIII\r\n\r\n"
            "@r2\r\nTTTT\r\n+ r2\r\nIIII")  # wrapped seq/qual, repeated '+' header, blanks, CRLF, no trailing newline
    path = tmp_path / "quirks.fastq"
    path.write_bytes(text.encode())
    assert sniff_file(path).kind == "fastq"
    reads = list(iter_fastq(path))
    assert [r[0] for r in reads] == ["r1 extra", "r2"]
    assert reads[0][1] == "ACGTACGT" and reads[0][2] == "IIIIIIII"
    assert reads[1][1] == "TTTT" and reads[1][2] == "IIII"


def test_iter_fastq_truncated_tail_is_skipped(tmp_path):
    path = tmp_path / "trunc.fastq"
    path.write_text("@r1\nACGT\n+\nIIII\n@r2\nACGT\n+", encoding="utf-8")
    stats: dict[str, int] = {}
    reads = list(iter_fastq(path, stats=stats))
    assert len(reads) == 1
    assert stats["truncated_records"] == 1


def test_iter_fastq_short_quality_tail_does_not_crash(tmp_path):
    path = tmp_path / "tail.fastq"
    # Last record's quality line is cut short (as when an upload is interrupted)
    path.write_text("@r1\nACGTACGT\n+\nIIIIIIII\n@r2\nACGTACGT\n+\nIIII", encoding="utf-8")
    stats: dict[str, int] = {}
    reads = list(iter_fastq(path, stats=stats))
    assert len(reads) == 1
    assert stats["truncated_records"] == 1


def test_gzip_detected_without_suffix(tmp_path):
    path = tmp_path / "reads_no_extension"
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write("@r1\nACGTACGT\n+\nIIIIIIII\n")
    info = sniff_file(path)
    assert info.kind == "fastq"
    assert info.compression == "gzip"
    assert len(list(iter_fastq(path))) == 1


def test_garbage_fastq_extension_is_not_forced_to_fastq(tmp_path):
    path = tmp_path / "garbage.fastq"
    path.write_text("this is not a fastq file\njust some prose\n", encoding="utf-8")
    assert sniff_file(path).kind == "unknown"


# ---------------------------------------------------------------------------
# FASTQ QC robustness
# ---------------------------------------------------------------------------
def test_fastq_qc_survives_truncated_and_broken_files(tmp_path):
    run_dir = tmp_path / "run"
    manifest = _stage(run_dir, {
        "good.fastq": "@r1\nACGTACGTAC\n+\nIIIIIIIIII\n@r2\nTTTTGGGGCC\n+\nIIIIIIIIII\n@r3\nACGT\n+",
        "broken.fastq": "definitely not fastq\nnope\n",
    })
    files = manifest["files"]
    # Force the broken file to be treated as a FASTQ entry, as an uploaded mislabel would
    for f in files:
        if f["name"] == "broken.fastq":
            f["kind"] = "fastq"
    result = run_fastq_qc(files, run_dir, {"max_reads": 1000})
    assert result["summary"]["Reads analyzed"] == 2
    assert result["quality_flags"]
    assert any(flag["check"] == "FASTQ parsing" for flag in result["quality_flags"])
    assert result["tables"] and result["figures"]


def test_fastq_qc_empty_file_reports_failure_without_crashing(tmp_path):
    run_dir = tmp_path / "run"
    manifest = _stage(run_dir, {"empty.fastq": "@only_header\nACGT\n"})
    files = manifest["files"]
    assert files[0]["kind"] == "fastq"
    result = run_fastq_qc(files, run_dir, {"max_reads": 100})
    assert result["summary"]["Reads analyzed"] == 0
    assert any(flag["severity"] == "fail" for flag in result["quality_flags"])


# ---------------------------------------------------------------------------
# RNA-seq / generic workflow safety
# ---------------------------------------------------------------------------
def test_rnaseq_single_group_is_skipped_gracefully(tmp_path):
    run_dir = tmp_path / "run"
    csv = ("gene_id,sample_1,sample_2,sample_3,sample_4\n"
           + "\n".join(f"GENE{i},{10 + i},{12 + i},{11 + i},{13 + i}" for i in range(1, 21)) + "\n")
    manifest = _stage(run_dir, {"counts.csv": csv})
    assert manifest["files"][0]["kind"] == "numeric_matrix"
    result = run_rnaseq_counts(manifest["files"], run_dir)
    assert "single group" in result["metrics"]["comparison"]
    assert any(flag["check"] == "Experimental design" for flag in result["quality_flags"])
    assert result["tables"]


def test_rnaseq_refuses_generic_table(tmp_path):
    run_dir = tmp_path / "run"
    manifest = _stage(run_dir, {"clinical.csv": CLINICAL_CSV})
    assert manifest["files"][0]["kind"] == "table"
    with pytest.raises(ValueError, match="No numeric feature"):
        run_rnaseq_counts(manifest["files"], run_dir)


def test_generic_workflow_runs_on_clinical_table_and_excel(tmp_path):
    run_dir = tmp_path / "run"
    manifest = _stage(run_dir, {"clinical.csv": CLINICAL_CSV})
    result = run_generic_table(manifest["files"], run_dir)
    assert result["workflow"] == "generic_table"
    assert result["summary"]["Rows"] == 5

    xlsx = tmp_path / "patients.xlsx"
    pd.DataFrame({"PatientID": ["P1", "P2", "P3"], "Age": [40, 55, 61], "BMI": [22.1, 27.5, 30.2]}).to_excel(xlsx, index=False)
    info = sniff_file(xlsx)
    assert info.kind == "xlsx"
    df = read_delimited(xlsx)
    assert df.shape == (3, 3)


def test_read_delimited_handles_compression_delimiters_and_json(tmp_path):
    gz_path = tmp_path / "table_no_suffix"
    with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
        handle.write("gene;ctrl_1;ctrl_2\nG1;1;2\nG2;3;4\n")
    df = read_delimited(gz_path)
    assert list(df.columns) == ["gene", "ctrl_1", "ctrl_2"] and len(df) == 2

    json_path = _write(tmp_path / "records.json", '[{"a": 1, "b": 2}, {"a": 3, "b": 4}]')
    jdf = read_delimited(json_path)
    assert len(jdf) == 2 and set(jdf.columns) >= {"a", "b"}


# ---------------------------------------------------------------------------
# Archive expansion
# ---------------------------------------------------------------------------
def test_archive_expansion_safety(tmp_path):
    arch_dir = tmp_path / "arch"
    arch_dir.mkdir()
    archive = arch_dir / "bundle.zip"
    with zipfile.ZipFile(archive, "w") as handle:
        handle.write(_write(tmp_path / "src" / "reads.fastq", "@r1\nACGT\n+\nIIII\n"), "reads.fastq")
        handle.write(_write(tmp_path / "src" / "clinical.csv", CLINICAL_CSV), "tables/clinical.csv")
        handle.writestr("../evil.txt", "should not be extracted")
        handle.writestr("__MACOSX/._reads.fastq", "junk")
        handle.writestr("nested.zip", "not expanded")

    files, notes = expand_archives([("bundle.zip", archive)], arch_dir)
    rels = sorted(rel for rel, _ in files)
    assert rels == ["bundle_extracted/reads.fastq", "bundle_extracted/tables/clinical.csv"]
    assert not archive.exists()
    assert not any("evil" in p.name for _, p in files)
    assert any("nested archive" in note.lower() for note in notes)

    corrupt = arch_dir / "broken.zip"
    corrupt.write_bytes(b"PK\x03\x04" + b"not really a zip" * 20)
    files, notes = expand_archives([("broken.zip", corrupt)], arch_dir)
    assert [rel for rel, _ in files] == ["broken.zip"]
    assert any("truncated or corrupt" in note for note in notes)


def test_archive_expansion_tar_and_manifest_rebuild(tmp_path):
    arch_dir = tmp_path / "arch"
    arch_dir.mkdir()
    tgz = arch_dir / "reads.tar.gz"
    payload = b"@r1\nACGTACGT\n+\nIIIIIIII\n"
    with tarfile.open(tgz, "w:gz") as handle:
        info = tarfile.TarInfo("reads2.fastq")
        info.size = len(payload)
        handle.addfile(info, io.BytesIO(payload))
    files, notes = expand_archives([("reads.tar.gz", tgz)], arch_dir)
    assert [rel for rel, _ in files] == ["reads_extracted/reads2.fastq"]
    manifest = build_manifest(arch_dir / "run", files, persist=False)
    assert manifest["detected_kinds"] == ["fastq"]
    assert manifest["files"][0]["n_records"] == 1


# ---------------------------------------------------------------------------
# Upload API behaviour
# ---------------------------------------------------------------------------
def test_inspect_upload_expands_zip_and_keeps_batch_clean(tmp_path, monkeypatch):
    from fastapi.testclient import TestClient
    from app import main

    monkeypatch.setattr(main, "UPLOADS_DIR", tmp_path / "uploads")
    src = tmp_path / "src"
    src.mkdir()
    zpath = src / "bundle.zip"
    with zipfile.ZipFile(zpath, "w") as handle:
        handle.write(_write(src / "reads.fastq", "@r1\nACGTACGT\n+\nIIIIIIII\n@r2\nTTTTGGGG\n+\nIIIIIIII\n"), "reads.fastq")
        handle.write(_write(src / "clinical.csv", CLINICAL_CSV), "clinical.csv")

    client = TestClient(main.app)
    with zpath.open("rb") as handle:
        resp = client.post("/api/inspect", files=[("files", ("bundle.zip", handle, "application/zip"))],
                           data={"consult_llm": "false"})
    assert resp.status_code == 200, resp.text
    payload = resp.json()
    kinds = {f["name"]: f["kind"] for f in payload["manifest"]["files"]}
    assert kinds == {"reads.fastq": "fastq", "clinical.csv": "table"}
    assert payload["manifest"].get("archive_notes")
    assert payload["recommendation"]["primary_workflow"] == "fastq_qc"
    assert "rnaseq_de" not in payload["recommendation"]["workflows"]
    batch_dir = tmp_path / "uploads" / payload["batch_id"]
    assert not (batch_dir / "manifest.json").exists()
    assert not (batch_dir / "inputs").exists()


def test_inspect_corrupt_archive_returns_note_not_error(tmp_path, monkeypatch):
    from fastapi.testclient import TestClient
    from app import main

    monkeypatch.setattr(main, "UPLOADS_DIR", tmp_path / "uploads")
    client = TestClient(main.app)
    broken = io.BytesIO(b"PK\x03\x04" + b"broken" * 40)
    resp = client.post("/api/inspect", files=[("files", ("reads.zip", broken, "application/zip"))],
                       data={"consult_llm": "false"})
    assert resp.status_code == 200, resp.text
    manifest = resp.json()["manifest"]
    assert manifest["files"][0]["kind"] == "archive"
    assert any("truncated or corrupt" in note for note in manifest.get("archive_notes", []))


def test_inspect_oversized_upload_returns_clean_413_and_cleans_up(tmp_path, monkeypatch):
    from fastapi.testclient import TestClient
    from app import main

    uploads = tmp_path / "uploads"
    monkeypatch.setattr(main, "UPLOADS_DIR", uploads)
    monkeypatch.setattr(main, "MAX_UPLOAD_BYTES", 1024)
    client = TestClient(main.app)
    resp = client.post("/api/inspect",
                       files=[("files", ("huge.csv", io.BytesIO(b"a,b,c\n" + b"1,2,3\n" * 500), "text/csv"))],
                       data={"consult_llm": "false"})
    assert resp.status_code == 413
    assert "exceeds" in resp.json()["detail"]
    assert list(uploads.glob("batch_*")) == []


def test_runs_endpoint_ignores_internal_manifest_files(tmp_path, monkeypatch):
    from fastapi.testclient import TestClient
    from app import main

    monkeypatch.setattr(main, "UPLOADS_DIR", tmp_path / "uploads")
    batch = tmp_path / "uploads" / "batch_legacy01"
    (batch / "inputs").mkdir(parents=True)
    (batch / "data.csv").write_text(CLINICAL_CSV, encoding="utf-8")
    (batch / "manifest.json").write_text("{}", encoding="utf-8")
    (batch / "inputs" / "manifest.json").write_text("{}", encoding="utf-8")

    captured: dict = {}

    def fake_create(staged, **kwargs):
        captured["staged"] = [rel for rel, _ in staged]
        return "run_fake"

    monkeypatch.setattr(main.manager, "create_run", fake_create)
    client = TestClient(main.app)
    resp = client.post("/api/runs", json={"batch_id": "batch_legacy01", "workflow": "auto", "params": {}})
    assert resp.status_code == 200, resp.text
    assert captured["staged"] == ["data.csv"]


def test_build_manifest_persist_flag_and_internal_filter(tmp_path):
    p = _write(tmp_path / "data.csv", CLINICAL_CSV)
    run_dir = tmp_path / "run"
    manifest = build_manifest(run_dir, [("data.csv", p)], persist=False)
    assert manifest["n_files"] == 1
    assert not (run_dir / "manifest.json").exists()

    manifest = build_manifest(run_dir, [("data.csv", p), ("manifest.json", p)], persist=True)
    assert manifest["n_files"] == 1
    assert manifest["files"][0]["name"] == "data.csv"
    assert (run_dir / "inputs" / "manifest.json").exists()


# ---------------------------------------------------------------------------
# Snakemake shutdown handling (lock cleanup can fail on Windows after success)
# ---------------------------------------------------------------------------
def _completed_run(run_dir: Path, *, an_incomplete_marker: bool = False) -> Path:
    (run_dir / "results").mkdir(parents=True, exist_ok=True)
    (run_dir / "results" / "generic_table.json").write_text("{}", encoding="utf-8")
    (run_dir / "report.html").write_text("<html></html>", encoding="utf-8")
    (run_dir / "report.pdf").write_text("%PDF-1.4", encoding="utf-8")
    (run_dir / "done.flag").write_text("ok", encoding="utf-8")
    inc = run_dir / ".snakemake" / "incomplete"
    inc.mkdir(parents=True, exist_ok=True)
    if an_incomplete_marker:
        (inc / "marker").write_text("", encoding="utf-8")
    return run_dir


def test_dag_outputs_complete_requires_real_deliverables(tmp_path):
    from app.core.runner import _dag_outputs_complete

    run_dir = _completed_run(tmp_path / "ok")
    assert _dag_outputs_complete(run_dir)

    (run_dir / "report.pdf").unlink()
    assert not _dag_outputs_complete(run_dir)

    unfinished = _completed_run(tmp_path / "unfinished", an_incomplete_marker=True)
    assert not _dag_outputs_complete(unfinished)

    fresh = tmp_path / "fresh"
    fresh.mkdir()
    assert not _dag_outputs_complete(fresh)


def test_snakemake_error_note_picks_last_error_line(tmp_path):
    from app.core.runner import _snakemake_error_note

    run_dir = tmp_path / "r"
    run_dir.mkdir()
    (run_dir / "snakemake.log").write_text(
        "Traceback (most recent call last):\n"
        "Error in rule all\n"
        "ok\n"
        "PermissionError: [WinError 5] Access is denied: locks\n",
        encoding="utf-8",
    )
    assert _snakemake_error_note(run_dir) == "PermissionError: [WinError 5] Access is denied: locks"
    assert _snakemake_error_note(tmp_path / "missing") == ""


@pytest.mark.skipif(__import__("os").name != "nt", reason="batch fake executable is Windows-only")
def test_execute_keeps_completed_outputs_when_snakemake_exits_nonzero(tmp_path, monkeypatch):
    """Snakemake 9 on Windows can exit 1 while deleting .snakemake/locks after
    every rule finished. The run must be marked completed with the Snakemake
    engine instead of being re-executed through the direct fallback."""
    import json
    import os

    from app.core import runner as runner_mod

    run_dir = tmp_path / "run_lockfail"
    run_dir.mkdir()
    fake = tmp_path / "fake_snakemake.bat"
    fake.write_text(
        "@echo off\r\n"
        "mkdir results 2>nul\r\n"
        "echo {}> results\\step.json\r\n"
        "echo x> report.html\r\n"
        "echo x> report.pdf\r\n"
        "echo ok> done.flag\r\n"
        "exit /b 1\r\n",
        encoding="ascii",
    )
    monkeypatch.setattr(runner_mod, "snakemake_executable", lambda: str(fake))
    called = {"direct": False}
    monkeypatch.setattr(runner_mod.RunManager, "_run_direct",
                        lambda self, rd: called.__setitem__("direct", True))

    manager = runner_mod.RunManager.__new__(runner_mod.RunManager)
    manager._active = {}
    import threading
    manager._lock = threading.Lock()
    manager._execute(run_dir, {"run_dir": str(run_dir)})

    assert called["direct"] is False
    status = json.loads((run_dir / "status.json").read_text(encoding="utf-8"))
    assert status["status"] == "completed", status
    engine = json.loads((run_dir / "engine.json").read_text(encoding="utf-8"))
    assert engine["engine"] == "snakemake"
    assert "code 1" in engine["note"]
    assert not (run_dir / "direct_run.log").exists()


@pytest.mark.skipif(__import__("os").name != "nt", reason="batch fake executable is Windows-only")
def test_execute_still_falls_back_when_dag_is_incomplete(tmp_path, monkeypatch):
    import json

    from app.core import runner as runner_mod

    run_dir = tmp_path / "run_truefailure"
    run_dir.mkdir()
    fake = tmp_path / "fake_snakemake_fail.bat"
    fake.write_text("@echo off\r\necho boom\r\nexit /b 1\r\n", encoding="ascii")
    monkeypatch.setattr(runner_mod, "snakemake_executable", lambda: str(fake))
    called = {"direct": 0}

    def fake_direct(self, rd):
        called["direct"] += 1
        (rd / "done.flag").write_text("ok", encoding="utf-8")

    monkeypatch.setattr(runner_mod.RunManager, "_run_direct", fake_direct)

    manager = runner_mod.RunManager.__new__(runner_mod.RunManager)
    manager._active = {}
    import threading
    manager._lock = threading.Lock()
    manager._execute(run_dir, {"run_dir": str(run_dir)})

    assert called["direct"] == 1
    status = json.loads((run_dir / "status.json").read_text(encoding="utf-8"))
    assert status["status"] == "completed"
    engine = json.loads((run_dir / "engine.json").read_text(encoding="utf-8"))
    assert engine["engine"] == "direct_python_fallback"


# ---------------------------------------------------------------------------
# FASTQ files that start mid-record (sliced / concatenated reads)
# ---------------------------------------------------------------------------
_FASTQ_BODY = (
    "@r1\nACGTACGTAC\n+\nIIIIIIIIII\n"
    "@r2\nTTTTGGGGCC\n+\nHHHHHHHHHH\n"
)


def test_fastq_starting_mid_record_is_recognised(tmp_path):
    text = "GGGGACGTAC\n+old\nIIIIIIIIII\n" + _FASTQ_BODY
    p = _write(tmp_path / "lane2_R1.fastq", text)
    info = sniff_file(p, "bundle/lane2_R1.fastq")
    assert info.kind == "fastq"


def test_text_with_at_signs_is_not_mistaken_for_fastq(tmp_path):
    text = (
        "Query the database at\n@admin please reply\nsome text line\n"
        "another line without structure\nmore prose\nx\n"
    )
    p = _write(tmp_path / "notes.fastq", text)
    info = sniff_file(p, "notes.fastq")
    assert info.kind != "fastq"
