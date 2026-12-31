"""PDF report generator built with ReportLab (pure Python, no external binaries)."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from PIL import Image
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import (
    HRFlowable, Image as RLImage, PageBreak, Paragraph, SimpleDocTemplate,
    Spacer, Table, TableStyle,
)

NAVY = colors.HexColor("#0b1728")
TEAL = colors.HexColor("#0d9488")
SLATE = colors.HexColor("#475569")
LIGHT = colors.HexColor("#f1f5f9")
LINE = colors.HexColor("#cbd5e1")
ROSE = colors.HexColor("#e11d48")
AMBER = colors.HexColor("#d97706")
GREEN = colors.HexColor("#16a34a")


def _esc(text: Any) -> str:
    return (str(text).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


def _styles():
    base = getSampleStyleSheet()
    return {
        "title": ParagraphStyle("bt", parent=base["Title"], fontName="Helvetica-Bold",
                                fontSize=20, leading=25, textColor=colors.white, spaceAfter=4),
        "subtitle": ParagraphStyle("bs", parent=base["Normal"], fontSize=9.5, leading=13,
                                   textColor=colors.HexColor("#cbd5e1")),
        "h1": ParagraphStyle("bh1", parent=base["Heading1"], fontName="Helvetica-Bold",
                             fontSize=14, leading=18, textColor=NAVY, spaceBefore=10, spaceAfter=7),
        "h2": ParagraphStyle("bh2", parent=base["Heading2"], fontName="Helvetica-Bold",
                             fontSize=11, leading=15, textColor=NAVY, spaceBefore=9, spaceAfter=5),
        "body": ParagraphStyle("bb", parent=base["Normal"], fontSize=9.3, leading=13.2,
                               textColor=colors.HexColor("#1e293b"), spaceAfter=5),
        "small": ParagraphStyle("bsmall", parent=base["Normal"], fontSize=8, leading=11,
                                textColor=SLATE),
        "cell": ParagraphStyle("bc", parent=base["Normal"], fontSize=7.6, leading=10,
                               textColor=colors.HexColor("#1e293b")),
        "cellh": ParagraphStyle("bch", parent=base["Normal"], fontName="Helvetica-Bold",
                                fontSize=7.8, leading=10, textColor=NAVY),
        "code": ParagraphStyle("bcode", parent=base["Normal"], fontName="Courier",
                               fontSize=7.6, leading=10.5, textColor=colors.HexColor("#a5f3fc")),
        "caption": ParagraphStyle("bcap", parent=base["Normal"], fontSize=8, leading=11,
                                  textColor=SLATE, alignment=TA_CENTER, spaceAfter=8),
    }


def _header_band(report_data: dict[str, Any], engine: dict[str, Any], styles: dict) -> Table:
    text = [
        [Paragraph("◈ BioLens — Comprehensive Bioinformatics Report", styles["title"])],
        [Paragraph(
            f"Run {_esc(report_data['run_id'])} &nbsp;|&nbsp; {_esc(report_data['generated_at'])} "
            f"&nbsp;|&nbsp; Engine: {_esc(engine.get('engine', 'unknown'))} "
            f"&nbsp;|&nbsp; Model: {_esc(report_data['interpretation'].get('model') or 'heuristic')}",
            styles["subtitle"])],
    ]
    t = Table(text, colWidths=[176 * mm])
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), NAVY),
        ("LEFTPADDING", (0, 0), (-1, -1), 14),
        ("RIGHTPADDING", (0, 0), (-1, -1), 14),
        ("TOPPADDING", (0, 0), (0, 0), 14),
        ("BOTTOMPADDING", (0, 1), (0, 1), 14),
        ("LINEBELOW", (0, 0), (-1, 0), 0, NAVY),
    ]))
    return t


def _section_heading(text: str, styles: dict):
    return [Paragraph(_esc(text), styles["h1"]), HRFlowable(width="100%", color=TEAL, thickness=1.2, spaceAfter=6)]


def _data_table(columns: list[str], rows: list[list[Any]], styles: dict,
                col_widths: list[float] | None = None, max_rows: int = 30):
    header = [Paragraph(_esc(c), styles["cellh"]) for c in columns[:12]]
    body = []
    for row in rows[:max_rows]:
        body.append([Paragraph(_esc(v)[:90], styles["cell"]) for v in row[:12]])
    ncols = len(header)
    width = 176.0
    widths = col_widths[:ncols] if col_widths and len(col_widths) >= ncols else [width / ncols] * ncols
    t = Table([header] + body, colWidths=[w * mm for w in widths], repeatRows=1, hAlign="LEFT")
    style = [
        ("BACKGROUND", (0, 0), (-1, 0), LIGHT),
        ("GRID", (0, 0), (-1, -1), 0.4, LINE),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("TOPPADDING", (0, 0), (-1, -1), 3.5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 3.5),
        ("LEFTPADDING", (0, 0), (-1, -1), 4),
        ("RIGHTPADDING", (0, 0), (-1, -1), 4),
    ]
    for i in range(1, len(body) + 1):
        if i % 2 == 0:
            style.append(("BACKGROUND", (0, i), (-1, i), colors.HexColor("#fafcff")))
    t.setStyle(TableStyle(style))
    return t


def _figure(run_dir: Path, path: str, styles: dict):
    img_path = run_dir / path
    if not img_path.exists():
        return []
    try:
        with Image.open(img_path) as im:
            w, h = im.size
        target_w = 172 * mm
        target_h = target_w * h / w
        if target_h > 105 * mm:
            target_h = 105 * mm
            target_w = target_h * w / h
        return [RLImage(str(img_path), width=target_w, height=target_h)]
    except Exception:  # noqa: BLE001
        return []


def build_pdf_report(report_data: dict[str, Any], run_dir: Path) -> Path:
    out = run_dir / "report.pdf"
    styles = _styles()
    engine_path = run_dir / "engine.json"
    engine = json.loads(engine_path.read_text(encoding="utf-8")) if engine_path.exists() else {"engine": "unknown"}
    insight = report_data["interpretation"].get("primary_insights", {})
    story: list[Any] = []

    story.append(_header_band(report_data, engine, styles))
    story.append(Spacer(1, 12))

    # Executive summary
    story += _section_heading("1. Executive Summary", styles)
    verdict = str(insight.get("quality_verdict", "REVIEW"))
    v_color = {"PASS": GREEN, "REVIEW": AMBER, "FAIL": ROSE}.get(verdict.upper(), SLATE)
    v_table = Table([[Paragraph(f"QC VERDICT: {_esc(verdict.upper())}",
                                ParagraphStyle("v", parent=styles["cellh"], textColor=colors.white))]],
                    colWidths=[52 * mm])
    v_table.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), v_color),
                                 ("TOPPADDING", (0, 0), (-1, -1), 4),
                                 ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
                                 ("LEFTPADDING", (0, 0), (-1, -1), 8)]))
    story.append(v_table)
    story.append(Spacer(1, 6))
    story.append(Paragraph(_esc(insight.get("executive_summary", "")), styles["body"]))
    story.append(Paragraph(
        f"<b>Primary workflow:</b> {_esc(report_data['plan'].get('primary_workflow'))} "
        f"({_esc(report_data['plan'].get('source', 'heuristic'))}, "
        f"confidence {report_data['plan'].get('confidence', 'n/a')}) — "
        f"{_esc(report_data['plan'].get('rationale', ''))}", styles["small"]))
    if insight.get("key_findings"):
        story.append(Paragraph("Key Findings", styles["h2"]))
        for f in insight["key_findings"][:6]:
            story.append(Paragraph(f"• {_esc(f)}", styles["body"]))
    if insight.get("biological_interpretation"):
        story.append(Paragraph("Interpretation", styles["h2"]))
        story.append(Paragraph(_esc(insight["biological_interpretation"]), styles["body"]))

    valid_results = [r for r in report_data["results"] if "error" not in r]
    toc = " &nbsp;·&nbsp; ".join(
        f"{i}. {_esc(r.get('title', r['workflow']))}" for i, r in enumerate(valid_results, start=2)
    )
    if toc:
        story.append(Spacer(1, 6))
        story.append(Paragraph(f"<b>Contents:</b> {toc} &nbsp;·&nbsp; Next Steps &nbsp;·&nbsp; Provenance", styles["small"]))

    # Per-workflow results
    by_workflow = report_data["interpretation"].get("insights_by_workflow", {})
    idx = 2
    for res in valid_results:
        story.append(PageBreak())
        story += _section_heading(f"{idx}. {res.get('title', res['workflow'])} ({res['workflow']})", styles)
        idx += 1
        wf_insight = by_workflow.get(res.get("workflow"), {})
        if wf_insight.get("quality_verdict") or wf_insight.get("key_findings"):
            verdict = str(wf_insight.get("quality_verdict", "REVIEW"))
            story.append(Paragraph(
                f"<b>AI-assisted workflow verdict:</b> {_esc(verdict)} "
                f"({_esc(wf_insight.get('consensus', 'deterministic'))})", styles["small"]))
            for f in wf_insight.get("key_findings", [])[:3]:
                story.append(Paragraph(f"• {_esc(f)}", styles["small"]))
            story.append(Spacer(1, 4))
        kpi_rows = [list(res.get("summary", {}).items())[i:i + 4]
                    for i in range(0, max(1, len(res.get("summary", {}))), 4)]
        if kpi_rows and any(kpi_rows):
            kpi_cells = [[Paragraph(f"<b>{_esc(k)}</b><br/><font size=12>{_esc(v)}</font>", styles["cell"])
                          for k, v in row] for row in kpi_rows]
            t = Table(kpi_cells, colWidths=[44 * mm] * max(len(r) for r in kpi_cells), hAlign="LEFT")
            t.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), LIGHT),
                                   ("BOX", (0, 0), (-1, -1), 0.5, LINE),
                                   ("INNERGRID", (0, 0), (-1, -1), 0.5, LINE),
                                   ("TOPPADDING", (0, 0), (-1, -1), 6),
                                   ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
                                   ("LEFTPADDING", (0, 0), (-1, -1), 7)]))
            story.append(t)
            story.append(Spacer(1, 8))
        if res.get("quality_flags"):
            story.append(Paragraph("Quality Control Checks", styles["h2"]))
            story.append(_data_table(["Status", "Check", "Detail"],
                                     [[f["severity"].upper(), f["check"], f["message"]]
                                      for f in res["quality_flags"]],
                                     styles, [20, 42, 114], max_rows=20))
        for fig in res.get("figures", [])[:4]:
            story.append(Spacer(1, 6))
            story += _figure(run_dir, fig["path"], styles)
            story.append(Paragraph(_esc(fig["title"]) + (" — " + _esc(fig["caption"]) if fig.get("caption") else ""),
                                   styles["caption"]))
        for table in res.get("tables", [])[:4]:
            story.append(Paragraph(f"{_esc(table['title'])} ({table['n_total']} rows)", styles["h2"]))
            story.append(_data_table(table["columns"], table["rows"], styles, max_rows=22))
            story.append(Paragraph(f"Full table: {_esc(table['filename'])}", styles["small"]))

    # Next steps
    story.append(PageBreak())
    story += _section_heading(f"{idx}. Recommended Next Steps", styles)
    idx += 1
    for step in insight.get("recommended_next_steps", [])[:6]:
        story.append(Paragraph(
            f"<b>[{_esc(str(step.get('priority', 'medium')).upper())}] {_esc(step.get('action', ''))}</b>",
            styles["body"]))
        if step.get("tool"):
            cmd = Table([[Paragraph(_esc(step["tool"]), styles["code"])]], colWidths=[176 * mm])
            cmd.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), NAVY),
                                     ("TOPPADDING", (0, 0), (-1, -1), 6),
                                     ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
                                     ("LEFTPADDING", (0, 0), (-1, -1), 8)]))
            story.append(cmd)
        if step.get("reason"):
            story.append(Paragraph(_esc(step["reason"]), styles["small"]))
        story.append(Spacer(1, 6))

    if insight.get("caveats_and_risks"):
        story.append(Paragraph("Caveats & Limitations", styles["h2"]))
        for c in insight["caveats_and_risks"][:6]:
            story.append(Paragraph(f"• {_esc(c)}", styles["body"]))

    # Provenance
    story += _section_heading(f"{idx}. Methods & Provenance", styles)
    story.append(Paragraph(
        f"Orchestration engine: {_esc(engine.get('engine'))}. "
        f"Interpretation: {_esc(report_data['interpretation'].get('model') or 'deterministic heuristics')} "
        f"({_esc(insight.get('consensus', 'n/a'))}). "
        "All computations ran locally; uploaded data were not transmitted off this machine.", styles["body"]))
    story.append(_data_table(
        ["File", "Type", "Bytes", "SHA-256 (prefix)"],
        [[f["name"], f["kind"], f"{f['size_bytes']:,}", f["sha256"][:20] + "…"]
         for f in report_data["manifest"]["files"]],
        styles, [62, 30, 28, 56], max_rows=30))
    story.append(Spacer(1, 10))
    story.append(Paragraph(
        "BioLens — research decision-support tool. Verify experimental design and biological claims "
        "against primary literature before publication.", styles["small"]))

    def _decorate(canvas, doc):
        canvas.saveState()
        canvas.setFont("Helvetica", 7.5)
        canvas.setFillColor(SLATE)
        canvas.drawString(17 * mm, 10 * mm, f"BioLens · {report_data['run_id']}")
        canvas.drawRightString(193 * mm, 10 * mm, f"Page {doc.page}")
        canvas.setStrokeColor(LINE)
        canvas.line(17 * mm, 13 * mm, 193 * mm, 13 * mm)
        canvas.restoreState()

    doc = SimpleDocTemplate(
        str(out), pagesize=A4, leftMargin=17 * mm, rightMargin=17 * mm,
        topMargin=14 * mm, bottomMargin=18 * mm,
        title=f"BioLens Report {report_data['run_id']}", author="BioLens",
    )
    doc.build(story, onFirstPage=_decorate, onLaterPages=_decorate)
    return out
