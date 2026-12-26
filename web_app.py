"""
本地 Web：文献文本输入 → DOI/PMID 表格 + CSV（可选 Europe PMC 检索）。

启动（需在 plant_cyp450_crew 目录、已配置 .env）:
  uvicorn web_app:app --reload --host 127.0.0.1 --port 8765
浏览器打开: http://127.0.0.1:8765/
"""

from __future__ import annotations

from pathlib import Path

from dotenv import load_dotenv
from fastapi import FastAPI
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import HTMLResponse
from pydantic import BaseModel, Field

_ROOT = Path(__file__).resolve().parent
load_dotenv(_ROOT / ".env", override=False)

from literature_pipeline import run_literature_identifiers_for_web  # noqa: E402

app = FastAPI(title="Plant CYP450 文献表")
app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_methods=["*"],
    allow_headers=["*"],
)


class LiteratureTableIn(BaseModel):
    """
    前端 JSON。
    - theme：简单「检索主题」（关键词、物种名等），作为 Europe PMC 检索式；仅当 epmc_query 为 null（未传）时生效。
    - epmc_query：高级检索式；非空时覆盖 theme。未传且 theme 空时，默认仅 txt 内 DOI/PMID（与 P450_LITERATURE_TABLE_SCOPE=user_snippet 一致）。
      传 \"\" 表示不跑批量检索。
    """

    text: str = ""
    theme: str | None = None
    epmc_query: str | None = None
    epmc_max: int | None = Field(default=None, ge=1, le=100)
    extra_pmids: str | None = None


def _resolve_web_epmc_query(body: LiteratureTableIn) -> str | None:
    """
    返回 None：未指定检索式 → build_rows_from_text 按 .env 级联。
    返回 \"\"：显式不跑 Europe PMC 批量（仅正文/PMID 列表）。
    返回非空 str：本次使用的检索式。
    """
    if body.epmc_query is not None:
        stripped = body.epmc_query.strip()
        if stripped:
            return stripped
        return ""
    th = (body.theme or "").strip()
    if th:
        return th
    return None


@app.get("/", response_class=HTMLResponse)
def page() -> HTMLResponse:
    html_path = _ROOT / "static" / "index.html"
    return HTMLResponse(html_path.read_text(encoding="utf-8"))


@app.post("/api/literature/table")
def api_literature_table(body: LiteratureTableIn) -> dict:
    extra_list: list[str] | None = None
    if body.extra_pmids is not None and body.extra_pmids.strip():
        extra_list = [ln.strip() for ln in body.extra_pmids.splitlines() if ln.strip()]

    epmc_effective = _resolve_web_epmc_query(body)
    rows, csv_path, md_path, md = run_literature_identifiers_for_web(
        _ROOT,
        body.text or "",
        epmc_query=epmc_effective,
        epmc_max=body.epmc_max,
        extra_pmids=extra_list,
    )
    csv_text = csv_path.read_text(encoding="utf-8-sig")
    return {
        "ok": True,
        "row_count": len(rows),
        "rows": rows,
        "markdown": md,
        "markdown_path": str(md_path.resolve()),
        "csv_content": csv_text,
        "csv_filename": "literature_identifiers.csv",
        "markdown_filename": "literature_identifiers.md",
        "csv_path": str(csv_path.resolve()),
        "epmc_query_applied": epmc_effective,
        "epmc_query_source": (
            "epmc_query"
            if body.epmc_query is not None and (body.epmc_query or "").strip()
            else (
                "epmc_disabled"
                if body.epmc_query is not None
                else ("theme" if (body.theme or "").strip() else "env_cascade")
            )
        ),
    }
