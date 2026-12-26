"""
植物 CYP450 多源数据采集与标准化 — CrewAI 串行工作流。

默认使用 OpenAI 兼容 API（LiteLLM + CrewAI），无需本机大模型。

运行前:
  0) Python 版本须为 3.10–3.13（CrewAI 尚不支持 3.14；若 `python3 --version` 为 3.14+，请用 conda/pyenv 创建 3.12 环境）
  1) pip install -r requirements.txt
  2) 在本目录编辑 `.env`（已为你生成空模板；亦可复制 `.env.example` 为 `.env`）填入 API Key；
       或手动 export：OPENAI_API_KEY=sk-...
       已存在于操作系统的环境变量不会被 .env 覆盖（override=False）。
  3) 可选环境变量（OpenAI 兼容网关，默认 yh.m7ai.com）:
       OPENAI_API_BASE   默认 https://yh.m7ai.com/v1
       OPENAI_MODEL      默认 gpt-4o-mini
       LLM_BACKEND       默认 openai（可选 deepseek / ollama）
       若出现 SSL UNEXPECTED_EOF：见 .env.example 中「网络 / SSL」一节（绕过代理、强制 IPv4 或临时关闭校验）。
  4) 若以后有本机 Ollama，可改用本地:
       export LLM_BACKEND=ollama
       export OLLAMA_MODEL=qwen2.5:7b
       export OLLAMA_BASE_URL=http://127.0.0.1:11434
  5) 数据路径:
       P450_DB_CACHE       默认本目录 data/sample_db_cache.json
       P450_LIT_PDF        推荐：你的文献 PDF；自动转为 output/literature_from_pdf/*.md 供抽取
       P450_PDF_ENGINE     默认 auto：PyMuPDF 分栏块；禁止把旧 pdfplumber 缓存喂给 Crew/Qwen
       P450_LIT_SNIPPET    无 PDF 时用 txt/md 片段；默认 data/sample_literature_snippet.txt
  6) 文献智能体多源阅读（Crew 任务 2）:
       设置 P450_RESEARCH_QUERY（Europe PMC 检索式，传入智能体）；默认 CYP450 AND (triterpene OR saponin) AND plant。
       即使只有一个关键词也可（如 Paris polyphylla）；智能体必须先调用 fetch_literature_corpus 拉多篇摘要，再读本地 txt。
  6b) Crew 交付六列表 **基因 | 酶 | 底物 | 产物 | 反应类型 | 证据** → output/crew_workflow_tables.md。
       默认 P450_LIT_EXTRACT_SOURCE=snippet_pmids（只读用户 txt + 片段内 PMID/DOI，避免广搜混文献）；
       P450_CREW_MERGE_DB_CACHE=0（默认不把示例 JSON 缓存并入最终表）。
  7) 文献 DOI/PMID 表格与 PDF（Crew 结束后自动执行）:
       文献标识表默认 P450_LITERATURE_TABLE_SCOPE=user_snippet（仅 txt 内 DOI/PMID，与 Crew 对齐）；广搜设 scope=full；写 CSV/MD/PDF。

执行:
  python p450_data_crew.py
  python p450_data_crew.py --literature-only   # 跳过 Crew，仅跑 DOI/PMID 表格与下载
  python p450_data_crew.py --bulk-download     # 分页检索约 1000 篇并批量下 PDF（见 P450_BULK_*）
  python p450_data_crew.py --bulk-download-pmids [uniprot_plant_p450_pmids.txt]  # 按 PMID 列表批量下 PDF
  python p450_data_crew.py --bulk-retry        # 对失败/缺 PDF 的条目重新下载
  python p450_data_crew.py --bulk-campaigns    # 经典三战役（萜类/生物碱/黄酮）
  python p450_data_crew.py --bulk-campaigns-defense  # 四类代谢物（芥子油苷/甾体激素/氰苷/异黄酮）
  python p450_data_crew.py --bulk-campaigns-elite     # 五大物种靶向战役（人参/罂粟/红豆杉/豆科IFS/玉米Bx）
  python p450_data_crew.py --bulk-campaign glucosinolates|triterpene_saponins|bia_mia_alkaloids|...
  python p450_data_crew.py --export-campaign-missing all_elite   # 五战役待手动下载合并表
  python p450_data_crew.py --export-campaign-missing all_defense   # 四类待手动下载清单
  python p450_data_crew.py --export-all-missing                  # 全部清单合并待手动下载表
  python p450_data_crew.py --export-strategy12-missing           # 仅策略一+策略二待手动下载表
  python p450_data_crew.py --export-strategy3-missing            # 仅策略三待手动下载表
  python p450_data_crew.py --continue-literature                 # 重试+检索+汇总待手动下载
  python p450_data_crew.py --run-literature-strategies           # 三套策略（实验验证+明星代谢物+综述参考文献）
  python p450_data_crew.py --mine-review-references              # 仅策略三：综述参考文献挖掘
  python p450_data_crew.py --pdf-to-md /path/to/paper.pdf   # 仅将 PDF 转为 Markdown
  python p450_data_crew.py --probe-pdfs                     # 探测 output/pdfs 下 PDF 能否提取文字
  python p450_data_crew.py --extract-pdf-corpus             # 从 output/pdfs 全部 PDF 结构化抽取
  python p450_data_crew.py --extract-pdf-new                # 仅抽取尚未入库的新 PDF（增量）
  python p450_data_crew.py --merge-reaction-sources          # 合并当前抽取表与历史备份（去重，新表优先）
  python p450_data_crew.py --clean-reactions               # 清洗已有 CSV（去噪音、枚举、补标题）
  python p450_data_crew.py --enrich-bio                    # PubChem + UniProt（物种/立体化学/失败池）
  python p450_data_crew.py --validate-mass                 # RDKit 分子量差（默认 reactions_enriched_latest.csv）
  python p450_data_crew.py --fill-smiles-llm               # [旧] LLM 直接猜 SMILES
  python p450_data_crew.py --fill-smiles-synonyms          # LLM 提取同义词 + API 级联（推荐）
  python p450_data_crew.py --retry-missing-smiles          # 仅重试 MISSING_STRUCTURE（新清洗规则，无 LLM）
  python p450_data_crew.py --merge-manual-smiles           # 将 manual_smiles 合并进 enriched 表
  python p450_data_crew.py --export-gold                   # RDKit ΔMass 放宽规则 → reactions_gold_standard.csv
  python p450_data_crew.py --annotate-compound-status      # Partial / Resolved 结构状态
  python p450_data_crew.py --annotate-species              # 标注物种状态（假物种/缺物种/有效）
  python p450_data_crew.py --classify-reactions            # 四维网状分类（Taxonomy/Chemical/Mechanism/Tier）
  python p450_data_crew.py --fill-taxonomy                   # NCBI Taxonomy 批量补全属 TaxID
  python p450_data_crew.py --build-plant-taxonomy            # 三渠道植物分类字典（NCBI/WFO/FASTA）
  python p450_data_crew.py --fill-chemical-ontology        # ClassyFire 化学本体（P450_CLASSYFIRE_ENABLED=1）
  python p450_data_crew.py --species-salvage               # 优先读 literature_from_pdf/*.md + LLM 审查（需 API）
  python p450_data_crew.py --species-salvage-light         # 轻量正则打捞（ai_notes，无 LLM）
  python p450_data_crew.py --build-local-cyp-index         # 建本地 CYP 序列索引（+可选 UniProt 快照）
  python p450_data_crew.py --fill-sequences-local          # 用本地索引补 enriched 表缺 FASTA 行
  python p450_data_crew.py --export-family-genes alkaloids # 导出 CYP80/CYP719… 基因列表
  python p450_data_crew.py --bulk-campaign-family alkaloids # 家族靶向 Europe PMC 战役
  python p450_data_crew.py --prune-extract-zero-done       # 从断点文件移除零行 PDF
  python p450_data_crew.py --list-extract-zero-rows        # 生成零行 PDF 重跑列表
  python p450_data_crew.py --acquire-literature            # PubMed 检索+摘要过滤+OA 下载（Gold 前置采集）
  P450_PDF_EXTRACT_RERUN_LIST=output/extract_pdf_zero_rows_rerun.txt \\
    python p450_data_crew.py --extract-pdf-new             # 仅重跑列表内 PDF

Web 文献输入页（需先 pip install -r requirements.txt）:
  cd plant_cyp450_crew && uvicorn web_app:app --host 127.0.0.1 --port 8765
  浏览器访问 http://127.0.0.1:8765/
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from typing import Any

# CrewAI 仅支持 Python 3.10–3.13；3.14+ 无法从 PyPI 安装当前约束的 crewai 版本。
if sys.version_info < (3, 10) or sys.version_info >= (3, 14):
    sys.stderr.write(
        "错误：当前 Python 为 %s。本项目 Crew 依赖需要 Python 3.10–3.13（不支持 3.14+）。\n\n"
        "建议：用 3.13 重建虚拟环境后安装依赖，例如：\n"
        "  cd plant_cyp450_crew && rm -rf venv && python3.13 -m venv venv && source venv/bin/activate\n"
        "  pip install -r requirements.txt && python p450_data_crew.py\n"
        "若已安装 Anaconda，可将 python3.13 换为 /opt/anaconda3/bin/python3.13 。\n"
        % ".".join(str(x) for x in sys.version_info[:3])
    )
    raise SystemExit(1)

try:
    from crewai import Agent, Crew, LLM, Process, Task
    from crewai.tools import tool
except ModuleNotFoundError as e:
    if getattr(e, "name", None) == "crewai" or (e.msg and "crewai" in e.msg):
        sys.stderr.write(
            "未安装 crewai。请在 Python 3.10–3.13 环境中执行：\n"
            "  pip install -r requirements.txt\n"
        )
    raise
from dotenv import load_dotenv

from literature_pipeline import run_literature_identifiers_pipeline

_REPO_ROOT = Path(__file__).resolve().parent
# 从项目根目录 .env 加载环境变量（不覆盖已在 shell 中 export 的变量）
load_dotenv(_REPO_ROOT / ".env", override=False)


def _env_flag(name: str) -> bool:
    v = (os.environ.get(name) or "").strip().lower()
    return v in ("1", "true", "yes", "on")


def _env_flag_any(*names: str) -> bool:
    for name in names:
        if _env_flag(name):
            return True
    return False


def _normalize_openai_api_base(url: str) -> str:
    """OpenAI 兼容网关统一为 …/v1 形式。"""
    base = (url or "").strip().rstrip("/")
    if not base:
        return "https://yh.m7ai.com/v1"
    if not base.endswith("/v1"):
        base = f"{base}/v1"
    return base


def _llm_litellm_extras() -> dict:
    """
    缓解部分环境下访问 LLM 网关时的 TLS EOF：代理、IPv6、证书链等。
    通过环境变量控制，详见 .env.example。
    """
    extra: dict[str, Any] = {}

    if _env_flag_any("LLM_PIN_CERTIFI_CA", "DEEPSEEK_PIN_CERTIFI_CA"):
        try:
            import certifi

            ca = certifi.where()
            if os.path.isfile(ca):
                os.environ.setdefault("SSL_CERT_FILE", ca)
                os.environ.setdefault("REQUESTS_CA_BUNDLE", ca)
        except ImportError:
            pass

    if _env_flag_any("LLM_BYPASS_PROXY", "DEEPSEEK_BYPASS_PROXY"):
        cur = (os.environ.get("NO_PROXY") or os.environ.get("no_proxy") or "").strip()
        hosts = ("yh.m7ai.com", "*.m7ai.com", "api.deepseek.com", "*.deepseek.com")
        parts = [p.strip() for p in cur.split(",") if p.strip()]
        for h in hosts:
            if h not in parts:
                parts.append(h)
        merged = ",".join(parts)
        os.environ["NO_PROXY"] = merged
        os.environ["no_proxy"] = merged

    if _env_flag_any("LLM_DISABLE_SYSTEM_PROXY", "DEEPSEEK_DISABLE_SYSTEM_PROXY"):
        for k in list(os.environ.keys()):
            if k.upper() in ("HTTP_PROXY", "HTTPS_PROXY", "ALL_PROXY"):
                os.environ.pop(k, None)

    ssl_raw = (os.environ.get("LLM_SSL_VERIFY") or os.environ.get("DEEPSEEK_SSL_VERIFY") or "").strip()
    if ssl_raw:
        low = ssl_raw.lower()
        if low in ("0", "false", "no", "off"):
            extra["ssl_verify"] = False
        elif low in ("1", "true", "yes", "on"):
            extra["ssl_verify"] = True
        elif os.path.isfile(ssl_raw):
            extra["ssl_verify"] = ssl_raw

    try:
        import litellm

        if _env_flag("LITELLM_FORCE_IPV4"):
            litellm.force_ipv4 = True
    except ImportError:
        pass

    return extra


# 在首次 LLM 调用前应用进程级环境（代理 / 证书 / IPv4）
_LLM_EXTRAS = _llm_litellm_extras()


def _default_db_cache() -> Path:
    return _REPO_ROOT / "data" / "sample_db_cache.json"


def _default_lit_path() -> Path:
    return _REPO_ROOT / "data" / "sample_literature_snippet.txt"


def _openai_model_needs_drop_params(model: str) -> list[str]:
    """部分新模型（如 gpt-5.x）不支持 stop / temperature。"""
    m = model.lower().split("/")[-1]
    if m.startswith("gpt-5") or m.startswith("o3") or m.startswith("o4"):
        return ["stop", "temperature"]
    return ["stop"]


def build_llm():
    """
    按 LLM_BACKEND 选择后端：默认 openai（OpenAI 兼容网关）；deepseek / ollama 为可选。
    """
    backend = (os.environ.get("LLM_BACKEND") or "openai").strip().lower()
    temperature = float(os.environ.get("LLM_TEMPERATURE", "0.1"))

    if backend in ("openai", "cloud", "api"):
        api_key = (os.environ.get("OPENAI_API_KEY") or os.environ.get("DEEPSEEK_API_KEY") or "").strip()
        if not api_key:
            raise RuntimeError(
                "未检测到 API Key：请设置环境变量 OPENAI_API_KEY 后重试。"
            )
        base_url = _normalize_openai_api_base(
            os.environ.get("OPENAI_API_BASE")
            or os.environ.get("OPENAI_BASE_URL")
            or "https://yh.m7ai.com/v1"
        )
        raw = (os.environ.get("OPENAI_MODEL") or "gpt-4o-mini").strip()
        # CrewAI 走 LiteLLM，须带厂商前缀，例如 openai/gpt-4o-mini
        if "/" in raw:
            model = raw
        else:
            model = f"openai/{raw}"
        drop_params = _openai_model_needs_drop_params(model)
        temp = None if "temperature" in drop_params else temperature

        return LLM(
            model=model,
            api_key=api_key,
            base_url=base_url,
            api_base=base_url,
            temperature=temp,
            additional_drop_params=drop_params,
            **_LLM_EXTRAS,
        )

    if backend == "deepseek":
        api_key = (os.environ.get("DEEPSEEK_API_KEY") or os.environ.get("OPENAI_API_KEY") or "").strip()
        if not api_key:
            raise RuntimeError(
                "未检测到 API Key：请设置环境变量 DEEPSEEK_API_KEY（或 OPENAI_API_KEY）后重试。"
            )
        base_url = (os.environ.get("DEEPSEEK_API_BASE") or "https://api.deepseek.com").rstrip("/")
        raw = (os.environ.get("DEEPSEEK_MODEL") or "deepseek-chat").strip()
        model = raw if "/" in raw else f"deepseek/{raw}"

        return LLM(
            model=model,
            api_key=api_key,
            base_url=base_url,
            api_base=base_url,
            temperature=temperature,
            **_LLM_EXTRAS,
        )

    if backend == "ollama":
        model_name = os.environ.get("OLLAMA_MODEL", "qwen2.5:7b").strip()
        api_base = os.environ.get("OLLAMA_BASE_URL", "http://127.0.0.1:11434").rstrip("/")
        return LLM(
            model=f"ollama/{model_name}",
            api_base=api_base,
            base_url=api_base,
            temperature=temperature,
        )

    raise RuntimeError(f"不支持的 LLM_BACKEND={backend!r}，请使用 openai、deepseek 或 ollama。")


@tool
def read_plant_cyp_db_cache(path: str = "") -> str:
    """
    读取本地「公共库缓存」JSON（模拟 UniProt / KEGG 等汇总结果）。
    若 path 为空，则读取环境变量 P450_DB_CACHE 或内置示例文件。
    """
    p = Path(path.strip()) if path.strip() else Path(os.environ.get("P450_DB_CACHE", str(_default_db_cache())))
    if not p.is_file():
        return json.dumps({"error": "cache_not_found", "path": str(p)}, ensure_ascii=False)
    return p.read_text(encoding="utf-8")


@tool
def read_literature_snippet(path: str = "") -> str:
    """
    读取当前文献正文（优先 P450_LIT_PDF 转成的 Markdown，否则 P450_LIT_SNIPPET / 示例 txt）。
    path 非空时仅读取该文件（须为 .txt 或 .md）。
    """
    if path.strip():
        p = Path(path.strip()).expanduser()
        if not p.is_file():
            return json.dumps({"error": "literature_not_found", "path": str(p)}, ensure_ascii=False)
        from literature_pipeline import strip_comment_lines
        from literature_text import ensure_layout_markdown

        p = ensure_layout_markdown(p, repo_root=_REPO_ROOT)
        return strip_comment_lines(p.read_text(encoding="utf-8"))
    from literature_text import literature_text_for_llm

    text, src, kind = literature_text_for_llm(_REPO_ROOT)
    header = f"【文献来源: {kind} | {src}】\n\n"
    return header + text


@tool
def convert_pdf_to_literature_markdown(pdf_path: str = "", output_md_path: str = "") -> str:
    """
    将 PDF 转为 Markdown 并写入 output/literature_from_pdf/（或 output_md_path）。
    pdf_path 为空时使用环境变量 P450_LIT_PDF。
    返回写入路径与字符数摘要。
    """
    from literature_text import pdf_to_markdown

    raw = (pdf_path or os.environ.get("P450_LIT_PDF") or "").strip()
    if not raw:
        return json.dumps(
            {"error": "no_pdf", "hint": "请传入 pdf_path 或设置 P450_LIT_PDF"},
            ensure_ascii=False,
        )
    pdf = Path(raw).expanduser()
    out = Path(output_md_path.strip()).expanduser() if output_md_path.strip() else None
    try:
        md = pdf_to_markdown(pdf, out, repo_root=_REPO_ROOT)
        body = md.read_text(encoding="utf-8")
        return json.dumps(
            {
                "ok": True,
                "markdown_path": str(md.resolve()),
                "chars": len(body),
                "pages_hint": body.count("## 第 "),
            },
            ensure_ascii=False,
        )
    except Exception as e:
        return json.dumps({"error": str(e)[:300]}, ensure_ascii=False)


@tool
def fetch_literature_corpus(query: str, max_results: int = 18) -> str:
    """
    通过 Europe PMC 按检索式批量拉取多篇文献的标题与摘要片段，供后续抽取。
    即使 query 仅为单个关键词或标签，也会返回多条命中文献（条数上限由 max_results 控制，建议 12-25）。
    注意：广域检索易混入与用户指定文献无关的论文；若需对齐用户 txt，请用 fetch_user_literature_context。
    """
    from literature_pipeline import format_literature_corpus_for_llm

    n = int(max_results)
    return format_literature_corpus_for_llm(query.strip(), max(1, min(n, 50)))


@tool
def fetch_user_literature_context(path: str = "") -> str:
    """
    围绕用户文献：正文来自 PDF→md 或 snippet；并只拉正文中 PMID/DOI 的 Europe PMC 摘要。
    path 非空时仅用该 .txt/.md 文件内容。
    """
    from literature_pipeline import format_user_snippet_literature_for_llm
    from literature_text import literature_text_for_llm

    if path.strip():
        p = Path(path.strip()).expanduser()
        if not p.is_file():
            return json.dumps({"error": "literature_not_found", "path": str(p)}, ensure_ascii=False)
        from literature_pipeline import strip_comment_lines

        text = strip_comment_lines(p.read_text(encoding="utf-8"))
        src_note = str(p.resolve())
    else:
        text, src, kind = literature_text_for_llm(_REPO_ROOT)
        src_note = f"{kind} | {src}"
    header = f"【当前文献正文来源: {src_note}】\n\n"
    return header + format_user_snippet_literature_for_llm(text)


def _lit_extract_source() -> str:
    """snippet_pmids（默认）| snippet_only | full_corpus"""
    v = (os.environ.get("P450_LIT_EXTRACT_SOURCE") or "snippet_pmids").strip().lower()
    if v in ("snippet_only", "user_snippet", "snippet"):
        return "snippet_only"
    if v in ("full_corpus", "corpus", "broad", "full"):
        return "full_corpus"
    return "snippet_pmids"


def _crew_merge_db_cache() -> bool:
    v = (os.environ.get("P450_CREW_MERGE_DB_CACHE") or "0").strip().lower()
    return v in ("1", "true", "yes", "on")


def _lit_table_rules(md_cols: str) -> str:
    from plant_p450_scope import (
        CHAIN_OF_THOUGHT_RULE,
        CLAIM_SENTENCE_RULE,
        BM3_MUTANT_RULE,
        NEGATIVE_EVIDENCE_RULE,
        NEGATIVE_EXTRACTION_PROMPTS,
        NON_P450_PATHWAY_RULE,
        PARALOG_EXTRACTION_RULE,
        REACTION_DIRECTION_RULE,
        SECTION_AWARE_EXTRACTION_RULE,
        SEQUENCE_IDENTIFICATION_RULE,
        active_extraction_scope_brief,
    )

    return (
        f"6) **收录范围**：\n{active_extraction_scope_brief()}\n"
        f"7) **否定催化（Negative Evidence）**：\n{NEGATIVE_EVIDENCE_RULE}\n"
        f"7b) **Claim 原文句**：\n{CLAIM_SENTENCE_RULE}\n"
        f"7c) **BM3 突变体**：\n{BM3_MUTANT_RULE}\n"
        f"8) **非 P450 通路伙伴**：\n{NON_P450_PATHWAY_RULE}\n"
        f"9) **旁系同源穷举**：\n{PARALOG_EXTRACTION_RULE}\n"
        f"10) **序列登录号（极其重要）**：\n{SEQUENCE_IDENTIFICATION_RULE}\n"
        f"11) **反面教材（Hard negative prompts）**：\n{NEGATIVE_EXTRACTION_PROMPTS}\n"
        f"12) **思维链 CoT（抽取前必答）**：\n{CHAIN_OF_THOUGHT_RULE}\n"
        f"13) **反应方向句法**：\n{REACTION_DIRECTION_RULE}\n"
        f"14) **章节定位 Section-aware**：\n{SECTION_AWARE_EXTRACTION_RULE}\n"
        "   在证据列末尾附加 GenBank/UniProt 登录号（如 GenBank:LC422681），便于后续 NCBI 拉取 FASTA。\n"
        "   在证据列注明章节来源，如 Section:Results。\n"
        "15) **化合物全称**：底物/产物禁止裸缩写 CL/CLA；须写 carlactone、carlactonoic acid 等全称。\n"
        "16) **辅因子**：若实验使用 PAPS/NADPH 等，在证据列注明 Cofactor:PAPS。\n"
        "17) **否定催化**：含 not involved / no detection 须在证据列标注 Polarity:Negative。\n"
        "18) **文献对齐**：证据中的 PMID/DOI 须来自工具返回正文；勿写入其他文献中的反应。\n"
        "19) **引用句隔离**：证据句若以 [14] 或 (Han et al., 2018) 结尾，视为背景引用，"
        "evidence 写 Pathway_inference，不得标 In vitro。\n"
        f"20) 表头**必须恰好**为：{md_cols}；次行为 |---|---|---|---|---|---| 。\n"
        "21) 不要输出 JSON；除表格外仅可有一行简短标题（可选）。"
    )


@tool
def lookup_pubchem_smiles(compound_name: str) -> str:
    """
    通过 PubChem 按化合物名称查询 Canonical SMILES（自动规范化英文名，遵守访问频率限制）。
    返回 JSON：{query, smiles, error}。
    """
    from bio_enrich import get_smiles_from_pubchem, normalize_compound_name

    q = normalize_compound_name(compound_name)
    if not q:
        return json.dumps(
            {"error": "empty_or_invalid_name", "input": compound_name},
            ensure_ascii=False,
        )
    smi = get_smiles_from_pubchem(q)
    return json.dumps({"query": q, "smiles": smi}, ensure_ascii=False)


@tool
def lookup_uniprot_fasta(
    gene_name: str,
    organism_name: str = "",
    taxonomy_id: str = "3193",
    genbank_id: str = "",
) -> str:
    """
    查询酶 FASTA：若提供 GenBank 登录号（如 OP096437）则 NCBI 直连；否则 UniProt → 本地/NCBI 兜底。
    返回 JSON，含 uniprot_accession、genbank_id、query_mode、species_warning。
    """
    from bio_enrich import get_enzyme_entry_with_local_fallback, normalize_enzyme_query

    g = normalize_enzyme_query(gene_name)
    if not g and not (genbank_id or "").strip():
        return json.dumps(
            {"error": "invalid_gene", "input": gene_name},
            ensure_ascii=False,
        )
    ent = get_enzyme_entry_with_local_fallback(
        g or (genbank_id or "").strip(),
        organism_name=organism_name or "",
        taxonomy_id=taxonomy_id or "3193",
        genbank_id=genbank_id or "",
    )
    fa = ent.get("enzyme_fasta") or ""
    preview = (fa[:300] + "...") if fa and len(fa) > 300 else fa
    return json.dumps(
        {
            "gene": g,
            "genbank_id": ent.get("genbank_id") or genbank_id,
            "organism_name": organism_name,
            "taxonomy_id": taxonomy_id,
            "found": bool(fa),
            "fasta_preview": preview,
            "uniprot_accession": ent.get("uniprot_accession"),
            "uniprot_organism": ent.get("uniprot_organism"),
            "query_mode": ent.get("query_mode"),
            "sequence_source": ent.get("sequence_source"),
            "species_warning": ent.get("species_warning"),
        },
        ensure_ascii=False,
    )


@tool
def smiles_inchikey_stub(smiles: str) -> str:
    """
    若已安装 RDKit，则返回 Canonical SMILES 与 InChIKey；否则返回占位说明，避免硬依赖阻断流程。
    """
    s = (smiles or "").strip()
    if not s:
        return json.dumps({"error": "empty_smiles"}, ensure_ascii=False)
    try:
        from rdkit import Chem  # type: ignore
        from rdkit.Chem.inchi import MolToInchiKey  # type: ignore

        mol = Chem.MolFromSmiles(s)
        if mol is None:
            return json.dumps({"error": "invalid_smiles", "input": s}, ensure_ascii=False)
        cano = Chem.MolToSmiles(mol)
        ik = MolToInchiKey(mol)
        return json.dumps({"canonical_smiles": cano, "inchikey": ik}, ensure_ascii=False)
    except Exception:
        return json.dumps(
            {
                "note": "RDKit 未安装或解析失败；请 pip install rdkit-pypi 后重试。",
                "input_smiles": s,
            },
            ensure_ascii=False,
        )


def build_crew():
    llm = build_llm()

    db_miner = Agent(
        role="高级生物信息学数据矿工",
        goal=(
            "从本地缓存读取植物 CYP450 相关条目，并整理为固定的「酶–底物–产物–反应类型–证据」"
            "五列表格行（产物缺失时明确标注）。"
        ),
        backstory=(
            "你精通生物信息学数据库与 REST 检索式构建；当前阶段先用工具读取本地缓存，"
            "输出人类可读的 Markdown 管道表，列名与列数必须与任务说明完全一致。"
        ),
        verbose=True,
        allow_delegation=False,
        llm=llm,
        tools=[read_plant_cyp_db_cache],
    )

    lit_extractor = Agent(
        role="植物次生代谢文献挖掘专家",
        goal=(
            "从文献中抽取**植物 CYP450 相关催化反应**（酶–底物–产物–反应类型–证据）；"
            "实验验证、异源表达、通路或综述中明确写到具体 CYP 与反应类型的均可收录；"
            "并从 Data Availability / Accession Numbers 章节提取 GenBank 核酸/蛋白登录号；"
            "穷举所有 paralog/homolog（如 SbMAX1b/c/d），弱活性亦各占一行；"
            "识别否定催化（not involved / no detection）并标注 Negative_Result；"
            "非 P450 伙伴（如 LGS1+PAPS）标注 Non_P450_Pathway_Partner。"
        ),
        backstory=(
            "你熟悉文献计量与系统综述工作流：不会把「只读一个 txt」当作文献检索的终点；"
            "你会主动调用 fetch_literature_corpus 扩大覆盖面，再精读本地片段。"
            "你绝不会漏读文末登录号表：LC422681、OP096437 这类编号必须写入证据列。"
            "发现主活性酶后仍会继续扫描全文，抽取所有旁系同源催化条目。"
            "你能识别语义否定，避免把「酶+代谢物共现」误当催化活性。"
            "你拒绝通路图缩写（DC/KO/OC）作为酶名；拒绝把 tissue culture 当 in vitro assay；"
            "拒绝把引用他人工作的句子（[14]、Smith et al., 2018）标为本刊 In vitro 主实验。"
            "抽取前先在脑中完成 CoT 三问（是否 CYP？是否本刊主实验？底物→产物是否有方向动词？）。"
            "优先 Results / Abstract / Materials and Methods 中的证据；Introduction/Discussion 多为背景引用。"
        ),
        verbose=True,
        allow_delegation=False,
        llm=llm,
        tools=[
            convert_pdf_to_literature_markdown,
            fetch_user_literature_context,
            fetch_literature_corpus,
            read_literature_snippet,
        ],
    )

    data_qc = Agent(
        role="计算化学数据质控与标准化专家",
        goal=(
            "合并数据库表与文献表为单一交付物：固定六列「基因 | 酶 | 底物 | 产物 | 反应类型 | 证据」，"
            "消解别名、合并重复行，证据列需可追溯（含 PMID/DOI 与实验类型如 in vitro / KO）。"
        ),
        backstory=(
            "你以数据交付规格要求自己：列名固定、不得增删列；必要时用化学工具核对名称，"
            "仍将结果压缩进六列单元格。禁止用 JSON 作为最终交付格式。"
        ),
        verbose=True,
        allow_delegation=False,
        llm=llm,
        tools=[smiles_inchikey_stub],
    )

    _MD_REACTION_COLS = "基因 | 酶 | 底物 | 产物 | 反应类型 | 证据"
    lit_mode = _lit_extract_source()
    merge_db = _crew_merge_db_cache()

    task_1_db_mining = Task(
        description=(
            "1) 调用工具 read_plant_cyp_db_cache（path 可留空使用默认路径）读取本地缓存。\n"
            "2) 将缓存中每条「基因–底物」关系展开为表格行（一个 known_substrates 元素一行；"
            "同一基因多条底物则多行）。\n"
            "3) 最终只输出一张 **Markdown 管道表格**，表头**必须恰好**为（顺序不可改、不得增删列）：\n"
            f"   {_MD_REACTION_COLS}\n"
            "   次行为分隔行 |---|---|---|---|---|---| 。\n"
            "4) 列填写约定：\n"
            "   - 基因：缓存字段 gene_name（及文中其它基因 ID 若有）。\n"
            "   - 酶：CYP/细胞色素 P450 酶名；与基因相同可重复填写。\n"
            "   - 底物：来自缓存的底物名称或骨架描述。\n"
            "   - 产物：若缓存未给出具体产物，填「未在缓存标注」或「-」。\n"
            "   - 反应类型：若缓存无反应细节，填「不详」或「数据库记录未分解」；若有简述可写入。\n"
            "   - 证据：写「本地缓存」并附 pdb_ids（无则写「无 PDB」）。\n"
            "5) 单元格内禁止未转义的竖线 |；不要输出 JSON、不要 ```json 代码块；除表格外仅可有一行标题（可选）。"
        ),
        expected_output=f"一张 Markdown 表，表头恰为：{_MD_REACTION_COLS}。",
        agent=db_miner,
    )

    if lit_mode == "snippet_only":
        task_2_desc = (
            "1) **只**调用 read_literature_snippet（path 可留空）；**禁止**调用 fetch_literature_corpus。\n"
            "2) 根据片段列出所有**植物 CYP450 催化反应**（每条一行）；反应类型如羟基化、氧化、环氧化等。\n"
            "3) 证据写「用户片段」并尽量带 PMID/DOI（若有）；预测/综述归因须在证据中注明。\n"
            f"{_lit_table_rules(_MD_REACTION_COLS)}"
        )
    elif lit_mode == "full_corpus":
        task_2_desc = (
            "0) 调用 fetch_literature_corpus：query 为「{research_query}」，max_results=18。\n"
            "1) 再调用 read_literature_snippet（path 可留空）。\n"
            "2) 收录各篇文献中**植物 CYP450 催化反应**；证据 PMID/DOI 须来自工具返回。\n"
            "3) 每条反应占一行；产物未写明则填「文中未报告产物」或「-」。\n"
            f"{_lit_table_rules(_MD_REACTION_COLS)}"
        )
    else:
        task_2_desc = (
            "0) 若配置了 P450_LIT_PDF，可先调用 convert_pdf_to_literature_markdown（path 可留空）确保 PDF 已转为 md。\n"
            "1) **必须先**调用 fetch_user_literature_context（path 可留空）；"
            "**禁止**调用 fetch_literature_corpus（避免广域检索混入无关文献）。\n"
            "2) 可选再调用 read_literature_snippet 核对，但以 fetch_user_literature_context 输出为准。\n"
            "3) 表格行须来自工具输出正文；收录**植物 CYP450 催化反应**（范围见任务说明）。\n"
            f"{_lit_table_rules(_MD_REACTION_COLS)}"
        )

    task_2_lit_extraction = Task(
        description=task_2_desc,
        expected_output=f"一张 Markdown 表，表头恰为：{_MD_REACTION_COLS}；证据 PMID/DOI 须来自工具返回。",
        agent=lit_extractor,
    )

    if merge_db:
        task_3_desc = (
            f"1) 阅读「任务1」（本地缓存）与「任务2」（用户文献）两张表（表头均为 {_MD_REACTION_COLS}）。\n"
            "2) 合并去重；**任务2 中文献行优先**；任务1 行在「证据」列标明「本地缓存」。\n"
            "3) 不得引入任务1/2 工具输出中未出现的 PMID/DOI。\n"
            "4) 最终只输出一张表，表头与上相同（六列）；禁止 JSON、禁止第七列。"
        )
        task_3_ctx = [task_1_db_mining, task_2_lit_extraction]
    else:
        task_3_desc = (
            f"1) **仅**依据「任务2」的 Markdown 表整理（表头 {_MD_REACTION_COLS}）；**忽略任务1** 的本地缓存表。\n"
            "2) 去重、统一别名；不得新增任何 PMID/DOI 或反应行。\n"
            "3) 最终只输出一张表；禁止 JSON、禁止第六列。"
        )
        task_3_ctx = [task_2_lit_extraction]

    task_3_standardization = Task(
        description=task_3_desc,
        expected_output=f"单张合并表，表头恰为：{_MD_REACTION_COLS}（与用户文献一致）。",
        agent=data_qc,
        context=task_3_ctx,
    )

    return Crew(
        agents=[db_miner, lit_extractor, data_qc],
        tasks=[task_1_db_mining, task_2_lit_extraction, task_3_standardization],
        process=Process.sequential,
        verbose=True,
    )


def _crew_output_text(result: Any) -> str:
    """从 Crew kickoff 返回值中取可写入文件的文本。"""
    for name in ("raw", "output", "result"):
        if hasattr(result, name):
            v = getattr(result, name)
            if v is not None and str(v).strip():
                return str(v)
    return str(result)


def _print_literature_source() -> None:
    from literature_text import ensure_literature_markdown, resolve_literature_text

    try:
        md = ensure_literature_markdown(_REPO_ROOT)
        if md is not None:
            print(f"文献 PDF 已转为 Markdown: {md.resolve()}")
        _text, src, kind = resolve_literature_text(_REPO_ROOT)
        print(f"文献正文将使用: [{kind}] {src}（约 {len(_text)} 字符）")
    except FileNotFoundError as e:
        print(f"警告: {e}")


def main() -> None:
    # 减少向 telemetry 上报失败时的噪音；非交互 stdin 时跳过首次 traces 询问（避免长时间等待）
    os.environ.setdefault("CREWAI_DISABLE_TELEMETRY", "true")
    if not sys.stdin.isatty():
        os.environ.setdefault("CREWAI_TESTING", "true")

    _print_literature_source()
    print("开始执行 CYP450 多源数据采集与标准化工作流（CrewAI）...")
    print(
        f"文献抽取模式: {_lit_extract_source()} ；合并本地缓存: {'是' if _crew_merge_db_cache() else '否'}"
    )
    crew = build_crew()
    research_query = os.environ.get(
        "P450_RESEARCH_QUERY",
        "CYP450 AND (triterpene OR saponin) AND plant",
    ).strip()
    result = crew.kickoff(inputs={"research_query": research_query})
    print("\n==============================================")
    print("最终输出概览：")
    print("==============================================")
    print(result)

    crew_md = _REPO_ROOT / "output" / "crew_workflow_tables.md"
    crew_md.parent.mkdir(parents=True, exist_ok=True)
    crew_md.write_text(
        "# Crew 工作流汇总输出（Markdown 表格）\n\n" + _crew_output_text(result) + "\n",
        encoding="utf-8",
    )
    print(f"\nCrew 汇总已写入: {crew_md.resolve()}")
    print("\n==============================================")
    print("文献 DOI / PMID 与下载结果（与反应表同一文献范围）")
    print("==============================================")
    from literature_pipeline import _literature_table_scope

    print(f"文献标识表范围: {_literature_table_scope()}")
    _rows, csv_path, md_path, md_table = run_literature_identifiers_pipeline(None, _REPO_ROOT)
    print(md_table)
    print(f"\nCSV 已写入: {csv_path.resolve()}")
    print(f"Markdown 已写入: {md_path.resolve()}")
    print(f"PDF 目录: {(_REPO_ROOT / 'output' / 'pdfs').resolve()}")
    print(
        f"\n对齐说明：催化反应表 → {crew_md.name} ；文献元数据表 → {md_path.name} 。"
        " 默认二者均只围绕 P450_LIT_SNIPPET；若文献表行数仍很多，请在 .env 设 P450_LITERATURE_TABLE_SCOPE=user_snippet 并勿填广域 P450_EPMC_QUERY。"
    )


def _run_literature_table_only() -> None:
    _print_literature_source()
    print("仅执行文献 DOI/PMID 提取与下载（跳过 Crew）...")
    _rows, csv_path, md_path, md_table = run_literature_identifiers_pipeline(None, _REPO_ROOT)
    print(md_table)
    print(f"\nCSV 已写入: {csv_path.resolve()}")
    print(f"Markdown 已写入: {md_path.resolve()}")
    print(f"PDF 目录: {(_REPO_ROOT / 'output' / 'pdfs').resolve()}")


def _run_acquire_literature() -> None:
    from literature_acquire import run_literature_acquire

    print("文献前置采集：检索 → 摘要漏斗 → OA/DOI 下载 → 待抽取列表…")
    stats = run_literature_acquire(_REPO_ROOT)
    print(f"完成: {stats}")


def _run_bulk_download() -> None:
    from literature_bulk_download import run_bulk_download

    print("批量文献下载（Europe PMC 分页 + PDF）…")
    run_bulk_download(_REPO_ROOT)


def _run_bulk_download_pmids() -> None:
    from pathlib import Path

    from literature_bulk_download import run_bulk_download_pmids

    args = [a for a in sys.argv[1:] if a != "--bulk-download-pmids"]
    pmid_file = Path(args[0]).expanduser() if args else None
    if pmid_file and not pmid_file.is_absolute():
        pmid_file = _REPO_ROOT / pmid_file
    print("按 PMID 列表批量下载 PDF（Europe PMC 元数据 + 自动抓取）…")
    run_bulk_download_pmids(_REPO_ROOT, pmid_file=pmid_file)


def _run_bulk_retry() -> None:
    from literature_bulk_download import run_bulk_retry

    print("重试失败/缺失的 PDF 下载…")
    run_bulk_retry(_REPO_ROOT)


def _run_bulk_campaign(campaign_id: str) -> None:
    from literature_campaigns import run_campaign_download

    run_campaign_download(_REPO_ROOT, campaign_id)


def _run_bulk_campaigns() -> None:
    from literature_campaigns import list_campaigns, run_all_campaigns

    print(list_campaigns())
    run_all_campaigns(_REPO_ROOT)


def _run_bulk_campaigns_defense() -> None:
    from literature_campaigns import list_campaigns, run_defense_campaigns

    print(list_campaigns())
    run_defense_campaigns(_REPO_ROOT)


def _run_bulk_campaigns_elite() -> None:
    from literature_campaigns import list_campaigns, run_elite_campaigns

    print(list_campaigns())
    run_elite_campaigns(_REPO_ROOT)


def _run_export_campaign_missing(campaign_id: str) -> None:
    from literature_campaigns import export_missing_ids

    export_missing_ids(_REPO_ROOT, campaign_id)


def _run_export_all_missing() -> None:
    from literature_campaigns import export_all_manual_download_pending

    export_all_manual_download_pending(_REPO_ROOT)


def _run_export_strategy12_missing() -> None:
    from literature_campaigns import export_strategy12_manual_download_pending

    export_strategy12_manual_download_pending(_REPO_ROOT)


def _run_export_strategy3_missing() -> None:
    from literature_campaigns import export_strategy3_manual_download_pending

    export_strategy3_manual_download_pending(_REPO_ROOT)


def _run_continue_literature() -> None:
    from literature_campaigns import run_continue_literature

    retry = (os.environ.get("P450_CONTINUE_RETRY") or "1").strip().lower() not in (
        "0",
        "false",
        "no",
    )
    search = (os.environ.get("P450_CONTINUE_SEARCH") or "1").strip().lower() not in (
        "0",
        "false",
        "no",
    )
    run_continue_literature(_REPO_ROOT, retry=retry, search=search)


def _run_literature_strategies() -> None:
    from literature_campaigns import run_literature_strategies

    run_literature_strategies(_REPO_ROOT)


def _run_mine_review_references() -> None:
    from literature_review_refs import mine_review_references

    mine_review_references(
        _REPO_ROOT,
        max_reviews=int(os.environ.get("P450_REVIEW_MINE_MAX", "25") or "25"),
        years_back=int(os.environ.get("P450_REVIEW_MINE_YEARS", "5") or "5"),
    )
    from literature_campaigns import export_all_manual_download_pending

    export_all_manual_download_pending(_REPO_ROOT)


def _run_merge_reaction_sources() -> None:
    from reaction_merge import run_merge_reaction_sources

    print("合并当前反应表与历史抽取表（去重，新表优先）…")
    merged_csv, merged_md, stats = run_merge_reaction_sources(_REPO_ROOT)
    print(
        f"主表 {stats['primary_rows']} 行 + 历史 {stats['secondary_rows']} 行 "
        f"→ 合并 {stats['merged_rows']} 行（历史独有 +{stats['added_from_secondary']}）"
    )
    print(f"  主表: {stats['primary_path']}")
    print(f"  历史: {stats['legacy_path']}")
    print(f"合并 CSV: {merged_csv.resolve()}")
    print(f"合并 MD:  {merged_md.resolve()}")
    if stats.get("main_replaced"):
        print(f"已覆盖主表: {stats['main_csv']}")


def _run_clean_reactions() -> None:
    from reaction_normalize import run_clean_pipeline

    fetch = (os.environ.get("P450_CLEAN_FETCH_TITLES") or "1").strip().lower() not in (
        "0",
        "false",
        "no",
    )
    print("清洗反应表（去噪音、标准化枚举、空值、补文献标题）…")
    rows, csv_path, md_path, stats = run_clean_pipeline(_REPO_ROOT, fetch_titles=fetch)
    print(f"输入 {stats['input']} 行 → 保留 {stats['kept']} 行")
    print(f"  丢弃噪音: {stats['noise_dropped']}，丢弃非CYP/无效: {stats['non_cyp_dropped']}")
    print(f"CSV: {csv_path.resolve()}")
    print(f"MD:  {md_path.resolve()}")


def _run_enrich_bio() -> None:
    from bio_enrich import enrich_reaction_table

    print("生信注释：PubChem（Isomeric SMILES）+ UniProt（物种优先）…")
    out, stats = enrich_reaction_table(_REPO_ROOT)
    print(f"已写入: {out.resolve()}")


def _run_validate_mass() -> None:
    from reaction_mass_validate import run_mass_validation

    print("RDKit 分子量差验证（底物/产物 SMILES）…")
    run_mass_validation(_REPO_ROOT)


def _run_fill_smiles_llm() -> None:
    from llm_smiles_fill import fill_miss_csv_with_llm

    print("LLM 补全 PubChem 失败池 SMILES…")
    fill_miss_csv_with_llm(_REPO_ROOT)


def _run_fill_smiles_synonyms(*, retry_missing: bool = False) -> None:
    from llm_synonym_fill import fill_miss_with_synonym_cascade

    if retry_missing:
        print("MISSING_STRUCTURE 重试：API 级联 only（PubChem/CIR/OPSIN/ChEBI + 新名称清洗）…")
    else:
        print("LLM 同义词提取 + API 级联（PubChem/CIR/OPSIN/ChEBI）…")
    fill_miss_with_synonym_cascade(_REPO_ROOT, retry_missing=retry_missing)


def _run_retry_missing_smiles() -> None:
    _run_fill_smiles_synonyms(retry_missing=True)


def _run_merge_manual_smiles() -> None:
    from llm_smiles_fill import merge_manual_smiles_into_enriched

    inp = (
        os.environ.get("P450_ENRICH_OUTPUT") or "output/reactions_enriched_latest.csv"
    ).strip()
    p = Path(inp)
    path = p if p.is_absolute() else (_REPO_ROOT / p)
    merge_manual_smiles_into_enriched(_REPO_ROOT, enriched_csv=path)


def _run_export_gold() -> None:
    from reaction_mass_validate import export_gold_standard, run_mass_validation

    print("放宽 ΔMass 规则验证并导出黄金标准集…")
    run_mass_validation(_REPO_ROOT)
    export_gold_standard(_REPO_ROOT)


def _run_annotate_compound_status() -> None:
    from compound_status import (
        annotate_compound_miss_pool,
        annotate_enriched_structure_status,
    )

    annotate_compound_miss_pool(_REPO_ROOT)
    annotate_enriched_structure_status(_REPO_ROOT)


def _run_annotate_species() -> None:
    from species_salvage import annotate_species_in_table

    print("物种状态标注（valid / missing / fake_garbage / …）…")
    annotate_species_in_table(_REPO_ROOT)


def _run_classify_reactions() -> None:
    from reaction_classify import run_classify_pipeline

    print("四维网状分类（Taxonomy / Chemical / Mechanism / Data Tier）…")
    run_classify_pipeline(_REPO_ROOT)


def _run_fill_taxonomy() -> None:
    from ncbi_taxonomy import fill_genus_taxonomy_batch

    lim = int(os.environ.get("P450_TAXONOMY_LIMIT", "0") or "0")
    print("NCBI Taxonomy 批量补全属级 TaxID + 科…")
    fill_genus_taxonomy_batch(_REPO_ROOT, limit=lim)
    print("建议随后运行: p450_data_crew.py --classify-reactions")


def _run_build_plant_taxonomy() -> None:
    from plant_taxonomy_registry import build_plant_taxonomy_registry, registry_stats

    dl = (os.environ.get("P450_TAXDUMP_DOWNLOAD") or "").strip().lower() in (
        "1",
        "true",
        "yes",
    )
    use_taxdump = (os.environ.get("P450_TAXDUMP_SKIP") or "").strip().lower() not in (
        "1",
        "true",
        "yes",
    )
    use_wfo = (os.environ.get("P450_WFO_SKIP") or "").strip().lower() not in (
        "1",
        "true",
        "yes",
    )
    print(
        "构建植物分类注册表（渠道一 NCBI taxdump / 渠道二 WFO / 渠道三 FASTA 快照）…"
    )
    reg = build_plant_taxonomy_registry(
        _REPO_ROOT,
        use_taxdump=use_taxdump,
        download_taxdump_if_missing=dl,
        use_wfo=use_wfo,
        use_fasta=True,
    )
    meta = reg.get("meta") or {}
    print(
        f"完成：物种 {meta.get('species_count')}；同义词索引 {meta.get('synonym_count')}；"
        f"来源 {meta.get('sources')}"
    )
    print(f"JSON: {(_REPO_ROOT / 'data/plant_species_registry.json').resolve()}")
    print(f"CSV:  {(_REPO_ROOT / 'data/plant_species_registry.csv').resolve()}")
    print(f"属表: {(_REPO_ROOT / 'data/plant_genus_taxonomy.json').resolve()}")
    print(f"统计: {registry_stats(_REPO_ROOT)}")
    print("建议随后运行: p450_data_crew.py --classify-reactions")


def _run_fill_chemical_ontology() -> None:
    from chemical_ontology_fetch import fill_chemical_ontology_in_csv

    lim = int(os.environ.get("P450_ONTOLOGY_LIMIT", "0") or "0")
    print("化学本体增强（关键词 + 可选 ClassyFire）…")
    fill_chemical_ontology_in_csv(_REPO_ROOT, limit=lim)
    print("建议随后运行: p450_data_crew.py --classify-reactions")


def _run_species_salvage() -> None:
    from species_salvage import run_species_salvage_batch

    print("物种打捞：优先读本机 .md 缓存 + LLM 推断 + 审查（无 md 再读 PDF）…")
    run_species_salvage_batch(_REPO_ROOT)


def _run_species_salvage_light() -> None:
    from species_salvage_light import run_species_salvage_light

    print("轻量物种打捞：从 ai_notes / 标题正则提取拉丁双名（无 LLM）…")
    out, n = run_species_salvage_light(_REPO_ROOT)
    if n:
        print("建议随后运行: p450_data_crew.py --classify-reactions")
    else:
        print(f"无需更新或已是最新 → {out}")


def _run_build_local_cyp_index() -> None:
    from pcpd_sequence_db import build_and_save_index

    fetch = "--fetch-uniprot" in sys.argv
    print("构建本地植物 CYP 序列索引（PCPD FASTA + 可选 UniProt 快照）…")
    build_and_save_index(_REPO_ROOT, fetch_uniprot=fetch)


def _run_fill_sequences_local() -> None:
    from pcpd_sequence_db import fill_missing_sequences_in_csv

    args = [a for a in sys.argv[1:] if a not in ("--fill-sequences-local",)]
    csv_arg = args[0] if args else None
    csv_path = Path(csv_arg).expanduser() if csv_arg else None
    if csv_path and not csv_path.is_absolute():
        csv_path = _REPO_ROOT / csv_path
    fill_missing_sequences_in_csv(_REPO_ROOT, csv_path=csv_path)


def _run_export_family_genes() -> None:
    from pcpd_sequence_db import FAMILY_PRESETS, export_family_gene_list

    args = [a for a in sys.argv[1:] if a != "--export-family-genes"]
    if not args:
        print("用法: --export-family-genes alkaloids|terpenoids|CYP80,CYP719")
        print(f"预设: {', '.join(FAMILY_PRESETS)}")
        raise SystemExit(1)
    raw = args[0].strip()
    if raw in FAMILY_PRESETS:
        families = [raw]
    else:
        families = [x.strip() for x in raw.split(",") if x.strip()]
    export_family_gene_list(_REPO_ROOT, families)


def _run_bulk_campaign_family() -> None:
    from pcpd_sequence_db import FAMILY_PRESETS, run_family_literature_campaign

    args = [a for a in sys.argv[1:] if a != "--bulk-campaign-family"]
    if not args:
        print("用法: --bulk-campaign-family alkaloids|CYP80,CYP719")
        raise SystemExit(1)
    raw = args[0].strip()
    families = [raw] if raw in FAMILY_PRESETS else [x.strip() for x in raw.split(",") if x.strip()]
    target = 300
    if len(args) > 1:
        try:
            target = int(args[1])
        except ValueError:
            pass
    run_family_literature_campaign(_REPO_ROOT, families, target=target)


def _run_extract_pdf_corpus(*, only_new: bool = False) -> None:
    from pdf_corpus_extract import batch_extract_from_pdf_dir

    try:
        llm = build_llm()
    except Exception as e:
        print(f"无法初始化 LLM（{e}），将使用规则兜底抽取。")
        llm = None
    rows, md_path, csv_path = batch_extract_from_pdf_dir(
        _REPO_ROOT, llm=llm, only_new=only_new
    )
    print(f"\n共 {len(rows)} 行反应记录。")
    print(f"Markdown: {md_path.resolve()}")
    print(f"CSV: {csv_path.resolve()}")
    crew_md = _REPO_ROOT / "output" / "crew_workflow_tables.md"
    crew_md.write_text(
        "# 已下载 PDF 批量提取（文献标题 | 文献ID | 基因 | 酶 | 底物 | 产物 | 反应类型 | 证据）\n\n"
        + md_path.read_text(encoding="utf-8")
        + "\n",
        encoding="utf-8",
    )
    print(f"已同步写入: {crew_md.resolve()}")


def _run_probe_pdfs() -> None:
    from literature_text import write_downloaded_pdfs_probe_report

    out = write_downloaded_pdfs_probe_report(_REPO_ROOT)
    print(f"探测报告已写入: {out.resolve()}")
    print(out.read_text(encoding="utf-8")[:2500])


def _run_pdf_to_md_only() -> None:
    from literature_text import pdf_to_markdown

    args = [a for a in sys.argv[1:] if a != "--pdf-to-md"]
    pdf_raw = (args[0] if args else os.environ.get("P450_LIT_PDF") or "").strip()
    if not pdf_raw:
        print("用法: python p450_data_crew.py --pdf-to-md /path/to/paper.pdf")
        print("  或在 .env 设置 P450_LIT_PDF 后直接: python p450_data_crew.py --pdf-to-md")
        raise SystemExit(1)
    md = pdf_to_markdown(Path(pdf_raw).expanduser(), repo_root=_REPO_ROOT)
    print(f"已写入: {md.resolve()}")


if __name__ == "__main__":
    if "--extract-pdf-corpus" in sys.argv:
        _run_extract_pdf_corpus(only_new=False)
    elif "--extract-pdf-new" in sys.argv:
        _run_extract_pdf_corpus(only_new=True)
    elif "--probe-pdfs" in sys.argv:
        _run_probe_pdfs()
    elif "--mine-mibig-wanted" in sys.argv:
        sys.path.insert(0, str(_REPO_ROOT / "scripts"))
        from mine_mibig_wanted import main as mine_mibig_wanted

        mine_mibig_wanted()
    elif "--harvest-biosynth-microbe" in sys.argv:
        sys.path.insert(0, str(_REPO_ROOT / "scripts"))
        from harvest_biosynth_microbe import main as harvest_biosynth_microbe

        harvest_biosynth_microbe()
    elif "--pdf-to-md" in sys.argv:
        _run_pdf_to_md_only()
    elif "--literature-only" in sys.argv:
        _run_literature_table_only()
    elif "--bulk-download" in sys.argv:
        _run_bulk_download()
    elif "--bulk-download-pmids" in sys.argv:
        _run_bulk_download_pmids()
    elif "--bulk-retry" in sys.argv:
        _run_bulk_retry()
    elif "--bulk-campaigns" in sys.argv:
        _run_bulk_campaigns()
    elif "--bulk-campaigns-defense" in sys.argv:
        _run_bulk_campaigns_defense()
    elif "--bulk-campaigns-elite" in sys.argv:
        _run_bulk_campaigns_elite()
    elif "--export-campaign-missing" in sys.argv:
        args = [a for a in sys.argv[1:] if a != "--export-campaign-missing"]
        cid = (args[0] if args else "all").strip()
        _run_export_campaign_missing(cid)
    elif "--export-all-missing" in sys.argv:
        _run_export_all_missing()
    elif "--export-strategy12-missing" in sys.argv:
        _run_export_strategy12_missing()
    elif "--export-strategy3-missing" in sys.argv:
        _run_export_strategy3_missing()
    elif "--continue-literature" in sys.argv:
        _run_continue_literature()
    elif "--run-literature-strategies" in sys.argv:
        _run_literature_strategies()
    elif "--mine-review-references" in sys.argv:
        _run_mine_review_references()
    elif "--bulk-campaign" in sys.argv:
        args = [a for a in sys.argv[1:] if a != "--bulk-campaign"]
        if not args:
            from literature_campaigns import CAMPAIGN_ORDER

            print(
                "用法: python p450_data_crew.py --bulk-campaign "
                + "|".join(CAMPAIGN_ORDER)
            )
            raise SystemExit(1)
        _run_bulk_campaign(args[0])
    elif "--merge-reaction-sources" in sys.argv:
        _run_merge_reaction_sources()
    elif "--clean-reactions" in sys.argv:
        _run_clean_reactions()
    elif "--enrich-bio" in sys.argv:
        _run_enrich_bio()
    elif "--validate-mass" in sys.argv:
        _run_validate_mass()
    elif "--fill-smiles-llm" in sys.argv:
        _run_fill_smiles_llm()
    elif "--fill-smiles-synonyms" in sys.argv:
        _run_fill_smiles_synonyms()
    elif "--retry-missing-smiles" in sys.argv:
        _run_retry_missing_smiles()
    elif "--merge-manual-smiles" in sys.argv:
        _run_merge_manual_smiles()
    elif "--export-gold" in sys.argv:
        _run_export_gold()
    elif "--annotate-compound-status" in sys.argv:
        _run_annotate_compound_status()
    elif "--annotate-species" in sys.argv:
        _run_annotate_species()
    elif "--classify-reactions" in sys.argv:
        _run_classify_reactions()
    elif "--fill-taxonomy" in sys.argv:
        _run_fill_taxonomy()
    elif "--build-plant-taxonomy" in sys.argv:
        _run_build_plant_taxonomy()
    elif "--fill-chemical-ontology" in sys.argv:
        _run_fill_chemical_ontology()
    elif "--species-salvage-light" in sys.argv:
        _run_species_salvage_light()
    elif "--species-salvage" in sys.argv:
        _run_species_salvage()
    elif "--build-local-cyp-index" in sys.argv:
        _run_build_local_cyp_index()
    elif "--fill-sequences-local" in sys.argv:
        _run_fill_sequences_local()
    elif "--export-family-genes" in sys.argv:
        _run_export_family_genes()
    elif "--bulk-campaign-family" in sys.argv:
        _run_bulk_campaign_family()
    elif "--prune-extract-zero-done" in sys.argv:
        from pdf_corpus_extract import prune_extract_done_remove_zero_rows

        prune_extract_done_remove_zero_rows(_REPO_ROOT)
    elif "--list-extract-zero-rows" in sys.argv:
        from pdf_corpus_extract import write_zero_row_rerun_list

        write_zero_row_rerun_list(_REPO_ROOT)
    elif "--acquire-literature" in sys.argv:
        _run_acquire_literature()
    else:
        main()
