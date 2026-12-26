"""
植物 CYP450 文献「战役模块」— 按代谢物类别分批检索 Europe PMC、下载 PDF、导出待手动下载清单。

用法见 scripts/run_literature_campaigns.sh 或：
  python p450_data_crew.py --bulk-campaign terpenoids
  python p450_data_crew.py --bulk-campaigns
  python p450_data_crew.py --export-campaign-missing all
"""

from __future__ import annotations

import csv
import os
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Iterator

from literature_bulk_download import run_bulk_download, run_bulk_retry

# 排除人/临床/细菌 BM3，避免冲垮植物 P450 焦点
_EXCLUDE_SUFFIX = (
    ' NOT (human OR clinical OR patient OR cancer OR "drug metabolism" '
    'OR CYP3A4 OR CYP2D6 OR CYP1A2 OR "P450 BM3" OR "Bacillus megaterium")'
)

CAMPAIGNS: dict[str, dict[str, Any]] = {
    "terpenoids": {
        "name_zh": "萜类战役（三萜/倍半萜/二萜）",
        "query": (
            '("cytochrome p450" OR CYP OR CYP450) AND '
            '("triterpene" OR "triterpene saponin" OR sesquiterpene OR diterpene OR terpenoid) AND '
            '("heterologous expression" OR yeast OR "Saccharomyces cerevisiae" OR '
            '"Nicotiana benthamiana" OR "in vitro" OR microsome OR "catalytic activity")'
            + _EXCLUDE_SUFFIX
        ),
        "target": 450,
        "manifest": "output/campaigns/terpenoids_manifest.csv",
        "missing_txt": "output/campaigns/terpenoids_manual_download.txt",
        "missing_csv": "output/campaigns/terpenoids_manual_download.csv",
    },
    "alkaloids": {
        "name_zh": "生物碱战役",
        "query": (
            '("cytochrome p450" OR CYP OR CYP450) AND '
            '(alkaloid OR benzylisoquinoline OR morphinan OR indole alkaloid) AND '
            '("catalytic activity" OR "heterologous expression" OR "in vitro" OR microsome)'
            + _EXCLUDE_SUFFIX
        ),
        "target": 350,
        "manifest": "output/campaigns/alkaloids_manifest.csv",
        "missing_txt": "output/campaigns/alkaloids_manual_download.txt",
        "missing_csv": "output/campaigns/alkaloids_manual_download.csv",
    },
    "phenylpropanoids": {
        "name_zh": "苯丙素/黄酮战役",
        "query": (
            '("cytochrome p450" OR CYP OR CYP450) AND '
            '(flavonoid OR lignin OR phenylpropanoid OR "cinnamic acid") AND '
            '("in vitro" OR microsome OR "catalytic activity" OR "heterologous expression")'
            + _EXCLUDE_SUFFIX
        ),
        "target": 350,
        "manifest": "output/campaigns/phenylpropanoids_manifest.csv",
        "missing_txt": "output/campaigns/phenylpropanoids_manual_download.txt",
        "missing_csv": "output/campaigns/phenylpropanoids_manual_download.csv",
    },
    # --- 四类防御/专属代谢物战役 ---
    "glucosinolates": {
        "name_zh": "十字花科芥子油苷（Glucosinolates）",
        "query": (
            '("cytochrome p450" OR CYP OR CYP450) AND '
            '(glucosinolate OR glucosinolates OR sinigrin OR glucoraphanin OR glucobrassicin OR '
            '"mustard oil glucoside" OR myrosinase) AND '
            '(Brassica OR crucifer OR Arabidopsis OR "in vitro" OR microsome OR '
            '"heterologous expression" OR "catalytic activity")'
            + _EXCLUDE_SUFFIX
        ),
        "target": 250,
        "manifest": "output/campaigns/glucosinolates_manifest.csv",
        "missing_txt": "output/campaigns/glucosinolates_manual_download.txt",
        "missing_csv": "output/campaigns/glucosinolates_manual_download.csv",
    },
    "sterol_hormones": {
        "name_zh": "植物激素与甾体（油菜素内酯/植物甾醇/醉茄内酯）",
        "query": (
            '("cytochrome p450" OR CYP OR CYP450) AND '
            '(brassinosteroid OR brassinolide OR castasterone OR phytosterol OR phytosterols OR '
            'sitosterol OR campesterol OR stigmasterol OR withanolide OR withanolides OR withaferin) AND '
            '("in vitro" OR microsome OR "catalytic activity" OR "heterologous expression" OR '
            'yeast OR "Saccharomyces cerevisiae")'
            + _EXCLUDE_SUFFIX
        ),
        "target": 250,
        "manifest": "output/campaigns/sterol_hormones_manifest.csv",
        "missing_txt": "output/campaigns/sterol_hormones_manual_download.txt",
        "missing_csv": "output/campaigns/sterol_hormones_manual_download.csv",
    },
    "cyanogenic_glycosides": {
        "name_zh": "氰苷防御物（Cyanogenic glycosides）",
        "query": (
            '("cytochrome p450" OR CYP OR CYP450) AND '
            '("cyanogenic glycoside" OR "cyanogenic glycosides" OR linamarin OR dhurrin OR '
            'prunasin OR lotaustralin OR amygdalin) AND '
            '(plant OR Arabidopsis OR cassava OR sorghum OR "in vitro" OR microsome OR '
            '"heterologous expression" OR "catalytic activity")'
            + _EXCLUDE_SUFFIX
        ),
        "target": 250,
        "manifest": "output/campaigns/cyanogenic_glycosides_manifest.csv",
        "missing_txt": "output/campaigns/cyanogenic_glycosides_manual_download.txt",
        "missing_csv": "output/campaigns/cyanogenic_glycosides_manual_download.csv",
    },
    "isoflavonoids": {
        "name_zh": "豆科异黄酮（Isoflavonoids）",
        "query": (
            '("cytochrome p450" OR CYP OR CYP450) AND '
            '(isoflavonoid OR isoflavonoids OR isoflavone OR genistein OR daidzein OR '
            'glyceollin OR formononetin OR medicarpin) AND '
            '(legume OR soybean OR "Glycine max" OR Medicago OR "in vitro" OR microsome OR '
            '"heterologous expression" OR "catalytic activity")'
            + _EXCLUDE_SUFFIX
        ),
        "target": 250,
        "manifest": "output/campaigns/isoflavonoids_manifest.csv",
        "missing_txt": "output/campaigns/isoflavonoids_manual_download.txt",
        "missing_csv": "output/campaigns/isoflavonoids_manual_download.csv",
    },
    # --- 五大物种靶向精英战役（高产 CYP 家族 + 明确底物/ΔMass 友好）---
    "triterpene_saponins": {
        "name_zh": "战役一·三萜皂苷（人参/甘草；CYP716/CYP72/CYP88）",
        "query": (
            '("cytochrome p450" OR CYP716 OR CYP72 OR CYP88D6 OR CYP88D) AND '
            '("Panax ginseng" OR "Panax notoginseng" OR "Glycyrrhiza uralensis" OR '
            '"Glycyrrhiza glabra" OR ginsenoside OR ginsenosides OR glycyrrhizin OR '
            'glycyrrhetinic OR "beta-amyrin" OR "beta-amyrin oxidase" OR '
            '"triterpene saponin" OR oleanolic) AND '
            '("in vitro" OR microsome OR "catalytic activity" OR "heterologous expression" OR '
            'yeast OR "Saccharomyces cerevisiae")'
            + _EXCLUDE_SUFFIX
        ),
        "target": 320,
        "manifest": "output/campaigns/triterpene_saponins_manifest.csv",
        "missing_txt": "output/campaigns/triterpene_saponins_manual_download.txt",
        "missing_csv": "output/campaigns/triterpene_saponins_manual_download.csv",
    },
    "bia_mia_alkaloids": {
        "name_zh": "战役二·BIA/MIA 生物碱（罂粟/蛇根木；CYP80/CYP719）",
        "query": (
            '("cytochrome p450" OR CYP80 OR CYP719 OR CYP82) AND '
            '("Papaver somniferum" OR "Rauvolfia serpentina" OR opium OR morphine OR '
            'codeine OR thebaine OR noscapine OR reserpine OR ajmaline OR '
            'strictosidine OR "benzylisoquinoline" OR "monoterpene indole alkaloid") AND '
            '("in vitro" OR microsome OR "catalytic activity" OR "heterologous expression" OR '
            '"Nicotiana benthamiana")'
            + _EXCLUDE_SUFFIX
        ),
        "target": 280,
        "manifest": "output/campaigns/bia_mia_alkaloids_manifest.csv",
        "missing_txt": "output/campaigns/bia_mia_alkaloids_manual_download.txt",
        "missing_csv": "output/campaigns/bia_mia_alkaloids_manual_download.csv",
    },
    "diterpene_elite": {
        "name_zh": "战役三·复杂二萜（红豆杉/雷公藤；CYP725/CYP720）",
        "query": (
            '("cytochrome p450" OR CYP725 OR CYP720 OR CYP868 OR CYP725A) AND '
            '(Taxus OR taxol OR paclitaxel OR "taxadiene" OR "taxoid" OR '
            '"Tripterygium wilfordii" OR triptolide OR celastrol) AND '
            '("in vitro" OR microsome OR "catalytic activity" OR "heterologous expression" OR '
            'hydroxylation OR epoxidation)'
            + _EXCLUDE_SUFFIX
        ),
        "target": 300,
        "manifest": "output/campaigns/diterpene_elite_manifest.csv",
        "missing_txt": "output/campaigns/diterpene_elite_manual_download.txt",
        "missing_csv": "output/campaigns/diterpene_elite_manual_download.csv",
    },
    "legume_ifs": {
        "name_zh": "战役四·豆科异黄酮 IFS（苜蓿/百脉根/大豆；CYP81/CYP93）",
        "query": (
            '("cytochrome p450" OR CYP93 OR CYP93C OR CYP81 OR "isoflavone synthase" OR '
            '"2-hydroxyisoflavanone synthase") AND '
            '(isoflavonoid OR isoflavone OR formononetin OR glyceollin OR daidzein OR genistein) AND '
            '("Medicago truncatula" OR "Lotus japonicus" OR "Glycine max" OR soybean OR legume OR '
            '"in vitro" OR microsome OR "catalytic activity" OR "heterologous expression")'
            + _EXCLUDE_SUFFIX
        ),
        "target": 260,
        "manifest": "output/campaigns/legume_ifs_manifest.csv",
        "missing_txt": "output/campaigns/legume_ifs_manual_download.txt",
        "missing_csv": "output/campaigns/legume_ifs_manual_download.csv",
    },
    "poaceae_defense": {
        "name_zh": "战役五·禾本科/木薯防御（玉米 Bx/氰苷；CYP79/CYP71C）",
        "query": (
            '("cytochrome p450" OR CYP79 OR CYP71C OR CYP OR CYP450) AND '
            '(benzoxazinoid OR benzoxazinoids OR DIMBOA OR DIBOA OR dhurrin OR linamarin OR '
            '"cyanogenic glycoside" OR "Bx1" OR "Bx2" OR "indole-3-glycerol") AND '
            '("Zea mays" OR maize OR "Manihot esculenta" OR cassava OR sorghum OR '
            '"in vitro" OR microsome OR "catalytic activity" OR "heterologous expression")'
            + _EXCLUDE_SUFFIX
        ),
        "target": 260,
        "manifest": "output/campaigns/poaceae_defense_manifest.csv",
        "missing_txt": "output/campaigns/poaceae_defense_manual_download.txt",
        "missing_csv": "output/campaigns/poaceae_defense_manual_download.csv",
    },
    # --- 三套高价值检索策略（PCYPCatDB 策展导向）---
    "experimental_validation": {
        "name_zh": "策略一·实验验证锚定检索（P450+plant+catalysis+in vitro/异源表达）",
        "query": "",  # filled from literature_search_strategy at import
        "target": 500,
        "strict_filter": True,
        "manifest": "output/campaigns/experimental_validation_manifest.csv",
        "missing_txt": "output/campaigns/experimental_validation_manual_download.txt",
        "missing_csv": "output/campaigns/experimental_validation_manual_download.csv",
    },
    "strategy2_terpenoid_stars": {
        "name_zh": "策略二·萜类明星代谢物（人参皂苷/青蒿素/紫杉醇/三萜）",
        "query": (
            '("cytochrome p450" OR CYP OR CYP450) AND '
            '(ginsenoside OR ginsenosides OR artemisinin OR artemisinic OR "Artemisia annua" OR '
            'paclitaxel OR taxol OR triterpene OR triterpenoid OR "taxadiene") AND '
            '(plant OR plants) AND '
            '("in vitro" OR "heterologous expression" OR microsome OR "catalytic activity" OR '
            '"Saccharomyces cerevisiae" OR "Nicotiana benthamiana")'
            + _EXCLUDE_SUFFIX
        ),
        "target": 400,
        "manifest": "output/campaigns/strategy2_terpenoid_stars_manifest.csv",
        "missing_txt": "output/campaigns/strategy2_terpenoid_stars_manual_download.txt",
        "missing_csv": "output/campaigns/strategy2_terpenoid_stars_manual_download.csv",
    },
    "strategy2_alkaloid_stars": {
        "name_zh": "策略二·生物碱明星（苄基异喹啉/单萜吲哚生物碱）",
        "query": (
            '("cytochrome p450" OR CYP80 OR CYP719 OR CYP82) AND '
            '("benzylisoquinoline alkaloid" OR "benzylisoquinoline" OR morphine OR codeine OR '
            'thebaine OR noscapine OR "monoterpene indole alkaloid" OR strictosidine OR '
            'ajmaline OR vinblastine OR vincristine) AND '
            '(plant OR "Papaver somniferum" OR "Catharanthus roseus" OR "Rauvolfia serpentina") AND '
            '("in vitro" OR "heterologous expression" OR microsome OR "catalytic activity")'
            + _EXCLUDE_SUFFIX
        ),
        "target": 350,
        "manifest": "output/campaigns/strategy2_alkaloid_stars_manifest.csv",
        "missing_txt": "output/campaigns/strategy2_alkaloid_stars_manual_download.txt",
        "missing_csv": "output/campaigns/strategy2_alkaloid_stars_manual_download.csv",
    },
    "strategy2_flavonoid_stars": {
        "name_zh": "策略二·黄酮/苯丙素明星代谢物",
        "query": (
            '("cytochrome p450" OR CYP73 OR CYP75 OR CYP93 OR CYP98) AND '
            '(flavonoid OR flavonoids OR flavone OR flavonol OR anthocyanin OR '
            'phenylpropanoid OR lignin OR coumarin OR rosmarinic OR quercetin OR kaempferol) AND '
            '(plant OR plants) AND '
            '("in vitro" OR "heterologous expression" OR microsome OR "catalytic activity")'
            + _EXCLUDE_SUFFIX
        ),
        "target": 350,
        "manifest": "output/campaigns/strategy2_flavonoid_stars_manifest.csv",
        "missing_txt": "output/campaigns/strategy2_flavonoid_stars_manual_download.txt",
        "missing_csv": "output/campaigns/strategy2_flavonoid_stars_manual_download.csv",
    },
}

# 策略一检索式（延迟绑定，避免循环 import）
from literature_search_strategy import build_strategy1_experimental_query

CAMPAIGNS["experimental_validation"]["query"] = build_strategy1_experimental_query()

CAMPAIGN_ORDER_CLASSIC = ("terpenoids", "alkaloids", "phenylpropanoids")
CAMPAIGN_ORDER_DEFENSE = (
    "glucosinolates",
    "sterol_hormones",
    "cyanogenic_glycosides",
    "isoflavonoids",
)
CAMPAIGN_ORDER_ELITE = (
    "triterpene_saponins",
    "bia_mia_alkaloids",
    "diterpene_elite",
    "legume_ifs",
    "poaceae_defense",
)
CAMPAIGN_ORDER_STRATEGY = (
    "experimental_validation",
    "strategy2_terpenoid_stars",
    "strategy2_alkaloid_stars",
    "strategy2_flavonoid_stars",
)
CAMPAIGN_ORDER = (
    CAMPAIGN_ORDER_CLASSIC
    + CAMPAIGN_ORDER_DEFENSE
    + CAMPAIGN_ORDER_ELITE
    + CAMPAIGN_ORDER_STRATEGY
)
TOTAL_METADATA_TARGET = sum(int(c["target"]) for c in CAMPAIGNS.values())


@contextmanager
def _campaign_env(campaign: dict[str, Any]) -> Iterator[None]:
    """临时设置批量下载环境变量。"""
    keys = (
        "P450_EPMC_QUERY",
        "P450_RESEARCH_QUERY",
        "P450_BULK_DOWNLOAD_TARGET",
        "P450_BULK_MANIFEST",
        "P450_BULK_STRICT_FILTER",
        "P450_BULK_OPEN_ACCESS_ONLY",
    )
    saved = {k: os.environ.get(k) for k in keys}
    os.environ["P450_EPMC_QUERY"] = str(campaign["query"])
    os.environ["P450_RESEARCH_QUERY"] = str(campaign["query"])
    os.environ["P450_BULK_DOWNLOAD_TARGET"] = str(campaign["target"])
    os.environ["P450_BULK_MANIFEST"] = str(campaign["manifest"])
    os.environ["P450_BULK_STRICT_FILTER"] = "1" if campaign.get("strict_filter") else "0"
    if not (os.environ.get("P450_BULK_OPEN_ACCESS_ONLY") or "").strip():
        os.environ["P450_BULK_OPEN_ACCESS_ONLY"] = "0"
    try:
        yield
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


def _campaign_ids_for_export(campaign_id: str) -> tuple[str, ...]:
    cid = campaign_id.strip().lower()
    if cid == "all":
        return CAMPAIGN_ORDER
    if cid == "all_classic":
        return CAMPAIGN_ORDER_CLASSIC
    if cid == "all_defense":
        return CAMPAIGN_ORDER_DEFENSE
    if cid == "all_elite":
        return CAMPAIGN_ORDER_ELITE
    if cid == "all_strategy":
        return CAMPAIGN_ORDER_STRATEGY
    return (cid,)


def list_campaigns() -> str:
    lines = [
        "# 战役模块（Europe PMC 元数据目标合计约 "
        f"{TOTAL_METADATA_TARGET} 篇）",
        "",
        "## 经典三战役",
    ]
    for cid in CAMPAIGN_ORDER_CLASSIC:
        c = CAMPAIGNS[cid]
        lines.append(f"- {cid}: {c['name_zh']} — 目标 {c['target']} 条")
        lines.append(f"  检索式: {c['query'][:120]}…")
        lines.append(f"  清单: {c['manifest']}")
        lines.append("")
    lines.append("## 四类防御/专属代谢物")
    for cid in CAMPAIGN_ORDER_DEFENSE:
        c = CAMPAIGNS[cid]
        lines.append(f"- {cid}: {c['name_zh']} — 目标 {c['target']} 条")
        lines.append(f"  检索式: {c['query'][:120]}…")
        lines.append(f"  清单: {c['manifest']}")
        lines.append("")
    lines.append("## 五大物种靶向精英战役")
    for cid in CAMPAIGN_ORDER_ELITE:
        c = CAMPAIGNS[cid]
        lines.append(f"- {cid}: {c['name_zh']} — 目标 {c['target']} 条")
        lines.append(f"  检索式: {c['query'][:120]}…")
        lines.append(f"  清单: {c['manifest']}")
        lines.append("")
    lines.append("## 三套高价值检索策略")
    for cid in CAMPAIGN_ORDER_STRATEGY:
        c = CAMPAIGNS[cid]
        lines.append(f"- {cid}: {c['name_zh']} — 目标 {c['target']} 条")
        lines.append(f"  检索式: {c['query'][:120]}…")
        lines.append(f"  清单: {c['manifest']}")
        lines.append("")
    lines.append("策略三（综述参考文献）清单: output/campaigns/review_reference_mining_manifest.csv")
    return "\n".join(lines)


def run_campaign_download(repo_root: Path, campaign_id: str) -> dict[str, Any]:
    cid = campaign_id.strip().lower()
    if cid not in CAMPAIGNS:
        raise ValueError(f"未知战役: {campaign_id}，可选: {', '.join(CAMPAIGN_ORDER)}")
    camp = CAMPAIGNS[cid]
    (repo_root / "output" / "campaigns").mkdir(parents=True, exist_ok=True)
    print(f"\n{'=' * 60}")
    print(f"战役: {camp['name_zh']} ({cid})")
    print(f"元数据目标: {camp['target']} 篇")
    print(f"{'=' * 60}\n")
    with _campaign_env(camp):
        result = run_bulk_download(repo_root)
    export_missing_ids(repo_root, cid)
    return result


def run_all_campaigns(repo_root: Path) -> dict[str, Any]:
    """经典三战役（萜类/生物碱/苯丙素）。"""
    results: dict[str, Any] = {}
    for cid in CAMPAIGN_ORDER_CLASSIC:
        results[cid] = run_campaign_download(repo_root, cid)
    export_missing_ids(repo_root, "all_classic")
    return results


def run_defense_campaigns(repo_root: Path) -> dict[str, Any]:
    """四类防御/专属代谢物战役（芥子油苷/甾体激素/氰苷/异黄酮）。"""
    results: dict[str, Any] = {}
    for cid in CAMPAIGN_ORDER_DEFENSE:
        results[cid] = run_campaign_download(repo_root, cid)
    export_missing_ids(repo_root, "all_defense")
    return results


def run_elite_campaigns(repo_root: Path) -> dict[str, Any]:
    """五大物种靶向精英战役（三萜皂苷/BIA·MIA/二萜/豆科IFS/禾本科防御）。"""
    import time

    results: dict[str, Any] = {}
    pause = float(os.environ.get("P450_CAMPAIGN_PAUSE_SEC", "8") or "8")
    for i, cid in enumerate(CAMPAIGN_ORDER_ELITE):
        if i > 0 and pause > 0:
            print(f"\n[战役间隔] 等待 {pause:.0f}s，避免 Europe PMC 限流…", flush=True)
            time.sleep(pause)
        results[cid] = run_campaign_download(repo_root, cid)
        fetched = int(results[cid].get("metadata_fetched") or 0)
        if fetched == 0:
            print(
                f"  [warn] {cid} 检索命中 0 条：可能是 API 瞬时故障，"
                f"请稍后单独重跑: python p450_data_crew.py --bulk-campaign {cid}",
                flush=True,
            )
    export_missing_ids(repo_root, "all_elite")
    return results


def export_missing_ids(repo_root: Path, campaign_id: str = "all") -> Path:
    """
    导出未能自动下载 PDF 的条目（PMID / DOI / 标题），供手动下载。
    campaign_id: 战役 id | all | all_classic | all_defense
    """
    from literature_pipeline import row_has_valid_pdf

    pdf_dir = repo_root / "output" / "pdfs"
    pdf_dir.mkdir(parents=True, exist_ok=True)

    cid = campaign_id.strip().lower()
    order = _campaign_ids_for_export(cid)
    if cid in CAMPAIGNS:
        camp = CAMPAIGNS[cid]
        manifest_paths = [repo_root / str(camp["manifest"])]
        out_csv = repo_root / str(camp["missing_csv"])
        out_txt = repo_root / str(camp["missing_txt"])
        campaign_label = cid
    elif cid in ("all", "all_classic", "all_defense", "all_elite", "all_strategy"):
        manifest_paths = [repo_root / str(CAMPAIGNS[c]["manifest"]) for c in order]
        suffix = "" if cid == "all" else f"_{cid.replace('all_', '')}"
        out_csv = repo_root / "output" / "campaigns" / f"all{suffix}_manual_download.csv"
        out_txt = repo_root / "output" / "campaigns" / f"all{suffix}_manual_download.txt"
        campaign_label = cid
    else:
        raise ValueError(
            f"未知战役: {campaign_id}，可选: {', '.join(CAMPAIGN_ORDER)} "
            "或 all / all_classic / all_defense / all_elite / all_strategy"
        )

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    rows_out: list[dict[str, str]] = []
    seen: set[str] = set()

    for mpath in manifest_paths:
        if not mpath.is_file():
            continue
        with mpath.open(encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                if row_has_valid_pdf(row, pdf_dir):
                    continue
                pmid = str(row.get("pmid") or "").strip()
                doi = str(row.get("doi") or "").strip()
                key = pmid or doi.lower() or str(row.get("title") or "")[:80]
                if key in seen:
                    continue
                seen.add(key)
                rows_out.append(
                    {
                        "campaign": _campaign_for_row(mpath)
                        if cid.startswith("all")
                        else campaign_label,
                        "pmid": pmid,
                        "doi": doi,
                        "title": str(row.get("title") or "")[:500],
                        "journal": str(row.get("journal") or ""),
                        "year": str(row.get("year") or ""),
                        "download_status": str(row.get("download_status") or ""),
                        "pdf_url_resolved": str(row.get("pdf_url_resolved") or ""),
                    }
                )

    fields = [
        "campaign",
        "pmid",
        "doi",
        "title",
        "journal",
        "year",
        "download_status",
        "pdf_url_resolved",
    ]
    with out_csv.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows_out:
            w.writerow(r)

    txt_lines = [
        f"# 待手动下载 PDF（{campaign_label}）共 {len(rows_out)} 条",
        "# 格式: PMID\\tDOI\\t标题",
        "",
    ]
    for r in rows_out:
        txt_lines.append(
            f"{r.get('pmid') or ''}\t{r.get('doi') or ''}\t{r.get('title') or ''}"
        )
    out_txt.write_text("\n".join(txt_lines) + "\n", encoding="utf-8")

    print(f"待手动下载: {len(rows_out)} 条")
    print(f"  CSV: {out_csv.resolve()}")
    print(f"  TXT: {out_txt.resolve()}")
    return out_csv


def _campaign_for_row(manifest_path: Path) -> str:
    stem = manifest_path.stem
    if stem.endswith("_manifest"):
        return stem[: -len("_manifest")]
    return stem


def _all_manifest_paths(repo_root: Path) -> list[tuple[str, Path]]:
    """(source_label, manifest_path) for every literature manifest."""
    out: list[tuple[str, Path]] = []
    for cid in CAMPAIGN_ORDER:
        p = repo_root / str(CAMPAIGNS[cid]["manifest"])
        out.append((cid, p))
    extra = [
        ("uniprot_plant_p450", repo_root / "output/campaigns/uniprot_plant_p450_manifest.csv"),
        ("literature_bulk", repo_root / "output/literature_bulk_manifest.csv"),
        ("review_reference_mining", repo_root / "output/campaigns/review_reference_mining_manifest.csv"),
    ]
    for label, p in extra:
        out.append((label, p))
    return out


def _all_manifest_paths(repo_root: Path) -> list[tuple[str, Path]]:
    """(source_label, manifest_path) for every literature manifest."""
    out: list[tuple[str, Path]] = []
    for cid in CAMPAIGN_ORDER:
        p = repo_root / str(CAMPAIGNS[cid]["manifest"])
        out.append((cid, p))
    extra = [
        ("uniprot_plant_p450", repo_root / "output/campaigns/uniprot_plant_p450_manifest.csv"),
        ("literature_bulk", repo_root / "output/literature_bulk_manifest.csv"),
        ("review_reference_mining", repo_root / "output/campaigns/review_reference_mining_manifest.csv"),
    ]
    for label, p in extra:
        out.append((label, p))
    return out


def _strategy12_manifest_paths(repo_root: Path) -> list[tuple[str, Path]]:
    """策略一 + 策略二战役清单（不含策略三综述参考文献）。"""
    return [(cid, repo_root / str(CAMPAIGNS[cid]["manifest"])) for cid in CAMPAIGN_ORDER_STRATEGY]


def export_manual_download_pending(
    repo_root: Path,
    *,
    manifest_paths: list[tuple[str, Path]],
    out_csv: Path,
    out_txt: Path,
    label: str = "Pending manual PDF download",
) -> Path:
    """汇总指定清单中尚未获得本地 PDF 的文献。"""
    from literature_pipeline import row_has_valid_pdf

    pdf_dir = repo_root / "output" / "pdfs"
    pdf_dir.mkdir(parents=True, exist_ok=True)

    rows_out: list[dict[str, str]] = []
    seen: set[str] = set()

    for source, mpath in manifest_paths:
        if not mpath.is_file():
            continue
        with mpath.open(encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                if row_has_valid_pdf(row, pdf_dir):
                    continue
                pmid = str(row.get("pmid") or "").strip()
                doi = str(row.get("doi") or "").strip()
                key = pmid or doi.lower() or str(row.get("title") or "")[:80]
                if not key or key in seen:
                    continue
                seen.add(key)
                pubmed_url = f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" if pmid else ""
                doi_url = f"https://doi.org/{doi}" if doi else ""
                rows_out.append(
                    {
                        "source": source,
                        "pmid": pmid,
                        "doi": doi,
                        "pmcid": str(row.get("pmcid") or "").strip(),
                        "title": str(row.get("title") or "")[:500],
                        "journal": str(row.get("journal") or ""),
                        "year": str(row.get("year") or ""),
                        "download_status": str(row.get("download_status") or ""),
                        "pdf_url_resolved": str(row.get("pdf_url_resolved") or ""),
                        "pubmed_url": pubmed_url,
                        "doi_url": doi_url,
                    }
                )

    rows_out.sort(key=lambda r: (r.get("source", ""), r.get("year", ""), r.get("pmid", "")))

    fields = [
        "source",
        "pmid",
        "doi",
        "pmcid",
        "title",
        "journal",
        "year",
        "download_status",
        "pdf_url_resolved",
        "pubmed_url",
        "doi_url",
    ]
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows_out:
            w.writerow(r)

    txt_lines = [
        f"# {label} — {len(rows_out)} records",
        "# Columns: source | PMID | DOI | title",
        "",
    ]
    for r in rows_out:
        txt_lines.append(
            f"{r.get('source')}\t{r.get('pmid') or ''}\t{r.get('doi') or ''}\t{r.get('title') or ''}"
        )
    out_txt.write_text("\n".join(txt_lines) + "\n", encoding="utf-8")

    pdf_count = len(list(pdf_dir.glob("*.pdf")))
    print(f"本地 PDF 总数: {pdf_count}")
    print(f"待手动下载: {len(rows_out)} 条（已去重）")
    print(f"  CSV: {out_csv.resolve()}")
    print(f"  TXT: {out_txt.resolve()}")
    return out_csv


def export_all_manual_download_pending(repo_root: Path) -> Path:
    """
    汇总所有清单中尚未获得本地 PDF 的文献，写入单独表格。
    输出: output/literature_manual_download_pending.csv
    """
    out_csv = repo_root / "output" / "literature_manual_download_pending.csv"
    out_txt = repo_root / "output" / "literature_manual_download_pending.txt"
    return export_manual_download_pending(
        repo_root,
        manifest_paths=_all_manifest_paths(repo_root),
        out_csv=out_csv,
        out_txt=out_txt,
        label="Pending manual PDF download (all sources)",
    )


def export_strategy12_manual_download_pending(repo_root: Path) -> Path:
    """
    仅汇总策略一 + 策略二清单中尚未获得本地 PDF 的文献（不含策略三综述参考文献）。
    输出: output/literature_manual_download_pending_strategy12.csv
    """
    out_csv = repo_root / "output" / "literature_manual_download_pending_strategy12.csv"
    out_txt = repo_root / "output" / "literature_manual_download_pending_strategy12.txt"
    return export_manual_download_pending(
        repo_root,
        manifest_paths=_strategy12_manifest_paths(repo_root),
        out_csv=out_csv,
        out_txt=out_txt,
        label="Pending manual PDF download (strategy 1+2 only)",
    )


def _strategy3_manifest_paths(repo_root: Path) -> list[tuple[str, Path]]:
    """策略三：综述参考文献挖掘清单。"""
    return [
        (
            "review_reference_mining",
            repo_root / "output" / "campaigns" / "review_reference_mining_manifest.csv",
        )
    ]


def export_strategy3_manual_download_pending(repo_root: Path) -> Path:
    """
    仅汇总策略三（综述参考文献）清单中尚未获得本地 PDF 的文献。
    输出: output/literature_manual_download_pending_strategy3.csv
    """
    out_csv = repo_root / "output" / "literature_manual_download_pending_strategy3.csv"
    out_txt = repo_root / "output" / "literature_manual_download_pending_strategy3.txt"
    return export_manual_download_pending(
        repo_root,
        manifest_paths=_strategy3_manifest_paths(repo_root),
        out_csv=out_csv,
        out_txt=out_txt,
        label="Pending manual PDF download (strategy 3 review refs only)",
    )


def run_continue_literature(
    repo_root: Path,
    *,
    retry: bool = True,
    search: bool = True,
) -> dict[str, Any]:
    """
    继续文献战役：重试失败下载 → 重新检索各战役（仅新 PMID）→ 汇总待手动下载表。
    """
    import time

    results: dict[str, Any] = {"retry": {}, "search": {}, "pending_csv": ""}
    pause = float(os.environ.get("P450_CAMPAIGN_PAUSE_SEC", "6") or "6")

    if retry:
        print("\n==> [1/3] 重试各战役清单中失败/缺 PDF 的条目…", flush=True)
        for i, cid in enumerate(CAMPAIGN_ORDER):
            if i > 0 and pause > 0:
                time.sleep(pause)
            print(f"\n--- retry: {cid} ---", flush=True)
            results["retry"][cid] = run_campaign_retry(repo_root, cid)

    if search:
        print("\n==> [2/3] 重新检索 Europe PMC（跳过已有 PMID，只尝试新文献）…", flush=True)
        for i, cid in enumerate(CAMPAIGN_ORDER):
            if i > 0 and pause > 0:
                time.sleep(pause)
            print(f"\n--- search: {cid} ---", flush=True)
            results["search"][cid] = run_campaign_download(repo_root, cid)

    print("\n==> [3/3] 汇总待手动下载文献表…", flush=True)
    pending = export_all_manual_download_pending(repo_root)
    results["pending_csv"] = str(pending)
    return results


def run_literature_strategies(repo_root: Path) -> dict[str, Any]:
    """
    执行三套文献检索策略：
    1) 实验验证锚定战役 + 2) 明星代谢物分批战役 + 3) 综述参考文献挖掘。
    """
    import time

    results: dict[str, Any] = {"strategy12": {}, "strategy3": {}, "pending_csv": ""}
    pause = float(os.environ.get("P450_CAMPAIGN_PAUSE_SEC", "6") or "6")

    print("\n==> 策略一 + 策略二：Europe PMC 检索并下载 …", flush=True)
    for i, cid in enumerate(CAMPAIGN_ORDER_STRATEGY):
        if i > 0 and pause > 0:
            time.sleep(pause)
        print(f"\n--- campaign: {cid} ---", flush=True)
        results["strategy12"][cid] = run_campaign_download(repo_root, cid)

    print("\n==> 策略三：综述参考文献 PMID 挖掘并下载 …", flush=True)
    from literature_review_refs import mine_review_references

    results["strategy3"] = mine_review_references(
        repo_root,
        max_reviews=int(os.environ.get("P450_REVIEW_MINE_MAX", "25") or "25"),
        years_back=int(os.environ.get("P450_REVIEW_MINE_YEARS", "5") or "5"),
    )

    print("\n==> 汇总待手动下载表 …", flush=True)
    pending = export_strategy12_manual_download_pending(repo_root)
    results["pending_csv"] = str(pending)
    return results


def run_campaign_retry(repo_root: Path, campaign_id: str) -> dict[str, Any]:
    cid = campaign_id.strip().lower()
    if cid not in CAMPAIGNS:
        raise ValueError(f"未知战役: {campaign_id}")
    camp = CAMPAIGNS[cid]
    with _campaign_env(camp):
        result = run_bulk_retry(repo_root)
    export_missing_ids(repo_root, cid)
    return result
