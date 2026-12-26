"""
化学信息学多方法 SMILES 解析。

推荐顺序（植物 CYP 天然产物）：
  1. PubChem PUG REST（原名 + 同义词/俗名/缩写展开）
  2. ChEBI（天然产物 / 代谢物）
  3. KEGG Compound（植物代谢 Cxxxxx）
  4. NCI CIR
  5. OPSIN（IUPAC / 系统名）
  6. DECIMER（可选：PDF 结构图 → SMILES，见 decimer_smiles.py）
"""

from __future__ import annotations

import json
import os
import re
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

_PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name"
_CIR = "https://cactus.nci.nih.gov/chemical/structure"
_OPSIN = "https://opsin.ch.cam.ac.uk/opsin"
_CHEBI_COMPOUND = "https://www.ebi.ac.uk/chebi/backend/api/public/compound"
_OLS4 = "https://www.ebi.ac.uk/ols4/api/search"
_KEGG = "https://rest.kegg.jp"

_GREEK = str.maketrans(
    {
        "α": "alpha",
        "β": "beta",
        "γ": "gamma",
        "δ": "delta",
        "ε": "epsilon",
        "μ": "mu",
        "ω": "omega",
    }
)
_SMILES_RE = re.compile(r"^[A-Za-z0-9@+\-\[\]\(\)=#/\\%.]+$")

# 裸缩写送 PubChem 易命中无关化合物（如 CLA→共轭亚油酸）；须映射为全称或拒绝查询
_PATHWAY_ABBREV_TO_FULL: dict[str, str] = {
    "cl": "carlactone",
    "cla": "carlactonoic acid",
    "carlactonoic acid": "carlactonoic acid",
    # PubChem 常无 CLA 酸型；降级到母核 carlactone 由 _TRIVIAL_ALIASES 处理
    "18-oh-cla": "18-hydroxycarlactonoic acid",
    "18-hydroxy-cla": "18-hydroxycarlactonoic acid",
    "18ohcla": "18-hydroxycarlactonoic acid",
    "5ds": "5-deoxystrigol",
    "4do": "4-deoxyorobanchol",
    "mecla": "methyl carlactonoate",
    "paox": "phenylacetaldoxime",
    "iaox": "indole-3-acetaldoxime",
    "iaa": "indole-3-acetic acid",
    "ga12": "gibberellin A12",
    "ga9": "gibberellin A9",
    "ga4": "gibberellin A4",
    "br": "brassinolide",
    "cs": "campesterol",
    "cn": "campestanol",
    "6-deoxocathasterone": "6-deoxocathasterone",
    "dhz": "dihydrozeatin",
    "ipp": "isopentenyl diphosphate",
    "dmap": "dimethylallyl diphosphate",
    "fpp": "farnesyl diphosphate",
    "ggpp": "geranylgeranyl diphosphate",
    "npp": "neryl diphosphate",
}

# 俗名 / 类别提示 → 可检索全称（PubChem/ChEBI/KEGG 常收录）
_TRIVIAL_ALIASES: dict[str, list[str]] = {
    "5-deoxystrigol": ["5-deoxystrigol", "5-deoxy-strigol", "strigolactone"],
    "4-deoxyorobanchol": ["4-deoxyorobanchol", "4-deoxy-orobanchol"],
    "p-coumaric acid": ["p-coumaric acid", "4-coumaric acid", "4-hydroxycinnamic acid"],
    "4-coumaric acid": ["4-coumaric acid", "p-coumaric acid", "4-hydroxycinnamic acid"],
    "cinnamic acid": ["cinnamic acid", "trans-cinnamic acid"],
    "kaempferol": ["kaempferol", "3,5,7-trihydroxy-2-(4-hydroxyphenyl)-4H-chromen-4-one"],
    "carlactonoic acid": ["carlactonoic acid", "carlactone", "CLA"],
    "18-hydroxycarlactonoic acid": [
        "18-hydroxycarlactonoic acid",
        "18-hydroxy-carlactonoic acid",
        "carlactonoic acid",
    ],
    # 非 Gold 缺 SMILES 高频难例（文献缩写 / ASCII 希腊字母）
    "epi-b-santalene": ["epi-β-santalene", "epi-beta-santalene", "β-santalene", "beta-santalene"],
    "a-exo-bergamotene": [
        "α-exo-bergamotene",
        "alpha-exo-bergamotene",
        "exo-α-bergamotene",
        "α-bergamotene",
        "alpha-bergamotene",
    ],
    "cbt-ol": ["2,7,11-cembratriene-4,6-diol", "cembratrienol", "cembratriene diol"],
    "ψ-taraxasterol": ["psi-taraxasterol", "pseudotaraxasterol", "taraxasterol"],
    "psi-taraxasterol": ["ψ-taraxasterol", "pseudotaraxasterol", "taraxasterol"],
    "lupanediol": ["lupane-3,20-diol", "lupan-3,20-diol"],
    "copalyldiphosphate": ["copalyl diphosphate", "(+)-copalyl diphosphate", "ent-copalyl diphosphate"],
    "5-hydroxy-casbene": ["5-hydroxycasbene", "casbene"],
    "taxadiene-5α-ol": [
        "taxadiene-5alpha-ol",
        "taxa-4(5),11(12)-dien-5α-ol",
        "taxa-4(20),11(12)-dien-5α-ol",
    ],
    "3beta-hydroxyolean-12-en-24-oic acid": [
        "3β-hydroxyolean-12-en-24-oic acid",
        "3-hydroxyolean-12-en-24-oic acid",
        "3beta-hydroxyolean-12-en-24-oic acid",
    ],
    "3β-hydroxyolean-12-en-24-oic acid": [
        "3beta-hydroxyolean-12-en-24-oic acid",
        "3-hydroxyolean-12-en-24-oic acid",
    ],
    "ent-copalyldiphosphate": [
        "ent-copalyl diphosphate",
        "(-)-copalyl diphosphate",
        "copalyl diphosphate",
    ],
    "copalyl diphosphate": ["(+)-copalyl diphosphate", "ent-copalyl diphosphate", "CPP"],
    "phenylacetaldoxime glucoside": [
        "phenylacetaldehyde oxime glucoside",
        "PAOx-Glc",
    ],
    "12oh-ja-ile": ["12-hydroxyjasmonoyl-isoleucine", "12-hydroxy-JA-Ile", "12-OH-JA-Ile"],
    "12OH-JA-Ile": ["12-hydroxyjasmonoyl-isoleucine", "12-hydroxy-JA-Ile"],
    "12COOH-JA-Ile": ["12-carboxyjasmonoyl-isoleucine", "12-COOH-JA-Ile"],
    "7-keto-carnosic acid": ["7-oxocarnosic acid", "7-keto carnosic acid"],
    "methylecgonone": ["2-carbomethoxy-3-tropinone", "ecgonone methyl ester"],
    "18-oxocarlactonoic acid": [
        "18-oxo-carlactonoic acid",
        "18-oxocarlactonoic acid",
    ],
    "methyl 4-oxo-carlactonoate": ["methyl 4-oxocarlactonoate", "4-oxo-MeCLA"],
    "29-hydroxy-friedelin": ["29-hydroxyfriedelin"],
    "16-OH hederagenin": ["16-hydroxyhederagenin", "16α-hydroxyhederagenin"],
    "daidzein 7-O-glucoside malonate": [
        "daidzein 7-O-glucoside-6''-O-malonate",
        "daidzin 6''-O-malonate",
    ],
}
_BLOCKED_BARE_ABBREVS = frozenset(_PATHWAY_ABBREV_TO_FULL.keys()) | frozenset(
    {"sl", "str", "orobanchol", "strigol", "paox", "glv", "glvs"}
)
_BARE_ABBREV_RE = re.compile(r"^[A-Z0-9]{2,5}(?:-[A-Z0-9]{1,4})?$")


def is_blocked_bare_abbrev(name: str | None) -> bool:
    """纯缩写（如 CLA、CL）禁止直接送化学 API。"""
    s = (name or "").strip()
    if not s:
        return False
    key = re.sub(r"\s+", "", s).lower()
    if key in _BLOCKED_BARE_ABBREVS:
        return True
    if len(s) <= 6 and _BARE_ABBREV_RE.match(s.upper()) and s.isupper():
        return True
    return False


def expand_pathway_abbrev(name: str | None) -> str | None:
    """将通路专属缩写映射为 PubChem 可检索的全称。"""
    s = (name or "").strip()
    if not s:
        return None
    key = re.sub(r"\s+", "", s).lower()
    return _PATHWAY_ABBREV_TO_FULL.get(key)


def _env_float(name: str, default: float) -> float:
    raw = (os.environ.get(name) or "").strip()
    if not raw:
        return default
    try:
        return float(raw)
    except ValueError:
        return default


def _ssl_ctx() -> ssl.SSLContext:
    ctx = ssl.create_default_context()
    if (os.environ.get("DEEPSEEK_SSL_VERIFY") or "").strip().lower() in ("0", "false", "no", "off"):
        ctx.check_hostname = False
        ctx.verify_mode = ssl.CERT_NONE
    return ctx


def _http_get(
    url: str,
    *,
    timeout: int = 45,
    accept: str = "application/json, text/plain, */*",
    retries: int = 3,
) -> tuple[int, str]:
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "plant_cyp450_crew/0.1 (smiles_cascade)", "Accept": accept},
    )
    backoff = 1.5
    last: Exception | None = None
    for attempt in range(max(1, retries)):
        try:
            with urllib.request.urlopen(req, timeout=timeout, context=_ssl_ctx()) as resp:
                return resp.status, resp.read().decode("utf-8", errors="replace")
        except urllib.error.HTTPError as e:
            body = e.read().decode("utf-8", errors="replace") if e.fp else ""
            if e.code in (429, 500, 502, 503, 504) and attempt + 1 < retries:
                time.sleep(backoff)
                backoff *= 2
                continue
            return e.code, body
        except (urllib.error.URLError, TimeoutError, OSError) as e:
            last = e
            if attempt + 1 < retries:
                time.sleep(backoff)
                backoff *= 2
                continue
            return -1, str(last or e)
    return -1, ""


def _clean_smiles(raw: str) -> str:
    s = (raw or "").strip().splitlines()[0].strip() if raw else ""
    s = s.strip("\"' \t")
    if not s or "OPSIN has failed" in s or "Page not found" in s:
        return ""
    if not _SMILES_RE.match(s):
        return ""
    return s


def _has_stereo(smiles: str) -> bool:
    return bool(smiles) and ("@" in smiles or "/" in smiles or "\\" in smiles)


def _rdkit_ok(smiles: str) -> bool:
    try:
        from rdkit import Chem  # type: ignore

        return Chem.MolFromSmiles(smiles) is not None
    except Exception:
        return True


def _strip_optical_prefix(name: str) -> str:
    """剥离旋光性前缀 (+)- / (-)-，用于降级搜索。"""
    return re.sub(r"^\(\+\)-|^\(-\)-", "", name, count=1).strip()


def clean_compound_name(name: str | None) -> str:
    """
    第一道防线：清洗 LLM/表格提取的脏化合物名。
    词首 a-/b-、希腊字母、邻间对位 (o-/m-/p-)、引号与空白规范化。
    无空格连写 / 去旋光前缀变体由 compound_query_variants 在 API 级联时追加。
    """
    if not isinstance(name, str):
        return ""
    s = name.strip().strip("'").strip('"')
    s = re.sub(r"\s+", " ", s)
    if not s or s.lower() in {"-", "na", "n/a", "unknown"}:
        return ""
    # 截断占位符（如 beta-D-glucopyranosyl...）不送 API
    if re.search(r"\.{2,}$", s) or s.endswith("…"):
        return ""
    # 仅词首 a-/b- → alpha-/beta-（正则 ^ 防止误伤单词中间的 a）
    s = re.sub(r"^a-", "alpha-", s)
    s = re.sub(r"^b-", "beta-", s)
    s = s.replace("alpha-", "α-").replace("beta-", "β-")
    # 邻/间/对位 → 2-/3-/4-（连字符一并替换，降低误伤）
    s = s.replace("p-", "4-").replace("m-", "3-").replace("o-", "2-")
    return s


def compound_query_variants(compound_name: str) -> list[str]:
    """生成检索用名称变体（希腊字母、引号、空格、旋光性降级、俗名别名）。"""
    raw = (compound_name or "").strip().strip("'").strip('"')
    expanded = expand_pathway_abbrev(raw)
    if expanded:
        raw = expanded
    elif is_blocked_bare_abbrev(raw):
        return []
    # 全名搜不到时，再去掉 (+)-/(-)- 试基础骨架
    raw_candidates = [raw]
    simplified = _strip_optical_prefix(raw)
    if simplified and simplified.lower() != raw.lower():
        raw_candidates.append(simplified)
    # 预置俗名别名
    for alias in _TRIVIAL_ALIASES.get(raw.lower(), []):
        raw_candidates.append(alias)

    bases: list[str] = []
    seen_bases: set[str] = set()
    for cand in raw_candidates:
        b = clean_compound_name(cand)
        if b and b.lower() not in seen_bases:
            seen_bases.add(b.lower())
            bases.append(b)

    if not bases:
        return []

    out: list[str] = []
    seen: set[str] = set()

    def add(x: str) -> None:
        x = re.sub(r"\s+", " ", x).strip(" ,;")
        if x and x.lower() not in seen and len(x) >= 2:
            seen.add(x.lower())
            out.append(x)

    for base in bases:
        add(base)
        # 酯类/缀合物：库中常连写，原名搜不到时再试无空格
        if " " in base:
            add(base.replace(" ", ""))
        add(base.translate(_GREEK))
        add(base.replace("β", "beta").replace("α", "alpha").replace("γ", "gamma"))
        add(base.replace("gamma-", "γ-").replace("delta-", "δ-"))
        # ASCII 希腊字母缩写：词中 -b-/-a-、ψ-
        add(re.sub(r"(?i)-b-", "-β-", base))
        add(re.sub(r"(?i)-b-", "-beta-", base))
        add(re.sub(r"(?i)-a-", "-α-", base))
        add(re.sub(r"(?i)-a-", "-alpha-", base))
        add(base.replace("ψ", "psi").replace("Ψ", "psi"))
        add(base.replace("psi-", "ψ-").replace("Psi-", "ψ-"))
        add(re.sub(r"['\"]", "", base))
        add(re.sub(r"\s+", "-", base))
        # 去常见前缀数字编号噪音：Compound 3 → skip (handled elsewhere)
        m = re.match(r"^(.+?)\s*\([^)]{3,}\)$", base)
        if m:
            add(m.group(1))
    return out


def _empty_rec(query: str) -> dict[str, str]:
    return {
        "query": query,
        "smiles_used": "",
        "isomeric_smiles": "",
        "canonical_smiles": "",
        "has_stereo": "N",
        "smiles_source": "",
        "lookup_name": "",
    }


def _ok_rec(query: str, smiles: str, source: str, lookup_name: str) -> dict[str, str]:
    if not _rdkit_ok(smiles):
        return _empty_rec(query)
    return {
        "query": query,
        "smiles_used": smiles,
        "isomeric_smiles": smiles,
        "canonical_smiles": smiles,
        "has_stereo": "Y" if _has_stereo(smiles) else "N",
        "smiles_source": source,
        "lookup_name": lookup_name,
    }


def _fetch_pubchem(name: str) -> dict[str, str]:
    """方法1：PubChem PUG REST — IsomericSMILES 优先。"""
    enc = urllib.parse.quote(name, safe="")
    url = f"{_PUBCHEM}/{enc}/property/IsomericSMILES,CanonicalSMILES,SMILES/JSON"
    status, body = _http_get(url)
    if status != 200:
        return _empty_rec(name)
    try:
        props = json.loads(body).get("PropertyTable", {}).get("Properties") or []
        if not props:
            return _empty_rec(name)
        p0 = props[0]
        iso = str(p0.get("IsomericSMILES") or p0.get("SMILES") or "").strip()
        cano = str(p0.get("CanonicalSMILES") or "").strip()
        used = iso or cano
        if used:
            return _ok_rec(name, used, "pubchem", name)
    except (json.JSONDecodeError, KeyError, IndexError):
        pass
    return _empty_rec(name)


def fetch_pubchem_synonyms(name: str, *, limit: int = 25) -> list[str]:
    """从 PubChem 拉同义词（IUPAC / trivial / synonym），用于二次检索。"""
    enc = urllib.parse.quote(name, safe="")
    url = f"{_PUBCHEM}/{enc}/synonyms/JSON"
    status, body = _http_get(url)
    if status != 200:
        return []
    try:
        info = json.loads(body).get("InformationList", {}).get("Information") or []
        if not info:
            return []
        syns = info[0].get("Synonym") or []
    except (json.JSONDecodeError, KeyError, IndexError, TypeError):
        return []
    out: list[str] = []
    seen: set[str] = set()
    name_l = name.lower()
    for s in syns:
        s = str(s or "").strip()
        if not s or len(s) < 3 or len(s) > 120:
            continue
        # 跳过 CAS / 纯数字 / InChIKey 噪音
        if re.fullmatch(r"\d{2,7}-\d{2}-\d", s):
            continue
        if re.fullmatch(r"\d+", s):
            continue
        if s.startswith("InChI") or re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", s):
            continue
        if s.lower() == name_l:
            continue
        if is_blocked_bare_abbrev(s) and not expand_pathway_abbrev(s):
            continue
        key = s.lower()
        if key in seen:
            continue
        seen.add(key)
        out.append(s)
        if len(out) >= limit:
            break
    return out


def _fetch_cir(name: str) -> dict[str, str]:
    enc = urllib.parse.quote(name, safe="")
    url = f"{_CIR}/{enc}/smiles"
    status, body = _http_get(url, accept="text/plain")
    if status != 200:
        return _empty_rec(name)
    if "html" in body.lower()[:200]:
        return _empty_rec(name)
    smi = _clean_smiles(body)
    return _ok_rec(name, smi, "cir", name) if smi else _empty_rec(name)


def _fetch_opsin(name: str) -> dict[str, str]:
    """方法4：OPSIN — 系统化学名 → SMILES。"""
    enc = urllib.parse.quote(name, safe="")
    for suffix, accept in ((".smi", "text/plain"), (".json", "application/json")):
        url = f"{_OPSIN}/{enc}{suffix}"
        status, body = _http_get(url, accept=accept)
        if status != 200:
            continue
        if suffix == ".json":
            try:
                data = json.loads(body)
                smi = _clean_smiles(str(data.get("smiles") or ""))
            except json.JSONDecodeError:
                smi = ""
        else:
            smi = _clean_smiles(body)
        if smi:
            return _ok_rec(name, smi, "opsin", name)
    return _empty_rec(name)


def _chebi_id_from_ols(name: str) -> str | None:
    qs = urllib.parse.urlencode({"q": name, "ontology": "chebi", "rows": 5})
    status, body = _http_get(f"{_OLS4}?{qs}")
    if status != 200:
        return None
    try:
        docs = json.loads(body).get("response", {}).get("docs") or []
    except json.JSONDecodeError:
        return None
    name_l = name.lower()
    for doc in docs:
        label = str(doc.get("label") or "").lower()
        syns = [str(s).lower() for s in (doc.get("exact_synonyms") or []) + (doc.get("related_synonyms") or [])]
        if label == name_l or name_l in syns:
            obo = str(doc.get("obo_id") or "")
            if obo.upper().startswith("CHEBI:"):
                return obo.split(":")[-1]
    if docs:
        obo = str(docs[0].get("obo_id") or "")
        if obo.upper().startswith("CHEBI:"):
            return obo.split(":")[-1]
    return None


def _fetch_chebi(name: str) -> dict[str, str]:
    """方法2：ChEBI — 天然产物 / 代谢物优先库。"""
    cid = _chebi_id_from_ols(name)
    if not cid:
        return _empty_rec(name)
    status, body = _http_get(f"{_CHEBI_COMPOUND}/{cid}/")
    if status != 200:
        return _empty_rec(name)
    try:
        data = json.loads(body)
        ds = data.get("default_structure") or {}
        smi = str(ds.get("smiles") or "").strip()
        if smi and smi != "*":
            return _ok_rec(name, smi, "chebi", f"CHEBI:{cid}")
    except json.JSONDecodeError:
        pass
    return _empty_rec(name)


def _kegg_find_ids(name: str, *, limit: int = 5) -> list[tuple[str, str]]:
    """KEGG find/compound → [(Cxxxxx, label), ...] ranked by name match."""
    enc = urllib.parse.quote(name)
    status, body = _http_get(f"{_KEGG}/find/compound/{enc}", accept="text/plain")
    if status != 200 or not body.strip():
        return []
    name_l = name.lower()
    ranked: list[tuple[int, str, str]] = []
    for line in body.splitlines():
        line = line.strip()
        if not line or "\t" not in line:
            continue
        cid, label = line.split("\t", 1)
        cid = cid.strip()
        # KEGG find returns "C18037" or sometimes "cpd:C18037"
        if cid.startswith("cpd:"):
            kid = cid.split(":", 1)[-1]
        elif re.fullmatch(r"C\d{5}", cid):
            kid = cid
        else:
            continue
        labels = [x.strip() for x in label.split(";") if x.strip()]
        score = 0
        for lab in labels:
            ll = lab.lower()
            if ll == name_l:
                score = 100
                break
            if name_l in ll or ll in name_l:
                score = max(score, 60)
        if score == 0:
            score = 5
        ranked.append((score, kid, labels[0] if labels else kid))
    ranked.sort(key=lambda x: -x[0])
    return [(kid, lab) for score, kid, lab in ranked[:limit] if score >= 5]


def _kegg_mol_to_smiles(cid: str) -> str:
    status, body = _http_get(f"{_KEGG}/get/{cid}/mol", accept="text/plain", timeout=60)
    if status != 200 or not body.strip():
        return ""
    try:
        from rdkit import Chem  # type: ignore

        mol = Chem.MolFromMolBlock(body)
        if mol is None:
            return ""
        return Chem.MolToSmiles(mol) or ""
    except Exception:
        return ""


def _fetch_kegg(name: str) -> dict[str, str]:
    """方法3：KEGG Compound — 植物代谢物 / phenylpropanoid·flavonoid·terpenoid。"""
    hits = _kegg_find_ids(name)
    for kid, label in hits:
        smi = _kegg_mol_to_smiles(kid)
        if smi and _rdkit_ok(smi):
            return _ok_rec(name, smi, "kegg", f"{kid}:{label}")
        time.sleep(0.15)
    return _empty_rec(name)


# 植物 CYP 推荐顺序：PubChem → ChEBI → KEGG → CIR → OPSIN
_CASCADE = (
    ("pubchem", _fetch_pubchem),
    ("chebi", _fetch_chebi),
    ("kegg", _fetch_kegg),
    ("cir", _fetch_cir),
    ("opsin", _fetch_opsin),
)


def get_smiles(
    compound_name: str,
    *,
    cache: dict[str, Any] | None = None,
    delay_sec: float | None = None,
    sources: tuple[str, ...] | None = None,
    use_pubchem_synonyms: bool = True,
    extra_synonyms: list[str] | None = None,
) -> dict[str, str]:
    """
    多方法解析 SMILES。命中即返回，并带 smiles_source 标签。
    兼容 bio_enrich.get_compound_from_pubchem 的返回字段。

    流程：
      名称变体 × (PubChem→ChEBI→KEGG→CIR→OPSIN)
      → PubChem 同义词再级联（可选）
      → 外部传入 synonym 列表再级联
    """
    from bio_enrich import normalize_compound_name

    query = normalize_compound_name(compound_name) or (compound_name or "").strip()
    expanded = expand_pathway_abbrev(query)
    if expanded:
        query = expanded
    elif is_blocked_bare_abbrev(query):
        return _empty_rec(query)
    if not query:
        return _empty_rec("")

    delay = delay_sec if delay_sec is not None else _env_float("P450_SMILES_CASCADE_DELAY_SEC", 0.25)
    cache_key = query.lower()
    if cache is not None and cache_key in cache:
        hit = cache[cache_key]
        if isinstance(hit, dict):
            return {k: v for k, v in hit.items() if k != "_negative"}

    enabled = sources or tuple(s for s, _ in _CASCADE)
    fetchers = [(s, fn) for s, fn in _CASCADE if s in enabled]

    def _try_names(names: list[str]) -> dict[str, str]:
        for variant in names:
            for source_name, fetcher in fetchers:
                try:
                    rec = fetcher(variant)
                except Exception:
                    rec = _empty_rec(variant)
                if rec.get("smiles_used"):
                    rec["query"] = query
                    rec["lookup_name"] = variant
                    return rec
                if delay > 0:
                    time.sleep(delay)
        return _empty_rec(query)

    # Pass 1: local name variants
    rec = _try_names(compound_query_variants(query))
    if rec.get("smiles_used"):
        if cache is not None:
            cache[cache_key] = rec
        return rec

    # Pass 2: PubChem synonym expansion → re-cascade
    if use_pubchem_synonyms and "pubchem" in enabled:
        syns = fetch_pubchem_synonyms(query)
        # Prefer human-readable synonyms (contain letters + spaces or long chemical names)
        syns_sorted = sorted(
            syns,
            key=lambda s: (
                0 if re.search(r"[A-Za-z].*[A-Za-z]", s) and not s.isupper() else 1,
                len(s),
            ),
        )
        for syn in syns_sorted[:12]:
            rec = _try_names(compound_query_variants(syn)[:4] or [syn])
            if rec.get("smiles_used"):
                rec["query"] = query
                rec["synonym_resolved"] = syn
                rec["smiles_source"] = f"{rec.get('smiles_source')}+synonym"
                if cache is not None:
                    cache[cache_key] = rec
                return rec

    # Pass 3: caller-provided synonyms (LLM / literature)
    if extra_synonyms:
        for syn in extra_synonyms:
            syn = (syn or "").strip()
            if not syn:
                continue
            rec = _try_names(compound_query_variants(syn)[:4] or [syn])
            if rec.get("smiles_used"):
                rec["query"] = query
                rec["synonym_resolved"] = syn
                if cache is not None:
                    cache[cache_key] = rec
                return rec

    empty = _empty_rec(query)
    empty["_negative"] = True  # type: ignore[assignment]
    if cache is not None:
        cache[cache_key] = empty
    return {k: v for k, v in empty.items() if k != "_negative"}


def get_smiles_from_synonyms(
    synonyms: list[str],
    *,
    cache: dict[str, Any] | None = None,
    delay_sec: float | None = None,
) -> dict[str, str]:
    """对同义词列表依次级联，首个命中即返回。"""
    original = ""
    for syn in synonyms:
        syn = (syn or "").strip()
        if not syn:
            continue
        if is_blocked_bare_abbrev(syn) and not expand_pathway_abbrev(syn):
            continue
        if not original:
            original = syn
        rec = get_smiles(syn, cache=cache, delay_sec=delay_sec)
        if rec.get("smiles_used"):
            rec["query"] = original
            rec["synonym_resolved"] = syn
            return rec
    return _empty_rec(original)


def fetch_smiles_cascade(compound_name: str) -> tuple[str | None, str]:
    """
    与用户脚本兼容的薄封装：返回 (SMILES, 来源标签)。
    来源：pubchem / chebi / kegg / cir / opsin / Not Found
    """
    rec = get_smiles(compound_name)
    smi = (rec.get("smiles_used") or "").strip()
    if not smi:
        return None, "Not Found"
    src = (rec.get("smiles_source") or "unknown").lower().split("+")[0]
    label = {
        "pubchem": "PubChem",
        "cir": "NCI_CIR",
        "opsin": "OPSIN",
        "chebi": "ChEBI",
        "kegg": "KEGG",
        "decimer": "DECIMER",
    }.get(src, src)
    return smi, label


def cascade_stats_summary(records: dict[str, dict[str, str]]) -> dict[str, int]:
    stats: dict[str, int] = {}
    for rec in records.values():
        src = (rec.get("smiles_source") or "miss").lower()
        stats[src] = stats.get(src, 0) + 1
    return stats
