"""
LLM 调用重试：应对 Connection reset by peer / 超时 / 5xx 等瞬时网络故障。
"""

from __future__ import annotations

import os
import time
from typing import Any

_RETRYABLE_FRAGMENTS = (
    "connection reset",
    "connection reset by peer",
    "readerror",
    "read error",
    "connecterror",
    "connect error",
    "timeout",
    "timed out",
    "remotedisconnected",
    "broken pipe",
    "errno 54",
    "errno 60",
    "eof occurred",
    "tls",
    "502",
    "503",
    "504",
    "429",
    "rate limit",
    "nodename nor servname",
    "servname provided",
    "errno 8",
    "name or service not known",
    "getaddrinfo",
    "gaierror",
    "dns",
    "internaleservererror",
)


def _env_int(name: str, default: int) -> int:
    raw = (os.environ.get(name) or "").strip()
    if not raw:
        return default
    try:
        return int(raw)
    except ValueError:
        return default


def _env_float(name: str, default: float) -> float:
    raw = (os.environ.get(name) or "").strip()
    if not raw:
        return default
    try:
        return float(raw)
    except ValueError:
        return default


def is_retryable_llm_error(exc: BaseException) -> bool:
    """是否值得退避重试的瞬时网络/限流错误。"""
    parts = [type(exc).__name__, str(exc)]
    cause = exc.__cause__
    if cause is not None:
        parts.extend([type(cause).__name__, str(cause)])
    blob = " ".join(parts).lower()
    return any(f in blob for f in _RETRYABLE_FRAGMENTS)


def llm_call_with_retry(
    llm: Any,
    messages: list[dict[str, str]],
    *,
    max_retries: int | None = None,
    base_delay_sec: float | None = None,
    **kwargs: Any,
) -> str:
    """
    包装 llm.call()，网络抖动时指数退避重试。
    环境变量：P450_LLM_RETRY_MAX（默认 5）、P450_LLM_RETRY_DELAY_SEC（默认 3）
    """
    retries = max_retries if max_retries is not None else _env_int("P450_LLM_RETRY_MAX", 5)
    delay0 = base_delay_sec if base_delay_sec is not None else _env_float("P450_LLM_RETRY_DELAY_SEC", 3.0)
    last: BaseException | None = None

    for attempt in range(max(1, retries)):
        try:
            out = llm.call(messages, **kwargs)
            return str(out) if out is not None else ""
        except Exception as e:
            last = e
            if not is_retryable_llm_error(e) or attempt + 1 >= retries:
                raise
            wait = delay0 * (2**attempt)
            print(
                f"  [LLM] 网络异常 ({type(e).__name__})，{wait:.0f}s 后重试 "
                f"({attempt + 1}/{retries})…",
                flush=True,
            )
            time.sleep(wait)

    if last is not None:
        raise last
    return ""
