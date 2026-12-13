# /// script
# requires-python = ">=3.10"
# dependencies = [
#   "google-genai>=3.5.0",
# ]
# ///
"""Task-based model router for scientific research pipelines.

Features:
- Cost-tiered Gemini routing (Flash-Lite, Decision-1, Embedding-2, Argon, Neon, Carbon)
- Persistent SQLite response cache + per-tier token telemetry ledger (`data/.llm_cache.sqlite`)
- Gemini Context Caching (`create_context_cache` / `delete_context_cache` / `cached_content`)
- Structured JSON output (`run_structured` with Pydantic model or JSON Schema)
- Bounded async concurrency (`run_text_many`) and Gemini Batch API helpers (`submit_batch`)
- Optional zero-cost local Ollama tier (`local_draft`, e.g., Gemma 4)
- Optional cross-provider `external_referee` tier (Anthropic Claude or OpenAI GPT via stdlib HTTP)
- Persistent JAX XLA compilation cache helper (`enable_jax_cache`)
"""

from __future__ import annotations

import asyncio
import hashlib
import json
import os
import sqlite3
import time
import urllib.error
import urllib.request
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Literal, TypeVar

try:
    from datetime import UTC
except ImportError:  # Python 3.10 fallback
    UTC = timezone.utc  # noqa: UP017

TModel = TypeVar("TModel")

Provider = Literal["gemini", "ollama", "anthropic", "openai"]

TaskTier = Literal[
    "local_draft",       # Free local model (Ollama/Gemma 4) for formatting & boilerplate
    "batch_triage",      # Fast, low-cost text/tabular filtering
    "vet_decision",      # Calibrated yes/no, choice, or rubric scoring
    "embed_multimodal",  # Image cutouts, light curves, spectra, documents
    "research_synth",    # Routine archival cross-checking & candidate dossiers
    "deep_synth",        # Multi-step synthesis & complex scientific drafting
    "deep_audit",        # Complex math, systematics, & final verification
    "external_referee",  # Independent non-Gemini second referee (Claude or GPT)
]

TextTier = Literal[
    "local_draft",
    "batch_triage",
    "research_synth",
    "deep_synth",
    "deep_audit",
    "external_referee",
]


@dataclass(frozen=True)
class RouteSpec:
    model: str
    api_version: str = "v1"
    provider: Provider = "gemini"


def _default_external_referee() -> RouteSpec:
    provider_raw = os.getenv("EXTERNAL_REFEREE_PROVIDER", "anthropic").strip().lower()
    if provider_raw == "openai":
        return RouteSpec(
            model=os.getenv("EXTERNAL_REFEREE_MODEL", "gpt-5.4"),
            provider="openai",
        )
    return RouteSpec(
        model=os.getenv("EXTERNAL_REFEREE_MODEL", "claude-sonnet-4-6"),
        provider="anthropic",
    )


DEFAULT_ROUTES: dict[TaskTier, RouteSpec] = {
    "local_draft": RouteSpec(
        model=os.getenv("LOCAL_DRAFT_MODEL", "gemma-4-26b-a4b-it"),
        provider="ollama",
    ),
    "batch_triage": RouteSpec(model="gemini-3.5-flash-lite"),
    "vet_decision": RouteSpec(model="gemini-decision-1", api_version="v1beta"),
    "embed_multimodal": RouteSpec(model="gemini-embedding-2"),
    "research_synth": RouteSpec(model="gemini-4-argon"),
    "deep_synth": RouteSpec(model="gemini-4-neon"),
    "deep_audit": RouteSpec(model="gemini-4-carbon"),
    "external_referee": _default_external_referee(),
}

BATCH_TERMINAL_STATES = frozenset(
    {
        "JOB_STATE_SUCCEEDED",
        "JOB_STATE_FAILED",
        "JOB_STATE_CANCELLED",
        "JOB_STATE_PAUSED",
    }
)


def enable_jax_cache(cache_dir: Path | str = Path("data/.jax_cache")) -> Path:
    """Enable persistent JAX XLA compilation caching to skip repeat JIT startup."""
    path = Path(cache_dir).resolve()
    path.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("JAX_COMPILATION_CACHE_DIR", str(path))
    os.environ.setdefault("JAX_PERSISTENT_CACHE_MIN_COMPILE_TIME_SECS", "0.5")
    return path


def _schema_to_json_schema(response_schema: Any) -> dict[str, Any]:
    if isinstance(response_schema, dict):
        return response_schema
    if hasattr(response_schema, "model_json_schema"):
        return dict(response_schema.model_json_schema())
    raise TypeError(
        "response_schema must be a JSON schema dict or Pydantic BaseModel subclass."
    )


class ResponseCache:
    """Thread-safe SQLite disk cache and token telemetry ledger."""

    def __init__(self, db_path: Path) -> None:
        self.db_path = Path(db_path)
        self.db_path.parent.mkdir(parents=True, exist_ok=True)
        with self._connect() as conn:
            conn.execute(
                """
                CREATE TABLE IF NOT EXISTS responses (
                    cache_key TEXT PRIMARY KEY,
                    provider TEXT NOT NULL,
                    model TEXT NOT NULL,
                    response_text TEXT NOT NULL,
                    created_at TEXT NOT NULL,
                    hits INTEGER NOT NULL DEFAULT 0
                )
                """
            )
            conn.execute(
                """
                CREATE TABLE IF NOT EXISTS usage_log (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    ts TEXT NOT NULL,
                    tier TEXT NOT NULL,
                    provider TEXT NOT NULL,
                    model TEXT NOT NULL,
                    cache_hit INTEGER NOT NULL,
                    input_tokens INTEGER NOT NULL DEFAULT 0,
                    output_tokens INTEGER NOT NULL DEFAULT 0,
                    cached_tokens INTEGER NOT NULL DEFAULT 0
                )
                """
            )

    def _connect(self) -> sqlite3.Connection:
        return sqlite3.connect(self.db_path, timeout=30.0)

    @staticmethod
    def make_key(
        spec: RouteSpec,
        prompt: Any,
        system_instruction: str | None,
        cached_content: str | None = None,
        json_schema: dict[str, Any] | None = None,
    ) -> str:
        payload = {
            "provider": spec.provider,
            "api_version": spec.api_version,
            "model": spec.model,
            "system_instruction": system_instruction or "",
            "cached_content": cached_content or "",
            "json_schema": json_schema,
            "prompt": prompt,
        }
        canonical = json.dumps(payload, sort_keys=True, default=repr)
        return hashlib.sha256(canonical.encode("utf-8")).hexdigest()

    def get(self, cache_key: str) -> str | None:
        with self._connect() as conn:
            row = conn.execute(
                "SELECT response_text FROM responses WHERE cache_key = ?",
                (cache_key,),
            ).fetchone()
            if row is None:
                return None
            conn.execute(
                "UPDATE responses SET hits = hits + 1 WHERE cache_key = ?",
                (cache_key,),
            )
            return str(row[0])

    def set(self, cache_key: str, spec: RouteSpec, response_text: str) -> None:
        if not response_text:
            return
        now = datetime.now(UTC).isoformat()
        with self._connect() as conn:
            conn.execute(
                """
                INSERT OR REPLACE INTO responses
                    (cache_key, provider, model, response_text, created_at, hits)
                VALUES (?, ?, ?, ?, ?, 0)
                """,
                (cache_key, spec.provider, spec.model, response_text, now),
            )

    def record_usage(
        self,
        tier: str,
        spec: RouteSpec,
        *,
        cache_hit: bool,
        input_tokens: int = 0,
        output_tokens: int = 0,
        cached_tokens: int = 0,
    ) -> None:
        now = datetime.now(UTC).isoformat()
        with self._connect() as conn:
            conn.execute(
                """
                INSERT INTO usage_log
                    (ts, tier, provider, model, cache_hit, input_tokens, output_tokens, cached_tokens)
                VALUES (?, ?, ?, ?, ?, ?, ?, ?)
                """,
                (
                    now,
                    tier,
                    spec.provider,
                    spec.model,
                    1 if cache_hit else 0,
                    int(input_tokens or 0),
                    int(output_tokens or 0),
                    int(cached_tokens or 0),
                ),
            )

    def stats(self) -> dict[str, int]:
        with self._connect() as conn:
            row = conn.execute(
                "SELECT COUNT(*), COALESCE(SUM(hits), 0) FROM responses"
            ).fetchone()
        return {"entries": int(row[0]), "cache_hits": int(row[1])}

    def usage_summary(self) -> list[dict[str, Any]]:
        with self._connect() as conn:
            rows = conn.execute(
                """
                SELECT
                    tier,
                    provider,
                    model,
                    COUNT(*) AS total_calls,
                    COALESCE(SUM(cache_hit), 0) AS cache_hits,
                    COALESCE(SUM(input_tokens), 0) AS input_tokens,
                    COALESCE(SUM(output_tokens), 0) AS output_tokens,
                    COALESCE(SUM(cached_tokens), 0) AS cached_tokens
                FROM usage_log
                GROUP BY tier, provider, model
                ORDER BY total_calls DESC, tier ASC
                """
            ).fetchall()
        return [
            {
                "tier": r[0],
                "provider": r[1],
                "model": r[2],
                "calls": int(r[3]),
                "cache_hits": int(r[4]),
                "input_tokens": int(r[5]),
                "output_tokens": int(r[6]),
                "cached_tokens": int(r[7]),
            }
            for r in rows
        ]


def _http_post_json(
    url: str,
    payload: dict[str, Any],
    headers: dict[str, str],
    timeout: float = 120.0,
) -> dict[str, Any]:
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(url, data=data, headers=headers, method="POST")
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as exc:
        body = exc.read().decode("utf-8", errors="replace")
        raise RuntimeError(f"HTTP {exc.code} from {url}: {body[:500]}") from exc


class ModelRouter:
    """Routes pipeline tasks across Gemini, local Ollama, and optional external referees."""

    def __init__(
        self,
        routes: dict[TaskTier, RouteSpec] | None = None,
        cache_path: Path | str | None = Path("data/.llm_cache.sqlite"),
    ) -> None:
        self.routes = dict(routes) if routes is not None else dict(DEFAULT_ROUTES)
        self._clients: dict[str, Any] = {}
        self.cache: ResponseCache | None = (
            ResponseCache(Path(cache_path)) if cache_path is not None else None
        )

    def client_for(self, api_version: str = "v1") -> Any:
        if api_version not in self._clients:
            from google import genai

            self._clients[api_version] = genai.Client(
                http_options={"api_version": api_version}
            )
        return self._clients[api_version]

    def cache_stats(self) -> dict[str, int]:
        if self.cache is None:
            return {"entries": 0, "cache_hits": 0}
        return self.cache.stats()

    def usage_summary(self) -> list[dict[str, Any]]:
        if self.cache is None:
            return []
        return self.cache.usage_summary()

    def create_context_cache(
        self,
        tier: Literal["batch_triage", "research_synth", "deep_synth", "deep_audit"],
        *,
        contents: Any = None,
        system_instruction: str | None = None,
        ttl: str = "3600s",
        display_name: str | None = None,
    ) -> str:
        """Create a Gemini context cache and return its resource name (`cachedContents/...`)."""
        spec = self.routes[tier]
        if spec.provider != "gemini":
            raise ValueError(f"Context caching requires Gemini, got {spec.provider}")
        from google.genai import types

        client = self.client_for(spec.api_version)
        cfg_kwargs: dict[str, Any] = {"ttl": ttl}
        if contents is not None:
            cfg_kwargs["contents"] = contents
        if system_instruction is not None:
            cfg_kwargs["system_instruction"] = system_instruction
        if display_name is not None:
            cfg_kwargs["display_name"] = display_name
        cached = client.caches.create(
            model=spec.model,
            config=types.CreateCachedContentConfig(**cfg_kwargs),
        )
        return str(cached.name)

    def delete_context_cache(
        self, cache_name: str, *, api_version: str = "v1"
    ) -> None:
        """Delete a Gemini context cache when finished."""
        client = self.client_for(api_version)
        client.caches.delete(name=cache_name)

    def _call_ollama(
        self,
        spec: RouteSpec,
        prompt: str,
        system_instruction: str | None,
    ) -> tuple[str, int, int]:
        base_url = os.getenv("OLLAMA_HOST", "http://127.0.0.1:11434").rstrip("/")
        messages: list[dict[str, str]] = []
        if system_instruction:
            messages.append({"role": "system", "content": system_instruction})
        messages.append({"role": "user", "content": prompt})
        body = _http_post_json(
            f"{base_url}/api/chat",
            {"model": spec.model, "messages": messages, "stream": False},
            headers={"Content-Type": "application/json"},
            timeout=180.0,
        )
        return (
            str(body["message"]["content"]),
            int(body.get("prompt_eval_count", 0) or 0),
            int(body.get("eval_count", 0) or 0),
        )

    def _call_anthropic(
        self,
        spec: RouteSpec,
        prompt: str,
        system_instruction: str | None,
    ) -> tuple[str, int, int]:
        api_key = os.getenv("ANTHROPIC_API_KEY")
        if not api_key:
            raise OSError(
                "ANTHROPIC_API_KEY is not set. Set it or switch "
                "EXTERNAL_REFEREE_PROVIDER=openai (or use mumo in Antigravity)."
            )
        payload: dict[str, Any] = {
            "model": spec.model,
            "max_tokens": 4096,
            "messages": [{"role": "user", "content": prompt}],
        }
        if system_instruction:
            payload["system"] = system_instruction
        body = _http_post_json(
            "https://api.anthropic.com/v1/messages",
            payload,
            headers={
                "Content-Type": "application/json",
                "x-api-key": api_key,
                "anthropic-version": "2023-06-01",
            },
            timeout=180.0,
        )
        blocks = body.get("content", [])
        text = "\n".join(
            str(b.get("text", "")) for b in blocks if b.get("type") == "text"
        )
        usage = body.get("usage", {})
        return (
            text,
            int(usage.get("input_tokens", 0) or 0),
            int(usage.get("output_tokens", 0) or 0),
        )

    def _call_openai(
        self,
        spec: RouteSpec,
        prompt: str,
        system_instruction: str | None,
        json_schema: dict[str, Any] | None = None,
    ) -> tuple[str, int, int]:
        api_key = os.getenv("OPENAI_API_KEY")
        if not api_key:
            raise OSError(
                "OPENAI_API_KEY is not set. Set it or switch "
                "EXTERNAL_REFEREE_PROVIDER=anthropic (or use mumo in Antigravity)."
            )
        messages: list[dict[str, str]] = []
        if system_instruction:
            messages.append({"role": "system", "content": system_instruction})
        messages.append({"role": "user", "content": prompt})
        payload: dict[str, Any] = {"model": spec.model, "messages": messages}
        if json_schema is not None:
            payload["response_format"] = {
                "type": "json_schema",
                "json_schema": {"name": "structured_output", "schema": json_schema},
            }
        body = _http_post_json(
            "https://api.openai.com/v1/chat/completions",
            payload,
            headers={
                "Content-Type": "application/json",
                "Authorization": f"Bearer {api_key}",
            },
            timeout=180.0,
        )
        usage = body.get("usage", {})
        return (
            str(body["choices"][0]["message"]["content"]),
            int(usage.get("prompt_tokens", 0) or 0),
            int(usage.get("completion_tokens", 0) or 0),
        )

    def run_text(
        self,
        tier: TextTier,
        prompt: Any,
        system_instruction: str | None = None,
        *,
        cached_content: str | None = None,
        response_schema: Any = None,
        use_cache: bool = True,
        force_refresh: bool = False,
    ) -> str:
        """Run a text or multimodal interaction with disk caching & telemetry."""
        spec = self.routes[tier]
        json_schema = (
            _schema_to_json_schema(response_schema)
            if response_schema is not None
            else None
        )
        cache_key: str | None = None
        if self.cache is not None and use_cache:
            cache_key = self.cache.make_key(
                spec,
                prompt,
                system_instruction,
                cached_content=cached_content,
                json_schema=json_schema,
            )
            if not force_refresh:
                cached = self.cache.get(cache_key)
                if cached is not None:
                    self.cache.record_usage(tier, spec, cache_hit=True)
                    return cached

        in_tok = 0
        out_tok = 0
        cached_tok = 0
        if spec.provider == "gemini":
            client = self.client_for(spec.api_version)
            kwargs: dict[str, Any] = {"model": spec.model, "input": prompt}
            if system_instruction:
                kwargs["system_instruction"] = system_instruction
            if cached_content:
                kwargs["cached_content"] = cached_content
            if json_schema is not None:
                kwargs["response_format"] = json_schema
                kwargs["response_mime_type"] = "application/json"
            interaction = client.interactions.create(**kwargs)
            text = str(interaction.output_text)
            usage = getattr(interaction, "usage", None)
            if usage is not None:
                in_tok = int(getattr(usage, "total_input_tokens", 0) or 0)
                out_tok = int(getattr(usage, "total_output_tokens", 0) or 0)
                cached_tok = int(getattr(usage, "total_cached_tokens", 0) or 0)
        elif spec.provider == "ollama":
            text, in_tok, out_tok = self._call_ollama(
                spec, str(prompt), system_instruction
            )
        elif spec.provider == "anthropic":
            text, in_tok, out_tok = self._call_anthropic(
                spec, str(prompt), system_instruction
            )
        elif spec.provider == "openai":
            text, in_tok, out_tok = self._call_openai(
                spec, str(prompt), system_instruction, json_schema=json_schema
            )
        else:
            raise ValueError(f"Unsupported provider: {spec.provider}")

        if self.cache is not None:
            if cache_key is not None and use_cache:
                self.cache.set(cache_key, spec, text)
            self.cache.record_usage(
                tier,
                spec,
                cache_hit=False,
                input_tokens=in_tok,
                output_tokens=out_tok,
                cached_tokens=cached_tok,
            )
        return text

    def run_structured(
        self,
        tier: TextTier,
        prompt: Any,
        response_schema: type[TModel] | dict[str, Any],
        system_instruction: str | None = None,
        *,
        cached_content: str | None = None,
        use_cache: bool = True,
        force_refresh: bool = False,
    ) -> TModel | dict[str, Any]:
        """Run a structured JSON request and validate/parse the result."""
        raw = self.run_text(
            tier,
            prompt,
            system_instruction=system_instruction,
            cached_content=cached_content,
            response_schema=response_schema,
            use_cache=use_cache,
            force_refresh=force_refresh,
        )
        if hasattr(response_schema, "model_validate_json"):
            return response_schema.model_validate_json(raw)  # type: ignore[return-value]
        return json.loads(raw)

    async def run_text_many(
        self,
        tier: TextTier,
        prompts: Sequence[Any],
        system_instruction: str | None = None,
        *,
        cached_content: str | None = None,
        response_schema: Any = None,
        max_concurrency: int = 8,
        use_cache: bool = True,
    ) -> list[str]:
        """Run multiple prompts concurrently with bounded parallelism, preserving order."""
        sem = asyncio.Semaphore(max(1, max_concurrency))

        async def _worker(item: Any) -> str:
            async with sem:
                return await asyncio.to_thread(
                    self.run_text,
                    tier,
                    item,
                    system_instruction,
                    cached_content=cached_content,
                    response_schema=response_schema,
                    use_cache=use_cache,
                )

        return list(await asyncio.gather(*(_worker(p) for p in prompts)))

    def run_text_concurrent(
        self,
        tier: TextTier,
        prompts: Sequence[Any],
        system_instruction: str | None = None,
        *,
        cached_content: str | None = None,
        response_schema: Any = None,
        max_concurrency: int = 8,
        use_cache: bool = True,
    ) -> list[str]:
        """Synchronous convenience wrapper around `run_text_many`."""
        return asyncio.run(
            self.run_text_many(
                tier,
                prompts,
                system_instruction=system_instruction,
                cached_content=cached_content,
                response_schema=response_schema,
                max_concurrency=max_concurrency,
                use_cache=use_cache,
            )
        )

    def submit_batch(
        self,
        tier: Literal["batch_triage", "research_synth", "deep_synth", "deep_audit"],
        src: str | Sequence[str],
        system_instruction: str | None = None,
    ) -> Any:
        """Submit a 50%-cheaper asynchronous Gemini Batch job."""
        spec = self.routes[tier]
        if spec.provider != "gemini":
            raise ValueError(
                f"Batch API is only supported for Gemini routes, got {spec.provider}"
            )
        client = self.client_for(spec.api_version)
        if isinstance(src, str):
            batch_src: Any = src
        else:
            batch_src = []
            for text in src:
                full_text = f"{system_instruction}\n\n{text}" if system_instruction else text
                batch_src.append(
                    {
                        "contents": [{"parts": [{"text": full_text}], "role": "user"}],
                        "config": {"response_modalities": ["text"]},
                    }
                )
        return client.batches.create(model=spec.model, src=batch_src)

    def wait_for_batch(
        self,
        job_name: str,
        *,
        api_version: str = "v1",
        poll_interval: float = 30.0,
    ) -> Any:
        """Poll a Gemini Batch job until it reaches a terminal state."""
        client = self.client_for(api_version)
        job = client.batches.get(name=job_name)
        while str(job.state) not in BATCH_TERMINAL_STATES:
            time.sleep(poll_interval)
            job = client.batches.get(name=job_name)
        return job

    def decide(
        self,
        shared_input: Any,
        questions: Mapping[str, Any],
    ) -> Any:
        """Run calibrated decision scoring via gemini-decision-1 (v1beta)."""
        spec = self.routes["vet_decision"]
        client = self.client_for(spec.api_version)
        return client.decisions.create(
            model=spec.model,
            input=shared_input,
            questions=questions,
            api_version=spec.api_version,
        )

    def embed(self, contents: Any) -> Any:
        """Generate multimodal embeddings via gemini-embedding-2."""
        spec = self.routes["embed_multimodal"]
        client = self.client_for(spec.api_version)
        return client.models.embed_content(
            model=spec.model,
            contents=contents,
        )
