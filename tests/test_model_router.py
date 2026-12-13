"""Offline regression tests for pm_ultracool.model_router and pm_ultracool.archive_cache."""

from __future__ import annotations

import os
from pathlib import Path
from types import SimpleNamespace

from pm_ultracool.archive_cache import ArchiveQueryCache
from pm_ultracool.model_router import (
    DEFAULT_ROUTES,
    ModelRouter,
    RouteSpec,
    enable_jax_cache,
)


class _FakeUsage:
    total_input_tokens = 12
    total_output_tokens = 8
    total_cached_tokens = 4


class _FakeInteractions:
    def __init__(self) -> None:
        self.calls: list[dict] = []

    def create(self, **kwargs):
        self.calls.append(kwargs)
        if kwargs.get("response_mime_type") == "application/json":
            return SimpleNamespace(
                output_text='{"score": 0.91, "keep": true}',
                usage=_FakeUsage(),
            )
        return SimpleNamespace(
            output_text=f"echo:{kwargs['input']}",
            usage=_FakeUsage(),
        )


class _FakeClient:
    def __init__(self) -> None:
        self.interactions = _FakeInteractions()


def test_default_routes_present() -> None:
    for tier in (
        "local_draft",
        "batch_triage",
        "vet_decision",
        "embed_multimodal",
        "research_synth",
        "deep_synth",
        "deep_audit",
        "external_referee",
    ):
        assert tier in DEFAULT_ROUTES
        assert isinstance(DEFAULT_ROUTES[tier], RouteSpec)
    assert DEFAULT_ROUTES["research_synth"].model == "gemini-4-argon"


def test_sqlite_cache_and_usage_telemetry(tmp_path: Path) -> None:
    db = tmp_path / "cache.sqlite"
    router = ModelRouter(cache_path=db)
    fake = _FakeClient()
    router._clients["v1"] = fake

    first = router.run_text("batch_triage", "Gaia DR4 candidate 1")
    second = router.run_text("batch_triage", "Gaia DR4 candidate 1")

    assert first == "echo:Gaia DR4 candidate 1"
    assert second == first
    assert len(fake.interactions.calls) == 1
    assert router.cache_stats() == {"entries": 1, "cache_hits": 1}
    summary = router.usage_summary()
    assert len(summary) == 1
    assert summary[0]["calls"] == 2
    assert summary[0]["cache_hits"] == 1
    assert summary[0]["input_tokens"] == 12
    assert summary[0]["output_tokens"] == 8
    assert summary[0]["cached_tokens"] == 4


def test_structured_output_uses_json_schema(tmp_path: Path) -> None:
    router = ModelRouter(cache_path=tmp_path / "cache.sqlite")
    fake = _FakeClient()
    router._clients["v1"] = fake
    schema = {"type": "object", "properties": {"score": {"type": "number"}, "keep": {"type": "boolean"}}}

    parsed = router.run_structured("batch_triage", "score candidate", schema)
    assert parsed == {"score": 0.91, "keep": True}
    assert fake.interactions.calls[0]["response_mime_type"] == "application/json"
    assert fake.interactions.calls[0]["response_format"] == schema


def test_concurrent_runner_preserves_order(tmp_path: Path) -> None:
    router = ModelRouter(cache_path=tmp_path / "cache.sqlite")
    fake = _FakeClient()
    router._clients["v1"] = fake

    prompts = [f"item-{i}" for i in range(5)]
    outputs = router.run_text_concurrent("research_synth", prompts, max_concurrency=3)
    assert outputs == [f"echo:item-{i}" for i in range(5)]
    assert len(fake.interactions.calls) == 5


def test_archive_query_cache_avoids_repeat_fetch(tmp_path: Path) -> None:
    cache = ArchiveQueryCache(tmp_path / "archive.sqlite")
    calls = 0

    def _fetch():
        nonlocal calls
        calls += 1
        return [{"source_id": 123, "g": 20.1}]

    a = cache.get_or_fetch("gaia_tap", {"ra": 180.0}, _fetch)
    b = cache.get_or_fetch("gaia_tap", {"ra": 180.0}, _fetch)
    assert a == b
    assert calls == 1


def test_enable_jax_cache_sets_env(tmp_path: Path) -> None:
    os.environ.pop("JAX_COMPILATION_CACHE_DIR", None)
    p = enable_jax_cache(tmp_path / ".jax_cache")
    assert p.is_dir()
    assert os.environ["JAX_COMPILATION_CACHE_DIR"] == str(p)
