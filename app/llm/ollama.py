"""Ollama client with self-consistency and robust JSON extraction.

A 4B local model is error-prone on a single pass, so decision-critical calls
use multi-pass voting plus a synthesis pass ("trade time for accuracy").
"""
from __future__ import annotations

import json
import re
from collections import Counter
from typing import Any, Callable

import requests

from app.config import LLM_MAX_TOKENS, LLM_PASSSES, LLM_TEMPERATURE, LLM_TIMEOUT, OLLAMA_HOST, OLLAMA_MODEL


def _extract_json(text: str) -> dict[str, Any] | None:
    if not text:
        return None
    cleaned = re.sub(r"<think>.*?</think>", "", text, flags=re.DOTALL).strip()
    cleaned = re.sub(r"^```(?:json)?\s*|\s*```$", "", cleaned, flags=re.IGNORECASE).strip()
    # Try direct parse, then progressively locate the outermost JSON object
    for candidate in (cleaned,):
        try:
            obj = json.loads(candidate)
            if isinstance(obj, dict):
                return obj
        except json.JSONDecodeError:
            pass
    start, end = cleaned.find("{"), cleaned.rfind("}")
    if start >= 0 and end > start:
        try:
            obj = json.loads(cleaned[start:end + 1])
            if isinstance(obj, dict):
                return obj
        except json.JSONDecodeError:
            pass
    # Last resort: repair trailing commas / single quotes
    snippet = cleaned[start:end + 1] if start >= 0 and end > start else cleaned
    snippet = re.sub(r",\s*([}\]])", r"\1", snippet)
    try:
        obj = json.loads(snippet)
        return obj if isinstance(obj, dict) else None
    except json.JSONDecodeError:
        return None


class OllamaClient:
    def __init__(self, host: str | None = None, model: str | None = None,
                 timeout: int | None = None, disabled: bool = False):
        self.host = (host or OLLAMA_HOST).rstrip("/")
        self.preferred_model = model or OLLAMA_MODEL
        self.timeout = timeout or LLM_TIMEOUT
        self.disabled = disabled
        self._resolved_model: str | None = None

    def is_available(self) -> bool:
        if self.disabled:
            return False
        try:
            resp = requests.get(f"{self.host}/api/tags", timeout=4)
            return resp.ok and bool(resp.json().get("models"))
        except Exception:  # noqa: BLE001
            return False

    def list_models(self) -> list[str]:
        if self.disabled:
            return []
        try:
            resp = requests.get(f"{self.host}/api/tags", timeout=5)
            resp.raise_for_status()
            return [m["name"] for m in resp.json().get("models", [])]
        except Exception:  # noqa: BLE001
            return []

    def resolve_model(self) -> str | None:
        if self.disabled:
            return None
        models = self.list_models()
        if not models:
            return None
        if self.preferred_model in models:
            self._resolved_model = self.preferred_model
            return self._resolved_model
        # Prefer the configured Qwen 4B family, then any qwen, then first available
        for candidate in models:
            if "qwen" in candidate.lower() and "4b" in candidate.lower():
                self._resolved_model = candidate
                return candidate
        for candidate in models:
            if "qwen" in candidate.lower():
                self._resolved_model = candidate
                return candidate
        self._resolved_model = models[0]
        return self._resolved_model

    @property
    def model(self) -> str | None:
        return self._resolved_model or self.resolve_model()

    def generate(self, prompt: str, system: str = "", temperature: float | None = None,
                 max_tokens: int | None = None, think: bool = False) -> str | None:
        if self.disabled:
            return None
        model = self.model
        if not model:
            return None
        payload = {
            "model": model,
            "prompt": prompt,
            "stream": False,
            "think": think,
            "options": {
                "temperature": LLM_TEMPERATURE if temperature is None else temperature,
                "num_predict": max_tokens or LLM_MAX_TOKENS,
            },
        }
        if system:
            payload["system"] = system
        try:
            resp = requests.post(f"{self.host}/api/generate", json=payload, timeout=self.timeout)
            resp.raise_for_status()
            return resp.json().get("response", "")
        except Exception:  # noqa: BLE001
            return None

    def structured_json(self, prompt: str, system: str = "", required: list[str] | None = None,
                        temperature: float | None = None, max_tokens: int | None = None) -> dict[str, Any] | None:
        for attempt in range(3):
            suffix = "" if attempt == 0 else (
                "\n\nIMPORTANT: Your previous reply was not valid JSON. "
                "Output ONLY a single valid JSON object with no prose or markdown fences."
            )
            raw = self.generate(prompt + suffix, system=system,
                                temperature=temperature, max_tokens=max_tokens)
            parsed = _extract_json(raw or "")
            if parsed is not None and (not required or all(k in parsed for k in required)):
                parsed["_model"] = self.model
                return parsed
        return None

    def self_consistency(self, prompt: str, system: str = "", n_passes: int | None = None,
                         required: list[str] | None = None,
                         vote_keys: list[str] | None = None,
                         synthesis: bool = True) -> dict[str, Any] | None:
        """Run independent passes, majority-vote key fields, optionally synthesize prose."""
        passes = n_passes or LLM_PASSSES
        outputs: list[dict[str, Any]] = []
        for i in range(passes):
            temp = max(0.1, LLM_TEMPERATURE + 0.08 * i)
            parsed = self.structured_json(prompt, system=system, required=required, temperature=temp)
            if parsed:
                outputs.append(parsed)
        if not outputs:
            return None
        if len(outputs) == 1:
            merged = dict(outputs[0])
            merged["_consensus"] = "single_pass"
            merged["_passes"] = 1
            return merged

        merged: dict[str, Any] = {}
        vote_keys = vote_keys or []
        for key in vote_keys:
            values = [str(o.get(key, "")).strip().lower() for o in outputs if o.get(key) is not None]
            if values:
                merged[key] = Counter(values).most_common(1)[0][0]
        for key in outputs[0]:
            if key in merged or key.startswith("_"):
                continue
            vals = [o[key] for o in outputs if key in o]
            if all(isinstance(v, (str, int, float, bool)) for v in vals):
                counter = Counter(str(v) for v in vals)
                merged[key] = counter.most_common(1)[0][0]
            elif isinstance(vals[0], list):
                # Union of lists preserving order
                seen: list[Any] = []
                for v in vals:
                    for item in v:
                        if item not in seen:
                            seen.append(item)
                merged[key] = seen[:12]
            elif isinstance(vals[0], dict):
                flat: dict[str, Any] = {}
                for v in vals:
                    flat.update(v)
                merged[key] = flat
        merged["_consensus"] = f"majority_of_{len(outputs)}"
        merged["_passes"] = len(outputs)

        if synthesis:
            synth_prompt = (
                "You are synthesizing several independent analyses of the same bioinformatics dataset. "
                "Produce ONE final, accurate JSON object obeying the original schema. "
                "Resolve disagreements by prioritizing conclusions supported by the computed numbers and "
                "the majority of passes. Do not invent numbers.\n\n"
                f"INDEPENDENT PASSES:\n{json.dumps(outputs, ensure_ascii=False, indent=2)[:12000]}\n\n"
                "Return ONLY the final JSON object."
            )
            final = self.structured_json(synth_prompt, system=system, required=required, temperature=0.1)
            if final:
                final["_consensus"] = f"majority_of_{len(outputs)}_plus_synthesis"
                final["_passes"] = len(outputs) + 1
                final["_model"] = self.model
                return final
        merged["_model"] = self.model
        return merged
