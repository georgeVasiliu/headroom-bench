"""Model backends. A backend turns (messages, tools, max_tokens) into one
assistant message plus the provider's token counts."""
import json
import time
import urllib.error
import urllib.request
from dataclasses import dataclass


class InfraError(RuntimeError):
    """The model service failed. The run is void, not a result."""


@dataclass
class Completion:
    message: dict            # the assistant message as the provider returned it
    prompt_tokens: int
    completion_tokens: int
    model: str | None        # the model the provider says served the call
    finish_reason: str | None
    usage_raw: dict | None = None   # the provider's whole usage object, for the record
    provider: str | None = None     # upstream host, where a router reports one


class OpenAIChat:
    """Any OpenAI-compatible chat-completions endpoint (OpenRouter is one).
    Standard library only. The API key is sent in a header and never stored
    anywhere else."""

    RETRY_STATUS = {408, 409, 429, 500, 502, 503, 504, 520, 522, 524, 529}

    def __init__(self, base_url, model, api_key, temperature=None, seed=None,
                 timeout_s=600.0, retries=5, extra_body=None, sleep=time.sleep):
        self.url = base_url.rstrip("/") + "/chat/completions"
        self.model = model
        self._key = api_key
        self.temperature, self.seed = temperature, seed
        self.timeout_s, self.retries = timeout_s, retries
        self.extra_body = dict(extra_body or {})
        self._sleep = sleep

    def describe(self):
        return {"backend": "openai-chat", "url": self.url, "model": self.model,
                "temperature": self.temperature, "seed": self.seed, "extra_body": self.extra_body}

    def complete(self, messages, tools, max_tokens):
        body = dict(self.extra_body, model=self.model, messages=messages, tools=tools, max_tokens=int(max_tokens))
        if self.temperature is not None:
            body["temperature"] = self.temperature
        if self.seed is not None:
            body["seed"] = self.seed
        data = json.dumps(body).encode()
        last = None
        for attempt in range(self.retries + 1):
            if attempt:
                self._sleep(min(60.0, 2.0 ** attempt))
            req = urllib.request.Request(self.url, data=data, method="POST", headers={
                "Content-Type": "application/json", "Authorization": "Bearer " + self._key})
            try:
                with urllib.request.urlopen(req, timeout=self.timeout_s) as resp:
                    raw = resp.read()
            except urllib.error.HTTPError as e:
                detail = e.read(2000).decode("utf-8", "replace")
                last = "HTTP %d: %s" % (e.code, detail)
                if e.code in self.RETRY_STATUS:
                    continue
                raise InfraError(self._scrub(last)) from None
            except (urllib.error.URLError, TimeoutError, ConnectionError, OSError) as e:
                last = "%s: %s" % (type(e).__name__, e)
                continue
            try:
                return self._parse(json.loads(raw))
            except (ValueError, KeyError, TypeError, IndexError) as e:
                last = "bad response (%s: %s): %s" % (type(e).__name__, e, raw[:500].decode("utf-8", "replace"))
                continue
        raise InfraError(self._scrub("model call failed after %d attempts; last: %s" % (self.retries + 1, last)))

    def _scrub(self, text):
        return text.replace(self._key, "[key]") if self._key else text

    @staticmethod
    def _parse(obj):
        if "error" in obj and "choices" not in obj:
            raise ValueError("provider error: %s" % json.dumps(obj["error"])[:300])
        choice = obj["choices"][0]
        msg = choice["message"]
        if not isinstance(msg, dict) or msg.get("role") != "assistant":
            raise ValueError("no assistant message")
        usage = obj["usage"]
        p, c = usage["prompt_tokens"], usage["completion_tokens"]
        # No usage, no budget: refuse to guess.
        if not (isinstance(p, int) and isinstance(c, int)) or isinstance(p, bool) or isinstance(c, bool) or p < 0 or c < 0:
            raise ValueError("token usage missing or malformed")
        return Completion(msg, p, c, obj.get("model"), choice.get("finish_reason"), usage,
                          obj.get("provider") if isinstance(obj.get("provider"), str) else None)
