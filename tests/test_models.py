"""The HTTP backend against a local fake provider that misbehaves."""
import json
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer

import pytest

from headroom.models import InfraError, OpenAIChat

KEY = "sk-test-CANARYKEY123"
GOOD = {"model": "vendor/model-x", "choices": [{"finish_reason": "stop", "message": {"role": "assistant", "content": "hi"}}],
        "usage": {"prompt_tokens": 11, "completion_tokens": 3, "total_tokens": 14}}


class Fake:
    def __init__(self, replies):
        self.replies, self.seen = list(replies), []
        fake = self

        class H(BaseHTTPRequestHandler):
            def log_message(self, *a):
                pass

            def do_POST(self):
                body = self.rfile.read(int(self.headers["Content-Length"]))
                fake.seen.append({"path": self.path, "auth": self.headers.get("Authorization"), "body": json.loads(body)})
                status, payload = fake.replies.pop(0) if len(fake.replies) > 1 else fake.replies[0]
                data = payload if isinstance(payload, bytes) else json.dumps(payload).encode()
                self.send_response(status)
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)

        self.server = HTTPServer(("127.0.0.1", 0), H)
        threading.Thread(target=self.server.serve_forever, daemon=True).start()
        self.url = "http://127.0.0.1:%d/v1" % self.server.server_address[1]


@pytest.fixture
def fake(monkeypatch):
    for v in ("HTTP_PROXY", "HTTPS_PROXY", "http_proxy", "https_proxy", "ALL_PROXY", "all_proxy"):
        monkeypatch.delenv(v, raising=False)
    made = []

    def make(replies):
        f = Fake(replies)
        made.append(f)
        return f
    yield make
    for f in made:
        f.server.shutdown()


def client(f, **kw):
    sleeps = []
    c = OpenAIChat(f.url, "vendor/model-x", KEY, sleep=sleeps.append, **kw)
    return c, sleeps


def test_request_shape_and_parse(fake):
    f = fake([(200, GOOD)])
    c, _ = client(f, temperature=0.7, seed=5, extra_body={"provider": {"order": ["a"]}})
    tools = [{"type": "function", "function": {"name": "t", "parameters": {}}}]
    out = c.complete([{"role": "user", "content": "q"}], tools, max_tokens=77)
    assert (out.prompt_tokens, out.completion_tokens, out.model, out.finish_reason) == (11, 3, "vendor/model-x", "stop")
    assert out.message == {"role": "assistant", "content": "hi"}
    seen = f.seen[0]
    assert seen["path"] == "/v1/chat/completions" and seen["auth"] == "Bearer " + KEY
    assert seen["body"] == {"model": "vendor/model-x", "messages": [{"role": "user", "content": "q"}], "tools": tools,
                            "max_tokens": 77, "temperature": 0.7, "seed": 5, "provider": {"order": ["a"]}}


def test_temperature_and_seed_are_omitted_unless_set(fake):
    f = fake([(200, GOOD)])
    client(f)[0].complete([], [], 5)
    assert "temperature" not in f.seen[0]["body"] and "seed" not in f.seen[0]["body"]


def test_retries_transient_failures_with_backoff(fake):
    f = fake([(429, {"error": "slow down"}), (503, b"oops"), (200, b"not json"), (200, GOOD)])
    c, sleeps = client(f)
    assert c.complete([], [], 5).prompt_tokens == 11
    assert len(f.seen) == 4 and sleeps == [2.0, 4.0, 8.0]


def test_gives_up_after_the_retry_limit(fake):
    f = fake([(500, b"down")])
    c, sleeps = client(f, retries=3)
    with pytest.raises(InfraError):
        c.complete([], [], 5)
    assert len(f.seen) == 4 and len(sleeps) == 3


@pytest.mark.parametrize("status", [400, 401, 403, 404])
def test_does_not_retry_a_request_that_can_never_work(fake, status):
    f = fake([(status, {"error": {"message": "no: Bearer " + KEY}})])
    c, sleeps = client(f)
    with pytest.raises(InfraError) as e:
        c.complete([], [], 5)
    assert len(f.seen) == 1 and sleeps == []
    assert KEY not in str(e.value) and "[key]" in str(e.value)


@pytest.mark.parametrize("payload", [
    dict(GOOD, usage=None),
    {k: v for k, v in GOOD.items() if k != "usage"},
    dict(GOOD, usage={"prompt_tokens": 11}),
    dict(GOOD, usage={"prompt_tokens": "11", "completion_tokens": 3}),
    dict(GOOD, usage={"prompt_tokens": -1, "completion_tokens": 3}),
    dict(GOOD, usage={"prompt_tokens": True, "completion_tokens": 3}),
    dict(GOOD, usage={"prompt_tokens": 1.5, "completion_tokens": 3}),
    dict(GOOD, choices=[]),
    dict(GOOD, choices=[{"message": {"role": "user", "content": "x"}}]),
    dict(GOOD, choices=[{"message": "hi"}]),
    {"error": {"message": "overloaded"}},
    [],
])
def test_a_response_without_trustworthy_usage_is_never_accepted(fake, payload):
    f = fake([(200, payload)])
    c, _ = client(f, retries=1)
    with pytest.raises(InfraError):
        c.complete([], [], 5)


def test_connection_refused_is_an_infra_error(monkeypatch):
    for v in ("HTTP_PROXY", "HTTPS_PROXY", "http_proxy", "https_proxy"):
        monkeypatch.delenv(v, raising=False)
    c = OpenAIChat("http://127.0.0.1:1/v1", "m", KEY, retries=1, sleep=lambda s: None)
    with pytest.raises(InfraError) as e:
        c.complete([], [], 5)
    assert KEY not in str(e.value)


def test_key_is_not_in_the_description_or_repr(fake):
    f = fake([(200, GOOD)])
    c, _ = client(f)
    assert KEY not in json.dumps(c.describe()) and KEY not in repr(c)
