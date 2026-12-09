"""End to end: the command-line entry point, real HTTP, real sandbox, with a
fake provider playing a short script."""
import json
import os
import subprocess
import sys
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TASK = os.path.join(REPO, "tasks", "tricover")
KEY = "sk-CANARYKEY-e2e"
ROWS = "\n".join(" ".join(str((i + 2 * j + i * j) % 3) for j in range(16)) for i in range(31)) + "\n"


def tool(name, **args):
    return {"role": "assistant", "content": None, "tool_calls": [
        {"id": "c1", "type": "function", "function": {"name": name, "arguments": json.dumps(args)}}]}


def provider(script):
    seen = []

    class H(BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def do_POST(self):
            body = json.loads(self.rfile.read(int(self.headers["Content-Length"])))
            seen.append(body)
            status, msg = script[min(len(seen) - 1, len(script) - 1)]
            data = json.dumps({"model": "fake/m", "choices": [{"message": msg, "finish_reason": "stop"}],
                               "usage": {"prompt_tokens": 500, "completion_tokens": 50}} if status == 200 else {"error": "x"}).encode()
            self.send_response(status)
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)

    server = HTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    return server, seen


def run_cli(tmp_path, server, *extra):
    run_dir = str(tmp_path / "runs" / "w007")
    env = {k: v for k, v in os.environ.items() if "proxy" not in k.lower()}
    env["HEADROOM_API_KEY"] = KEY
    p = subprocess.run([sys.executable, "-m", "headroom.solve", "--task", TASK, "--run-dir", run_dir,
                        "--base-url", "http://127.0.0.1:%d/v1" % server.server_address[1], "--model", "fake/m",
                        "--cpu", "3", "--tokens", "50000", *extra],
                       cwd=REPO, env=env, capture_output=True, text=True, timeout=120)
    server.shutdown()
    return p, run_dir


def all_text(root):
    out = []
    for d, _, files in os.walk(root):
        for f in files:
            try:
                out.append(open(os.path.join(d, f), errors="replace").read())
            except OSError:
                pass
    return "\n".join(out)


def test_end_to_end_run(tmp_path):
    server, seen = provider([
        (200, tool("bash", command="env; cat /proc/1/environ | tr '\\0' '\\n'; ls -la /work")),
        (200, tool("write_file", path="solution.txt", content=ROWS)),
        (200, {"role": "assistant", "content": "999999\ndone"}),
    ])
    p, run_dir = run_cli(tmp_path, server, "--arm", "N")
    assert p.returncode == 0, p.stderr
    result = json.load(open(os.path.join(run_dir, "result.json")))
    assert result == json.loads(p.stdout)
    assert result["status"] == "finished" and result["valid"] and result["turns"] == 3
    assert result["score"] not in (None, "999999", "560") and int(result["score"]) > 560
    assert result["best_score"] == result["score"]
    assert result["billed_tokens"] == 1650 and result["tokens_used"] == 650 and result["served_models"] == ["fake/m"]
    assert sorted(os.listdir(run_dir)) == ["best_solution.txt", "ledger.jsonl", "result.json", "staging", "transcript.jsonl", "work"]
    # the nudge reached the model; the key and the arm label reached nobody
    assert "restricted family" in seen[0]["messages"][1]["content"]
    everything = all_text(run_dir) + json.dumps(seen) + p.stdout + p.stderr
    assert KEY not in everything
    assert '"arm"' not in everything and "--arm" not in everything
    assert "HEADROOM_API_KEY" not in json.dumps(seen)


def test_skill_arm_puts_the_text_in_method_md_only(tmp_path):
    skill = tmp_path / "SKILL.md"
    skill.write_text("UNIQUE-SKILL-BODY")
    server, seen = provider([(200, tool("bash", command="cat method.md")), (200, {"role": "assistant", "content": "x"})])
    p, run_dir = run_cli(tmp_path, server, "--skill", str(skill))
    assert p.returncode == 0, p.stderr
    assert "UNIQUE-SKILL-BODY" not in seen[0]["messages"][1]["content"]
    assert "/work/method.md" in seen[0]["messages"][1]["content"]
    assert "UNIQUE-SKILL-BODY" in seen[1]["messages"][-1]["content"]
    assert str(skill) not in all_text(run_dir)


def test_service_failure_is_void_not_a_score(tmp_path):
    server, seen = provider([(401, None)])
    p, run_dir = run_cli(tmp_path, server)
    assert p.returncode == 2
    result = json.load(open(os.path.join(run_dir, "result.json")))
    assert result["status"] == "void" and "score" not in result
    assert KEY not in all_text(run_dir) + p.stdout + p.stderr


def test_missing_key_refuses_before_creating_anything(tmp_path):
    run_dir = str(tmp_path / "w1")
    env = {k: v for k, v in os.environ.items() if k != "HEADROOM_API_KEY"}
    p = subprocess.run([sys.executable, "-m", "headroom.solve", "--task", TASK, "--run-dir", run_dir,
                        "--base-url", "http://127.0.0.1:1/v1", "--model", "m"], cwd=REPO, env=env, capture_output=True, text=True)
    assert p.returncode == 2 and not os.path.exists(run_dir)


def test_existing_run_directory_is_never_reused(tmp_path):
    server, _ = provider([(200, {"role": "assistant", "content": "x"})])
    os.makedirs(tmp_path / "runs" / "w007")
    p, run_dir = run_cli(tmp_path, server)
    assert p.returncode != 0 and "FileExistsError" in p.stderr
