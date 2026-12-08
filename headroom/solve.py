"""Run one solver on one task.

    sudo env "PATH=$PATH" HEADROOM_API_KEY=... python3 -m headroom.solve \\
        --task v1/bench/tasks/tricover --run-dir runs/w001 \\
        --base-url https://openrouter.ai/api/v1 --model VENDOR/MODEL

Writes result.json, transcript.jsonl and ledger.jsonl next to the work
directory. The arm is not written anywhere in the run directory.
Exit status: 0 for a completed run, 2 for a void one (service or sandbox
failure), which is not a result.
"""
import argparse
import json
import os
import sys

from . import prompts
from .agent import Solver
from .models import InfraError, OpenAIChat
from .runenv import RunEnv
from .sandbox import Sandbox, SandboxError


def main(argv=None):
    ap = argparse.ArgumentParser(prog="headroom.solve", description=__doc__.split("\n")[0])
    ap.add_argument("--task", required=True, help="directory with problem.md, verify.py, baseline.txt")
    ap.add_argument("--run-dir", required=True, help="new directory for this run; give it a neutral name")
    ap.add_argument("--base-url", required=True)
    ap.add_argument("--model", required=True)
    arm = ap.add_mutually_exclusive_group()
    arm.add_argument("--arm", choices=["P", "B", "N"], default="P")
    arm.add_argument("--skill", help="file whose text the solver gets as /work/method.md")
    ap.add_argument("--cpu", type=float, default=240.0, help="CPU-second budget")
    ap.add_argument("--tokens", type=int, default=400000, help="token budget: each token counted once (written, or read for the first time)")
    ap.add_argument("--max-turns", type=int, default=80)
    ap.add_argument("--per-call-max-tokens", type=int, default=32000)
    ap.add_argument("--billed-cap", type=int, help="cost backstop on total billed tokens (default: none)")
    ap.add_argument("--mem-gb", type=float, default=2.0)
    ap.add_argument("--temperature", type=float)
    ap.add_argument("--seed", type=int)
    ap.add_argument("--key-env", default="HEADROOM_API_KEY", help="environment variable holding the API key")
    a = ap.parse_args(argv)

    key = os.environ.get(a.key_env)
    if not key:
        ap.error("set %s to the API key" % a.key_env)
    mem = int(a.mem_gb * (1 << 30))
    skill = open(a.skill).read() if a.skill else None
    prompt, files = prompts.build(a.cpu, a.tokens, mem, a.arm, skill)
    env = RunEnv.create(a.run_dir, a.task, a.cpu, extra_files=files, sandbox=Sandbox(mem_bytes=mem))
    model = OpenAIChat(a.base_url, a.model, key, temperature=a.temperature, seed=a.seed)
    try:
        result = Solver(env, model, a.tokens, a.max_turns, a.per_call_max_tokens, a.billed_cap).run(prompt)
        code = 0
    except (InfraError, SandboxError) as e:
        result = {"status": "void", "error": "%s: %s" % (type(e).__name__, e)}
        code = 2
    with open(os.path.join(env.run_dir, "result.json"), "w") as f:
        json.dump(result, f, indent=1)
    json.dump(result, sys.stdout, indent=1)
    print()
    return code


if __name__ == "__main__":
    sys.exit(main())
