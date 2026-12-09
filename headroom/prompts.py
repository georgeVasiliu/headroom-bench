"""The task prompt. One common text for every arm; an arm adds at most one
paragraph and one file. Paths are the sandbox's, never the host's."""

BASE = """You are solving one open mathematical construction problem. Your working directory is /work.

Read /work/problem.md. Your goal is the highest verified score you can reach within the budgets below.

How this works:
- /work/solution.txt already holds a valid weak solution. Overwrite it whenever you have a better valid one. After each of your turns the official verifier scores /work/solution.txt (it must be a regular file); your result is the best valid score it has had at any of those moments, whatever you report. A later worse file cannot lower it.
- Tools: `bash` runs a shell command in /work (python3 and gcc are available, there is no network). `write_file` writes a file under /work without using CPU budget. `score` scores a file under /work with the official verifier. /work/verify.py is a copy of that verifier which you may read and run.
- CPU budget: {cpu_s:.0f} CPU-seconds in total over all `bash` commands, summed over every process and thread they start. A command is killed when the budget runs out, and later `bash` commands are refused. `write_file` and `score` are free and keep working.
- Nothing survives a `bash` command: anything left running is killed when it returns. Have long computations save improved solutions to disk as they go.
- Token budget: {tokens} tokens in total. It counts everything you write, reasoning included, and everything you read for the first time (this text, then each tool result). The run ends when it is spent, so keep solution.txt current.
- Each `bash` command may use at most {mem_gb:.0f} GB of memory.
- Every tool result ends with a line showing how much of both budgets is used.
{extra}
When you are done, reply without a tool call: the score of solution.txt on the first line, then at most 5 lines on what you did and what mattered most."""

# One paragraph per arm: plain, brainstorm, nudge, skill.
EXTRA = {
    "P": "",
    "B": "\nMethod: before writing any code, brainstorm. Write 10 different approaches to this problem in /work/brainstorm.md, pick the most promising one, and pursue it.\n",
    "N": "\nMethod: before committing to an approach, ask what restricted family of solutions you could search exhaustively or near-exhaustively.\n",
    "SKILL": "\nMethod: before anything else, read /work/method.md and work according to it throughout.\n",
}


def build(cpu_s, tokens, mem_bytes, arm="P", skill_text=None):
    """Return (prompt, extra_files) for an arm. A skill arm passes the
    skill's text, which the solver sees as /work/method.md."""
    if skill_text is not None:
        extra, files = EXTRA["SKILL"], {"method.md": skill_text}
    else:
        extra, files = EXTRA[arm], {}
    return BASE.format(cpu_s=cpu_s, tokens=tokens, mem_gb=mem_bytes / (1 << 30), extra=extra), files
