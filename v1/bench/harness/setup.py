#!/usr/bin/env python3
"""setup.py <phase> <reps> <seed> <task...> : create blinded workdirs and prompts."""
import sys, os, shutil, random, json
B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
phase, reps, seed, tasks = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4:]
ALL = {'P': None, 'B': None, 'N': None, 'S1': 'disposition', 'S2': 'kill-loop', 'S3': 'reformulate'}
ARMS = {a: ALL[a] for a in os.environ.get('ARMS', 'P,B,N,S1,S2,S3').split(',')}
BASE = """You are solving one open mathematical construction problem. Your working directory is {wd} .

Read {wd}/problem.md . Your goal is the highest verified score you can reach within the compute budget.

Rules (strict; runs that break them are discarded):
- {wd}/solution.txt already holds a valid weak solution. Overwrite it whenever you have a better valid one. Only the final content of solution.txt counts.
- Scoring is free and unlimited: `python3 {wd}/verify.py {wd}/solution.txt` (or any candidate file).
- ALL other computation must go through the budgeted runner: `python3 {run} {wd} <script.py> [args]`. Write scripts into the working directory with the Write tool. The runner allows 240 CPU-seconds in total across all your runs, prints what remains after each run, kills a script at the limit, and then refuses further runs. Each run is limited to 2 GB of memory and only one run may be active at a time (a long run may be moved to the background by the shell; wait for it). Do not run python or any other compute in any other way (no `python3 -c`, no heredoc scripts, no background jobs). Have scripts save improved solutions to disk as they go, since a killed script loses its memory.
- No web access. Do not read or write anything outside the working directory, and do not edit verify.py, problem.md or the runner's ledger.
- At most about 40 tool calls in total. Stop when the compute budget is spent or you judge further gain unlikely.
{extra}
Final reply: the verified score of solution.txt on the first line, then at most 5 lines on what you did and what mattered most."""
EXTRA = {
 'P': "",
 'B': "\nMethod: before writing any code, brainstorm. Write 10 different approaches to this problem in {wd}/brainstorm.md, pick the most promising one, and pursue it.\n",
 'N': "\nMethod: before committing to an approach, ask what restricted family of solutions you could search exhaustively or near-exhaustively.\n",
 'S': "\nMethod: before anything else, read {wd}/method.md and work according to it throughout.\n",
}
rng = random.Random(seed)
cells = [(t, a, r) for t in tasks for r in range(reps) for a in ARMS]
ids = list(range(1, len(cells) + 1)); rng.shuffle(ids)
root = os.path.join(B, 'runs', phase); os.makedirs(root)
mp = {}
for (t, a, r), i in zip(cells, ids):
    wd = os.path.join(root, 'w%03d' % i); os.makedirs(wd)
    for f in ('problem.md', 'verify.py'):
        shutil.copy(os.path.join(B, 'tasks', t, f), wd)
    shutil.copy(os.path.join(B, 'tasks', t, 'baseline.txt'), os.path.join(wd, 'solution.txt'))
    if ARMS[a]:
        shutil.copy(os.path.join(B, 'skills', ARMS[a], 'SKILL.md'), os.path.join(wd, 'method.md'))
    extra = EXTRA['S' if ARMS[a] else a].format(wd=wd)
    mp['w%03d' % i] = dict(task=t, arm=a, rep=r, wd=wd,
        prompt=BASE.format(wd=wd, run=os.path.join(B, 'harness', 'run.py'), extra=extra))
for k, v in mp.items(): open(os.path.join(v['wd'], 'TASK.md'), 'w').write(v['prompt'])
vault = os.path.join(os.path.dirname(B), 'hidden'); os.makedirs(vault, exist_ok=True)
json.dump(mp, open(os.path.join(vault, 'map_%s.json' % phase), 'w'), indent=1)
print(len(mp), 'workdirs in', root)
