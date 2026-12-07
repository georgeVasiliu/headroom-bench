#!/usr/bin/env python3
"""Re-score every run with the master verifiers. Run from the archive root:
   python3 bench/harness/rescore.py > results/all_runs.csv"""
import json, subprocess, os
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
batches = json.load(open(os.path.join(ROOT, 'hidden', 'batches_conf.json')))
status_conf = {w: 'complete' for w in batches[0]} | {w: 'cancelled_mid_run' for w in batches[1]}
print('phase,run,task,arm,rep,status,score,valid,cpu_seconds_charged,runner_invocations')
for phase in ('dry', 'screen', 'conf'):
    m = json.load(open(os.path.join(ROOT, 'hidden', 'map_%s.json' % phase)))
    for w in sorted(m):
        v = m[w]; wd = os.path.join(ROOT, 'bench', 'runs', phase, w)
        st = status_conf.get(w, 'not_started') if phase == 'conf' else 'complete'
        out = subprocess.run(['python3', os.path.join(ROOT, 'bench', 'tasks', v['task'], 'verify.py'),
                              os.path.join(wd, 'solution.txt')], capture_output=True, text=True).stdout.strip()
        lp = os.path.join(wd, '.cpu_ledger.json')
        led = json.load(open(lp)) if os.path.exists(lp) else {'used': 0, 'runs': []}
        print(','.join(map(str, [phase, w, v['task'], v['arm'], v['rep'], st,
              out.replace('SCORE ', '') if out.startswith('SCORE') else '', int(out.startswith('SCORE')),
              round(led['used'], 1), len(led['runs'])])))
