# Replication

Three levels. Each is independent; run all commands from the repository root.

| Level | Checks | Needs | Cost |
|---|---|---|---|
| 1. Re-analyse | Our numbers follow from our data | Python 3.12+ | free, seconds |
| 2. Test the harness | Budgets, isolation and scoring hold | Linux, root | free, minutes |
| 3. Re-run | The result itself | Linux, root, API key | about $12, about 16 hours |

## 1. Re-analyse the published data

```
python3 analysis/confirm.py experiments/process-skills/data/results.csv
```

Prints the table in `experiments/process-skills/README.md`. To re-score any saved solution yourself:

```
python3 -I tasks/apdisc/verify.py experiments/process-skills/data/runs/w137/best_solution.txt
```

Which run was which arm: `experiments/process-skills/data/hidden/map.json`.

## 2. Test the harness

Needs Linux (x86-64 or arm64), root, cgroups v1 or v2, Python 3.12+, `pytest`.

```
sudo env "PATH=$PATH" python3 -m pytest
sudo env "PATH=$PATH" python3 tests/mutation_check.py     # optional, slow: 71 weakened harnesses, each must fail the suite
```

## 3. Re-run the experiment

### API key

1. Create an account at [openrouter.ai](https://openrouter.ai), add credit, create a key.
2. Set a credit limit on the key (we used $30 for the whole project).
3. Export it in your shell. Never write it into a file in this repository.

```
export HEADROOM_API_KEY=sk-or-...
```

Any OpenAI-compatible provider works: change `model.base_url` and `model.model` in the spec. That is then a different experiment, not a replication.

### Run

`ROOT` is any empty directory **outside** the repository.

```
ROOT=/var/tmp/hb
python3 -m headroom.experiment plan experiments/process-skills/spec.json $ROOT
sudo env "PATH=$PATH" HEADROOM_API_KEY=$HEADROOM_API_KEY \
    python3 -m headroom.experiment run confirm-dsflash $ROOT --jobs 8
python3 -m headroom.experiment collect confirm-dsflash $ROOT > results.csv
python3 analysis/confirm.py results.csv
```

- `run` can be stopped and restarted; it continues where it left off. `--limit N` runs N runs and stops.
- Do not look at scores by arm before all runs are done. The plan allows one analysis.
- To publish your runs: `python3 analysis/export.py $ROOT confirm-dsflash DEST`.

### Check you ran the same thing

```
sha256sum skills/*.md headroom/prompts.py experiments/process-skills/spec.json analysis/confirm.py tasks/reference.json | cut -c1-16,65-
```

Compare with "Frozen files" in `experiments/process-skills/PREREG.md`. If the harness has changed since, check out tag `process-skills-v1`.

## What will not match exactly

Expect the same conclusion, not the same numbers.

- **The model is not deterministic**, and the provider may change or retire it. The spec pins the model version, 8-bit hosts and DeepInfra first; that is all a client can pin.
- **CPU-seconds depend on the machine.** Ours: 4 cores, Ubuntu 24.04, Python 3.13, gcc 13.3. A faster machine gets more work per budget.
- **The agent can use whatever is installed in the host's `/usr`** (read-only). A host without a C compiler is a different experiment.
- **Run names and order** are fixed by the seed; scores are not.

A replication agrees with ours if no arm beats plain under the registered test. A replication on another model or task set is new evidence, and should get its own folder under `experiments/`.
