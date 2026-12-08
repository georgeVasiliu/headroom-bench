# headroom-bench

Does a written "skill" make an AI coding agent find better solutions than the same agent with no instructions, or with one sentence of advice?

**Status: no result yet.** The first attempt (`v1/`) was stopped after 12 of 72 pre-registered runs and supports no claim either way. This repository holds that attempt as a frozen record and is where a second, properly powered attempt is being built.

## What v1 showed

- Most tasks had no headroom: on 7 of 12, every arm reached the same score.
- A one-sentence nudge matched or beat every skill in the two blocks where it ran, at one run per cell.
- The pre-registered test was never computed.

Details, the full list of known flaws, and rerun instructions are in [`v1/README.md`](v1/README.md).

## Check the v1 scores

Needs only Python 3 (standard library):

```
python3 v1/bench/harness/rescore.py | diff - v1/results/all_runs.csv
```

No output means every recorded score was reproduced from the saved solutions. CI runs this on every push.

## What is not in this repository

`v1/README.md` describes the original archive. Three parts of it are not published here:

- `transcripts/` (sub-agent logs, 26 MB)
- `phase1/` (Phase 1 packets)
- 31 compiled binaries left in run folders, listed in `v1/OMITTED_BINARIES.txt`

## v2 progress

| Step | State |
|---|---|
| Enforced sandbox with a CPU budget and tamper-proof scoring | built and tested, see [`docs/sandbox.md`](docs/sandbox.md) |
| Agent loop with a token budget and a clean context | built, see [`docs/solver.md`](docs/solver.md); first live pilot in [`pilots/`](pilots/2026-12-08-open-models/README.md) |
| Task pool screened for headroom | not started |
| Power analysis and pre-registration with a sequential stopping rule | not started |
| Confirmatory runs, with the one-sentence nudge as a primary arm | not started |

The harness is in `headroom/` (Python standard library only). Its tests need root on Linux:

```
sudo env "PATH=$PATH" python3 -m pytest
```
