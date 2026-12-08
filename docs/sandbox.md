# The v2 sandbox

v1 told solvers the rules in the prompt and audited the logs afterwards. v2 enforces them. A solver can do three things: run a shell command, which is charged to its CPU budget, and write or score a file, which are free.

## What is enforced

| Rule | How |
|---|---|
| No network | New network namespace with no interfaces up. Host loopback and host unix sockets are unreachable. |
| Nothing outside the work directory | New mount namespace, `pivot_root` into a fresh root: read-only `/usr` and friends, the work directory at `/work`, private `/tmp`, private `/proc`. The host root is unmounted. |
| No host context | Fixed environment (no inherited variables), new PID namespace (host processes are invisible), configuration passed through a pipe and not on the command line. |
| No privileges | Runs as an unprivileged user with no capabilities and `no_new_privs`. |
| CPU budget | A cgroup counts every thread of every descendant. The command is killed when the run's remaining budget is spent. |
| Nothing survives a command | The command runs under PID 1 of its own PID namespace. When it returns, the kernel kills everything left. |
| Memory, processes, disk | Memory and process-count limits through cgroups where the machine has those controllers; per-process limits otherwise. Capped `/tmp` and file size. |
| Honest scoring | `score` runs the task's own verifier, not the copy in the work directory, in a second sandbox with the work directory read-only and Python in isolated mode. |
| Safe file writes | `write_file` runs inside the sandbox as the solver, so a symlink in the work directory cannot redirect a write onto the host. |
| Budget survives crashes | The ledger sits outside the work directory and is written before each command. A command with no recorded end is charged its full limit. |

## What is not enforced

- **Kernel exploits.** The threat is an agent that takes shortcuts, not one that attacks the kernel. Unprivileged user namespaces are still available inside the sandbox.
- **The host path of the work directory** is visible in `/proc/self/mountinfo`. Run directories must therefore have neutral names; the arm must never appear in a path.
- **CPU model and contention.** The budget is CPU time, so a slower or busier machine gives the same budget less work.

## Requirements

Linux, root, Python 3.12 or later, cgroups (v1 `cpuacct` or v2). x86-64 or arm64. The sandbox refuses to run without a cgroup CPU meter.

## Tests

```
sudo env "PATH=$PATH" python3 -m pytest
```

The tests are attacks: each one tries to break a rule above and passes when it fails to. They refuse to run without root, because a skipped sandbox test proves nothing. `tests/mutation_check.py` weakens the harness in 44 ways, one at a time, and checks that the suite notices each.
