"""Append-only CPU budget ledger for one run. Lives outside the solver's
work directory. A command is recorded before it starts; if the harness dies
before recording how it ended, the command is charged its full limit."""
import json
import os
import time


class Ledger:
    def __init__(self, path, budget_s):
        self.path = path
        self.budget_s = float(budget_s)
        self._next = 0
        self._used = 0.0
        open_limits = {}
        if os.path.exists(path):
            with open(path) as f:
                for line in f:
                    if not line.strip():
                        continue
                    e = json.loads(line)
                    self._next = max(self._next, e["id"] + 1)
                    if e["ev"] == "begin":
                        open_limits[e["id"]] = e["limit_s"]
                    elif e["ev"] == "end":
                        if e["id"] not in open_limits:
                            raise ValueError("ledger %s: end without begin (id %s)" % (path, e["id"]))
                        del open_limits[e["id"]]
                        self._used += e["cpu_s"]
        for i, limit in sorted(open_limits.items()):
            self._append({"ev": "end", "id": i, "cpu_s": limit, "note": "harness died; charged the full limit"})
            self._used += limit

    def _append(self, entry):
        entry["t"] = time.time()
        with open(self.path, "a") as f:
            f.write(json.dumps(entry) + "\n")
            f.flush()
            os.fsync(f.fileno())

    @property
    def used_s(self):
        return self._used

    @property
    def remaining_s(self):
        return max(0.0, self.budget_s - self._used)

    def begin(self, limit_s, what):
        i = self._next
        self._next += 1
        self._append({"ev": "begin", "id": i, "limit_s": limit_s, "what": what})
        return i

    def end(self, i, cpu_s, **meta):
        self._append({"ev": "end", "id": i, "cpu_s": cpu_s, **meta})
        self._used += cpu_s
