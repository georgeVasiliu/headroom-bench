"""Copy an experiment phase into the repository, without compiled binaries
or files over 300 kB (listed in OMITTED_FILES.txt).

    python3 analysis/export.py ROOT PHASE DEST

DEST gets runs/, hidden/ (spec, arm map, attempt log) and results.csv.
Transcripts are gzipped. Copying DEST/runs and DEST/hidden back under ROOT
is enough to resume.
"""
import csv
import gzip
import os
import shutil
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
from headroom import experiment  # noqa: E402

MAX_BYTES = 300_000


def main(root, phase, dest):
    omitted = []
    for kind in ("runs", "hidden"):
        src = os.path.join(root, kind, phase)
        for d, _, files in os.walk(src):
            for f in files:
                p = os.path.join(d, f)
                rel = os.path.join(kind, os.path.relpath(p, src))
                if os.path.islink(p) or not os.path.isfile(p):
                    omitted.append(rel + " (not a regular file)")
                    continue
                size = os.path.getsize(p)
                with open(p, "rb") as fh:
                    binary = fh.read(4) == b"\x7fELF" or f.endswith((".o", ".so", ".pyc"))
                if binary or (size > MAX_BYTES and f != "transcript.jsonl"):
                    omitted.append("%s (%s, %d bytes)" % (rel, "binary" if binary else "large", size))
                    continue
                q = os.path.join(dest, rel)
                os.makedirs(os.path.dirname(q), exist_ok=True)
                if f == "transcript.jsonl":          # the bulk of the data; gunzip to read or resume
                    with open(p, "rb") as fh, open(q + ".gz", "wb") as raw, \
                            gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as gz:
                        shutil.copyfileobj(fh, gz)
                else:
                    shutil.copyfile(p, q)
    with open(os.path.join(dest, "OMITTED_FILES.txt"), "w") as f:
        f.write("\n".join(sorted(omitted)) + "\n")
    rows = experiment.collect(root, phase)
    with open(os.path.join(dest, "results.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    done = sum(r["status"] not in ("pending", "void") for r in rows)
    print("exported %d of %d runs done, %d files omitted" % (done, len(rows), len(omitted)))


if __name__ == "__main__":
    main(*sys.argv[1:4])
