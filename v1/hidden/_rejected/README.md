# Rejected candidates (task folders moved here, not in bench/tasks)
- sqpack (sqpack_task/, scripts in sqpack/): pack squares of distinct sides <= 22 into 45x45, score = area.
  Skyline/valley decoder + SA over the order reaches 2000/2025 three times (two decoders, 40-240 s); branch-and-bound
  with restarts 1987; no waste < 25 found. At 80x80 two seeds gave 6368 and 6365 of 6400. Saturates like lpack.
- patcount (patcount_task/, scripts in patcount/): permutation of length n containing most distinct k-patterns.
  (18,7): descent 4210, SA 4269/4293, incremental-move SA 4253 - all within noise, structured families
  (a*i mod 19: 3840) worse. (22,8): SA 33015, seeded+tuned SA 33269 of 40320. Fine-grained but no method separation.
