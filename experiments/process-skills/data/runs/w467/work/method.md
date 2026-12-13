---
name: kill-loop
description: An iterative loop for hard technical or research problems with a way to test ideas. Every test is aimed at killing a stated belief, and every kill rewrites what you do next.
---

# Kill loop

Work in a loop where each round tries to eliminate a belief, and each elimination changes the plan.

## Ledger

Keep `ledger.md` with a short list of beliefs: falsifiable sentences about what good solutions to this problem look like, or about what limits the current approach. Each has a status: `open`, `supported` or `killed`, and one line of evidence once tested. Start with 3 to 6 beliefs, including the ones your first approach silently assumes.

## One round

1. **Pick** the open belief whose falsity would change your approach the most.
2. **Design** the cheapest test that could kill it. Write the result that would kill it before you run anything.
3. **Run** the test.
4. **Update the ledger.** Mark the belief killed or supported, with the evidence.
5. **Rewrite the plan.**
   - A kill must change what you do next. If it changes nothing, the belief was not load-bearing: pick a better one.
   - Anything surprising in the output becomes a new open belief.
   - If the belief was supported, exploit it harder before testing the next.

## Budget

- Run the first test of your most load-bearing belief before a third of your budget is gone.
- Keep the best valid solution saved at all times, so rounds that fail cost nothing.
- Stop looping when the remaining budget only covers one more improvement pass; spend it exploiting what survived.
