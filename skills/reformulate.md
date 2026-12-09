---
name: reformulate-first
description: For hard technical or research problems, change how the problem is represented before solving it, so that most bad candidates are excluded by the representation itself.
---

# Reformulate first

The way a problem is first stated is rarely the form in which it is easiest. Before solving, look for a representation in which most poor candidates cannot even be written down.

## Before solving (keep it short: notes, not essays)

1. **Three representations.** Write the problem in three different ways. Vary what is being chosen (the variables), what a solution "is" (a list of parts, a rule that generates the parts, a transformation of a known object), and what is optimized (the stated objective, or a proxy that implies it). For each, note what becomes easy, what becomes hard, and roughly how large the space of candidates is.
2. **A smaller relative.** Solve a much smaller or relaxed version exactly or near-exactly, and look at what its best solutions have in common: symmetry, repetition, a generating rule, a boundary effect.
3. **Choose.** Pick the representation with the smallest space that still plausibly contains excellent solutions. Structure you saw in the smaller relative is a reason to restrict; say what you are assuming by restricting.

## While solving

- Work in the chosen representation.
- If results plateau, switch representation before tuning further; tuning within a poor representation is the usual way to waste a budget.
- Keep the best valid solution saved at all times. A restricted representation can always be relaxed at the end to polish.
