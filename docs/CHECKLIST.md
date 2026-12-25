# Checklist

What to do next, then what is done. The design is in [PLAN.md](PLAN.md), the decisions in [DECISIONS.md](DECISIONS.md).

Legend: `[ ]` to do · `[x]` done · **Gate** = run the tests, summarize what changed, then stop and wait for the developer

This file has the phases. The checklist of every sequence, by family and in batches of 100, is in [families/README.md](families/README.md).

---

## To do

### Phase 7: Linear recurrences

The first full family, and the test of the whole approach.

- [ ] Confirm decision D11, the label
- [ ] The import reads the `signature` lines and packs those that fit the published terms, with the `n` they hold from
- [ ] An algorithm that reaches large `n` without computing every term before it
- [ ] **Batch 1 only.** Record the time it took, the size of the table, and how many of the 100 failed

**Gate.** Look at those numbers before doing more.

- [ ] Batches 2 to 372
- [ ] Times in the ledger, for short and long recurrences

**Gate.** Review the size of the new data before committing it.

### Phase 8: Core sequences and building blocks

- [ ] The 164 `core` sequences that aren't native yet, where a practical algorithm exists. List the others with the reason
- [ ] Sequences that many others build on, such as A010051 (is n prime), A006530 (greatest prime factor), A003415 (arithmetic derivative) and A032742 (largest proper divisor)

**Gate**

### Phase 9: The other families

For each family: write the function, do **one batch**, stop at a gate, then do the rest. Families that work from a table alone come first, because they cover the most for the least work.

- [ ] Power series
- [ ] Multiplicative functions
- [ ] Digits of constants, then continued fractions
- [ ] Formulas, then other recurrences
- [ ] Divisors and factors, then digit functions
- [ ] Primes with a property, then numbers with a property
- [ ] Transforms of other sequences, once most of the sequences they need are native
- [ ] Triangles and arrays
- [ ] Partitions, then walks and lattices, then grids and tilings
- [ ] Permutations and words, then graphs, trees and other counts
- [ ] Least and largest, iterations, greedy, cellular automata
- [ ] Unsorted: move each one to a family

**Gate** after the first batch of each family, and after each family.

### Phase 10: Polish and launch

It doesn't depend on phases 6 to 9, so it can move up (decision D12).

- [ ] About screen with credits, licenses, snapshot date and what the labels mean
- [ ] Works offline for sequences already opened
- [ ] Accessibility check, and tests in Chromium, WebKit and Firefox
- [ ] README with a screenshot, and a code license
- [ ] GitHub Actions workflow that builds and deploys to Pages

**Gate.** The developer makes the repo public and turns on Pages. Before that, check the whole history for anything that shouldn't be public.

### Later

- Published terms for sequences that have no algorithm yet
- Identify a sequence from its first terms

---

## Done

### Phase 1: Numbers and engine

- [x] CMake project with a native build, a sanitizer build and CTest, and a GitHub Actions run
- [x] `AGENTS.md` with the commands, layout and rules from PLAN.md; `CLAUDE.md` containing `@AGENTS.md`
- [x] `BigInt` copied in with its source commit noted, then extended as in PLAN.md, section 3
- [x] `Num`, limits, the engine with its trust labels, and `seqcalc`
- [x] Tests: `BigInt` checked against Python integers on random inputs, 64-bit boundaries, limits, and every failure reason

### Phase 2: Names and terms

- [x] `import_oeis.py` reads a local clone of `oeis/oeisdata`, the official export, and records the commit
- [x] Two runs on the same input give identical files
- [x] `pack_site.py` packs the names and terms of the native sequences for the page

### Phase 3: Checks

- [x] `check_native` checks every native sequence against its published terms on all cores, or a single batch
- [x] It measures how far each one gets in 100 ms, for the ledger

### Phase 4: Web page

- [x] Emscripten build with the exported functions, checked with the same tests as the native build
- [x] Worker, limits, Cancel, on-demand data loading
- [x] Main screen, name search, ranges, big-number display, share links
- [x] Trust labels and all error messages
- [x] Browser tests: a normal calculation, a cancel, a limit, a sequence that isn't available, an `n` below the offset

### Phase 5: Native library

- [x] Registry and the first 19 sequences in PLAN.md, section 5
- [x] Tests from PLAN.md, section 5 for each

### Phase 6: Make room for thousands

- [x] Families defined, and every sequence in one, with a checklist made by `scripts/families.py`
- [x] A registry entry can be one function with parameters from a table. Tried with 25 sums of powers of divisors
- [x] Fast lookup: `find_native` searches a sorted list
- [x] The page says how many sequences it can compute
