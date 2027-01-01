# Checklist

What is left to do, in order. The next step is the first `[ ]`. What is finished is in
[CHECKLIST_DONE.md](CHECKLIST_DONE.md). The design is in [PLAN.md](PLAN.md), the decisions in [DECISIONS.md](DECISIONS.md).

Legend: `[ ]` to do · **Gate** = run the tests, summarize what changed, then stop and wait for the developer

A sequence or batch is only done when every term matches the OEIS (D18).

P7 is phase 7, P7.4 is its fourth step, and P9.11.1 is the first subtask of P9.11. IDs never change, so new steps go at the end of a phase and new subtasks at the end of a step. Look in both files for the last number.

An item is one short line. Measurements and details go to [NOTES.md](../NOTES.md) or `notes/`. The checklist of every sequence, by family and in batches of 100, is in [families/README.md](families/README.md).

## Effort levels and pull request sizing

From P9.5 onward, every open subtask is scoped to **one pull request** and has **one effort level** (D34). A larger step can span several pull requests by listing its subtasks underneath. After batch 1 of a family, prefer **whole-family table/pattern passes** (one PR per major pattern class or engine extension, as in `SR`, `CD`, `FM`, `RC`, and `CA`), then **multi-batch PRs** (3–5 batches, ~300–500 sequences, or one shared algorithm across batches) for hand-coded work, stopping at a D30-style cutoff once diminishing-return one-offs remain. The subtasks of P9 give the size of a group in brackets, such as (3,500).

- **A finished item** moves to [CHECKLIST_DONE.md](CHECKLIST_DONE.md), in the same pull request: tick it, and put the
  number of the pull request where the effort level was, such as `(#37, #40)`, once that pull request is open (D36).
- **These sizes are estimates.** They count the names of the sequences that weren't native on 2026-12-30, and leave out what was merged since the last full check. One pass makes only some of a group native.
- **"Cutoff"** ends a family: write the largest groups that are left and share an algorithm, up to about 500 sequences.
  Move the rest to `UN` or mark it `hard`, as in D30. If a larger group with one algorithm is left, give it a subtask of
  its own at the end of the step instead.

Pick the matching tier from this table (update models here when newer ones replace them):

| Level | Effort | When to use | OpenAI | Anthropic | Google |
|---|---|---|---|---|---|
| **Light** | Low | Routine scripts (`finish.py`, `full_check.py`, timing the ledger), `UN` moves, simple doc or config edits | GPT-6 Luna | Claude Haiku 5.5 | Gemini Helium (low) |
| **Standard** | Medium | Whole-family table/pattern passes and multi-batch hand-coded passes on an existing engine, parser/rule extensions, porting existing code, direct-calculation tests | GPT-6.2 Sol | Claude Opus 5.6 (medium) | Gemini Neon (medium) |
| **Deep** | High | Batch 1 and engine design for a new family, new math algorithms (`P9.16`, `P9.17`), `BigInt`/SIMD/performance work | GPT-6.3 Astra | Claude Opus 5.6 (high) | Gemini Neon (high) |

P1 to P8 are finished.

## P9: The other families

For each family: write the function, do **one batch**, stop at a gate, then do the rest. Families that work from a table alone come first, because they cover the most for the least work.

- [ ] **P9.5** Divisors and factors (FF), then digit functions (DF)
  - [ ] **P9.5.9** `DF`: counts of digits and of patterns in the expansion of n in a base (4,700) — **Standard**
  - [ ] **P9.5.10** `DF`: digit functions of the terms of other sequences (4,100) — **Standard**
  - [ ] **P9.5.11** `DF`: concatenations, and numbers made of given digits (2,700) — **Standard**
  - [ ] **P9.5.12** `DF`: lexicographically earliest sequences and permutations about digits, and p-adic digits (900) — **Standard**
  - [ ] **P9.5.13** `DF`: cutoff — **Standard**
  - [ ] **P9.5.14** `FF`: a table for sums, counts and products over the divisors of n, also with a condition (3,500) — **Standard**
  - [ ] **P9.5.15** `FF`: lexicographically earliest sequences and others where each term depends on gcds or prime factors of the ones before (500) — **Standard**
- [ ] **P9.6** Primes with a property (PS), then numbers with a property (NS)
  - [ ] **P9.6.6** `PS`: forms that `primes.py` can't read yet, such as those with multifactorials (3,500 names have a form, with those of P9.6.2) — **Standard**
  - [ ] **P9.6.7** `PS`: primes with a condition on their digits, such as emirps and truncated primes (3,200) — **Standard**
  - [ ] **P9.6.8** `PS`: twin primes, gaps and neighbors, and primes p where another formula in p is prime too (2,800) — **Standard**
  - [ ] **P9.6.9** `PS`: orders and primitive roots, and how a polynomial or a number field splits modulo p (800) — **Deep**
  - [ ] **P9.6.10** `PS`: cutoff — **Standard**
  - [ ] **P9.6.11** `NS`: numbers k where one or more formulas in k are prime (5,500) — **Standard**
  - [ ] **P9.6.12** `NS`: conditions on the digits of k in a base, and palindromes (6,300) — **Standard**
  - [ ] **P9.6.13** `NS`: conditions on the digits of k^2, of other functions of k, or of a string in them (2,200) — **Standard**
  - [ ] **P9.6.14** `NS`: conditions with terms of another sequence (5,200) — **Standard**
  - [ ] **P9.6.15** `NS`: sums of squares, cubes and other powers, and quadratic forms (2,700) — **Standard**
  - [ ] **P9.6.16** `NS`: divisibility, such as k that divide 2^k + 1, and conditions with squares (2,100) — **Standard**
  - [ ] **P9.6.17** `NS`: Heinz numbers and prime indices of partitions (700) — **Standard**
  - [ ] **P9.6.18** `NS`: class numbers, periods of continued fractions and elliptic curves (650) — **Deep**
  - [ ] **P9.6.19** `NS`: cutoff — **Standard**
- [ ] **P9.7** Transforms of other sequences (TF), once most of the sequences they need are native
  - [ ] **P9.7.4** `TF`: names about positions, records, complements and runs that P9.7.2 couldn't read (5,400, with those of P9.7.2) — **Standard**
  - [ ] **P9.7.5** `TF`: Hermite, Euler, Bernoulli and Laguerre polynomials at a fraction, as numerators and denominators (2,800) — **Standard**
  - [ ] **P9.7.6** `TF`: formulas with terms of other sequences that P9.7.2 couldn't read (11,700, with those of P9.7.2), and terms of others at an n above 2^63 — **Standard**
  - [ ] **P9.7.7** `TF`: run `transforms.py` again after `FF`, `PS`, `NS` and `TR`, for those that wait for a sequence (10,805) — **Light**
  - [ ] **P9.7.8** `TF`: cutoff — **Standard**
  - [ ] **P9.7.9** `TF`: larger limits for triangles whose sums and columns have long b-files (up to 325) — **Standard**
- [ ] **P9.8** Triangles and arrays (TR)
  - [ ] **P9.8.6** Engine and whole-family pass for definitions with a helper recurrence, such as `b(n,i,k)` in Maple and Mathematica — **Deep**
  - [ ] **P9.8.7** Hand-coded: what is left of `TR-2` to `TR-6` — **Standard**
  - [ ] **P9.8.8** Hand-coded: the largest groups of entries that share one algorithm in the rest of `TR`, up to about 500 sequences (**Gate**: more groups as new subtasks, or the cutoff) — **Standard**
  - [ ] **P9.8.9** Cutoff for `TR`, as in D30: move what is left to `UN` or mark it `hard` — **Light**
- [ ] **P9.9** Partitions (PT), then walks and lattices (WL), then grids and tilings (GT)
  - [ ] **P9.9.6** `GT`: n X k arrays with a condition on neighboring elements (15,000) — **Standard**
  - [ ] **P9.9.8** `PT`: partitions with a condition on the whole partition, such as its mean, median or multiplicities (3,400) — **Standard**
  - [ ] **P9.9.9** `PT`: set partitions and multiset partitions (1,000) — **Standard**
  - [ ] **P9.9.10** `PT`: ways to write n as a sum of squares, primes or other numbers, and totals over all partitions (1,400) — **Standard**
  - [ ] **P9.9.11** `PT`: cutoff — **Standard**
  - [ ] **P9.9.12** `WL`: coordination sequences of the k-uniform tilings Gal.u.t.v, with where their definitions come from (6,000) — **Deep**
  - [ ] **P9.9.13** `WL`: coordination sequences of zeolites and of lattices such as A_n and D_n (1,100) — **Standard**
  - [ ] **P9.9.14** `WL`: Dyck, Motzkin, Schröder and other lattice paths (1,300) — **Standard**
  - [ ] **P9.9.15** `WL`: self-avoiding walks, polygons and Hamiltonian paths (230) — **Deep**
  - [ ] **P9.9.16** `WL`: cutoff — **Standard**
  - [ ] **P9.9.17** `GT`: n X k arrays with a condition on their 2 X 2 or 3 X 3 subblocks or diagonals (9,800) — **Standard**
  - [ ] **P9.9.18** `GT`: n X k arrays with a condition on their rows and columns, or that avoid a pattern (4,600) — **Standard**
  - [ ] **P9.9.19** `GT`: triangular n X n X n arrays, and arrays of length n (2,400) — **Standard**
  - [ ] **P9.9.20** `GT`: tilings, and ways to place pieces on a board (600) — **Deep**
  - [ ] **P9.9.21** `GT`: cutoff — **Standard**
- [ ] **P9.10** Permutations and words (PW), then graphs, trees and other counts (CT)
  - [ ] **P9.10.1** `PW-1`: permutation/word engine and batch 1 (**Gate**) — **Deep**
  - [ ] **P9.10.2** `PW`: words and strings with a condition on their letters or substrings (2,000) — **Standard**
  - [ ] **P9.10.3** `CT-1`: symmetry-counting (Pólya/Burnside) engine and batch 1 (**Gate**) — **Deep**
  - [ ] **P9.10.4** `CT`: what the scripts for power series and formulas can read (9,400 entries state a generating function or a formula) — **Standard**
  - [ ] **P9.10.5** `PW`: permutations that avoid or contain a pattern (530) — **Deep**
  - [ ] **P9.10.6** `PW`: permutations with restricted positions or a given statistic (1,600) — **Standard**
  - [ ] **P9.10.7** `PW`: subsets with a condition (1,000) — **Standard**
  - [ ] **P9.10.8** `PW`: cutoff — **Standard**
  - [ ] **P9.10.9** `CT`: reduced words of Coxeter groups and inverse cyclotomic polynomials, from rational generating functions (2,500) — **Standard**
  - [ ] **P9.10.10** `CT`: necklaces, bracelets and words up to symmetry (1,300) — **Standard**
  - [ ] **P9.10.11** `CT`: trees and forests (1,900) — **Standard**
  - [ ] **P9.10.12** `CT`: graphs, posets and matchings (2,800) — **Deep**
  - [ ] **P9.10.13** `CT`: tuples such as (w,x,y,z) with a condition, solutions of equations, and functions on [n] (1,900) — **Standard**
  - [ ] **P9.10.14** `CT`: permutations of [n] with a condition (1,400) — **Standard**
  - [ ] **P9.10.15** `CT`: groups, rings and other algebraic structures (1,100) — **Deep**
  - [ ] **P9.10.16** `CT`: cutoff — **Standard**
- [ ] **P9.11** Least and largest (VS), iterations (IT), greedy (GR), cellular automata (CA)
  - [ ] **P9.11.2** `VS`: the least or largest prime with a property (2,800) — **Standard**
  - [ ] **P9.11.3** `IT-1`: iteration/trajectory engine and batch 1 (**Gate**) — **Deep**
  - [ ] **P9.11.4** `IT`: trajectories, and numbers of steps until something happens (2,500) — **Standard**
  - [ ] **P9.11.5** `GR-1`: greedy/self-describing engine and batch 1 (**Gate**) — **Deep**
  - [ ] **P9.11.6** `GR`: lexicographically earliest sequences (1,100) — **Standard**
  - [ ] **P9.11.10** `VS`: the least or largest number with a condition about primes (4,000) — **Standard**
  - [ ] **P9.11.11** `VS`: conditions with terms of another sequence (2,500) — **Standard**
  - [ ] **P9.11.12** `VS`: conditions on digits (2,100) — **Standard**
  - [ ] **P9.11.13** `VS`: conditions on divisors, multiples, squares and powers (2,500) — **Standard**
  - [ ] **P9.11.14** `VS`: cutoff — **Standard**
  - [ ] **P9.11.15** `IT`: cutoff — **Standard**
  - [ ] **P9.11.16** `GR`: fixed points of morphisms, and complementary equations (570) — **Standard**
  - [ ] **P9.11.17** `GR`: cutoff — **Standard**
- [ ] **P9.12** Unsorted (UN): move each one to a family
  - [ ] **P9.12.1** Add classification rules to `scripts/families.py` for recurring `UN` patterns — **Standard**
  - [ ] **P9.12.2** Move what the rules of P9.12.1 leave in `UN-1` to `UN-50` with `families.py move` — **Light**
  - [ ] **P9.12.3** The same for `UN-51` to `UN-100` — **Light**
  - [ ] **P9.12.4** The same for `UN-101` to `UN-142` — **Light**
- [ ] **P9.16** The about 5,400 power series that P9.1 left out. See [notes/SR.md](notes/SR.md), under "All batches"
  - [ ] **P9.16.1** Theta series of arbitrary quadratic forms (vector counting) — **Deep**
  - [ ] **P9.16.2** McKay-Thompson series — **Deep**
  - [ ] **P9.16.3** Systems of coupled generating-function equations with multiple unknown series — **Deep**
  - [ ] **P9.16.4** Constant terms of products and negative-power (`1/x`) shifts — **Deep**
  - [ ] **P9.16.5** Extend `oeis_series.py` for unread/misread generating functions — **Standard**
  - [ ] **P9.16.6** Re-run `power_series.py SR` once missing referenced sequences become native — **Light**
  - [ ] **P9.16.7** Mock theta functions — **Deep**
- [ ] **P9.17** The about 9,500 formulas and 2,030 recurrences that P9.4 left out. See [notes/FM.md](notes/FM.md), under "FM-2 to FM-187", and [notes/RC.md](notes/RC.md)
  - [ ] **P9.17.1** Primality above 2^63 in formulas and rules, for `FM` and `RC` — **Deep**
  - [ ] **P9.17.2** Constants by A-number in formulas, such as for Beatty sequences — **Deep**
  - [ ] **P9.17.3** Extend `oeis_closed_forms.py` for the formulas of `FM` that it can't read or misreads — **Standard**
  - [ ] **P9.17.4** Re-run `formulas.py FM` and `formulas.py RC` once missing referenced sequences become native — **Light**
  - [ ] **P9.17.5** Factoring above 2^63 for `FM` and `RC`, such as for a(n) = sigma(a(n-1)) — **Deep**
  - [ ] **P9.17.6** Piecewise conditions in formulas — **Standard**
  - [ ] **P9.17.7** Real powers with real exponents, and Gamma of other fractions — **Deep**
  - [ ] **P9.17.8** Extend `oeis_rules.py` for the word rules of `RC` that it can't read, about least numbers, conditions and digits — **Standard**

**Gate** after the first batch of each family, and after each family.

P10 (polish and launch) is finished.

## P11: Optimization

Can be done at any time. The measurements and details are in [NOTES.md](../NOTES.md), under "What to speed up next"
and "What takes the time of the full check".

- [ ] **P11.3** Copy the new NTT to the competitive programming library, and submit it to Yosupo — **Standard**
- [ ] **P11.14** Time all native sequences again for the ledger, after P11.31 — **Light**
- [ ] **P11.22** Faster digit maps and convolutions — **Standard**
- [ ] **P11.24** Lists for compiled-in sequences that have none, starting with the 73 slowest — **Standard**
- [ ] **P11.25** One table of primes for all calculations — **Standard**
- [ ] **P11.26** Terms of other sequences in formulas: make a list sooner, without slowing other ranges — **Standard**
- [ ] **P11.27** Multiplicative functions: remember primes and terms of other sequences — **Standard**
- [ ] **P11.28** Constants: Bernoulli numbers from one reciprocal of a power series — **Deep**
- [ ] **P11.29** Power series: 8 primes at once with AVX2, and 4 with SIMD128 — **Deep**
- [ ] **P11.30** Full check: save the rows that `finish.py` finds, instead of running the steps again — **Standard**
- [ ] **P11.31** Time new sequences for the ledger on all cores — **Light**
- [ ] **P11.32** `fetch_bfiles.py`: only read b-files again that changed — **Light**
- [ ] **P11.33** A faster memory allocator for `check_native`, if the computer has one — **Standard**

## Later

- [ ] Published terms for sequences that have no algorithm yet — **Standard**
- [ ] Identify a sequence from its first terms
  - [ ] Index format and lookup engine — **Deep**
  - [ ] Web UI and tests — **Standard**
