# Checklist

The phases in order, from first to last. The next step is the first `[ ]`. The design is in [PLAN.md](PLAN.md), the decisions in [DECISIONS.md](DECISIONS.md).

Legend: `[ ]` to do · `[x]` done · **Gate** = run the tests, summarize what changed, then stop and wait for the developer

A sequence or batch is only done when every term matches the OEIS (D18).

This file has the phases. P7 is phase 7, P7.4 is its fourth step, and P9.11.1 is the first subtask of P9.11. IDs never change, so new steps go at the end of a phase and new subtasks at the end of a step. The checklist of every sequence, by family and in batches of 100, is in [families/README.md](families/README.md).

## Effort levels and pull request sizing

From P9.5 onward, every open subtask is scoped to **one pull request** and has **one effort level** (D34). A larger step can span several pull requests by listing its subtasks underneath. After batch 1 of a family, prefer **whole-family table/pattern passes** (one PR per major pattern class or engine extension, as in `SR`, `CD`, `FM`, `RC`, and `CA`), then **multi-batch PRs** (3–5 batches, ~300–500 sequences, or one shared algorithm across batches) for hand-coded work, stopping at a D30-style cutoff once diminishing-return one-offs remain. The subtasks of P9 give the size of a group in brackets, such as (3,500).

- **Open and finished subtasks look different.** An open subtask ends with its effort level, such as `— **Standard**`. When it is finished, the effort level is replaced by the number of the pull request that did the work, such as `(#37, #40)`, or `(before PRs)` if it was done before pull requests existed. A step lists the pull requests of all its work the same way. The number is added in the pull request that ticks the box, once that pull request is open.
- **These sizes are estimates.** They count the names of the sequences that weren't native on 2026-12-30, and leave out what was merged since the last full check. One pass makes only some of a group native.
- **"Then the cutoff"** ends a family: write the largest groups that are left and share an algorithm, up to about 500 sequences. Move the rest to `UN` or mark it `hard`, as in D30. If a larger group with one algorithm is left, give it a subtask of its own at the end of the step instead.

Pick the matching tier from this table (update models here when newer ones replace them):

| Level | Effort | When to use | OpenAI | Anthropic | Google |
|---|---|---|---|---|---|
| **Light** | Low | Routine scripts (`finish.py`, `full_check.py`, timing the ledger), `UN` moves, simple doc or config edits | GPT-6 Luna | Claude Haiku 5.5 | Gemini Helium (low) |
| **Standard** | Medium | Whole-family table/pattern passes and multi-batch hand-coded passes on an existing engine, parser/rule extensions, porting existing code, direct-calculation tests | GPT-6.2 Sol | Claude Opus 5.6 (medium) | Gemini Neon (medium) |
| **Deep** | High | Batch 1 and engine design for a new family, new math algorithms (`P9.16`, `P9.17`), `BigInt`/SIMD/performance work | GPT-6.3 Astra | Claude Opus 5.6 (high) | Gemini Neon (high) |

## P1: Numbers and engine

- [x] **P1.1** CMake project with a native build, a sanitizer build and CTest, and a GitHub Actions run (before PRs)
- [x] **P1.2** `AGENTS.md` with the commands, layout and rules from PLAN.md; `CLAUDE.md` containing `@AGENTS.md` (before PRs)
- [x] **P1.3** `BigInt` copied in with its source commit noted, then extended as in PLAN.md, section 3 (before PRs)
- [x] **P1.4** `Num`, limits, the engine with its trust labels, and `seqcalc` (before PRs)
- [x] **P1.5** Tests: `BigInt` checked against Python integers on random inputs, 64-bit boundaries, limits, and every failure reason (before PRs)

## P2: Names and terms

- [x] **P2.1** `import_oeis.py` reads a local clone of `oeis/oeisdata`, the official export, and records the commit (before PRs)
- [x] **P2.2** Two runs on the same input give identical files (before PRs)
- [x] **P2.3** `pack_site.py` packs the names and terms of the native sequences for the page (before PRs)

## P3: Checks

- [x] **P3.1** `check_native` checks every native sequence against its published terms on all cores, or a single batch (before PRs)
- [x] **P3.2** It measures how far each one gets in 100 ms, for the ledger (before PRs)

## P4: Web page

- [x] **P4.1** Emscripten build with the exported functions, checked with the same tests as the native build (before PRs)
- [x] **P4.2** Worker, limits, Cancel, on-demand data loading (before PRs)
- [x] **P4.3** Main screen, name search, ranges, big-number display, share links (before PRs)
- [x] **P4.4** Trust labels and all error messages (before PRs)
- [x] **P4.5** Browser tests: a normal calculation, a cancel, a limit, a sequence that isn't available, an `n` below the offset (before PRs)

## P5: Native library

- [x] **P5.1** Registry and the first 19 sequences in PLAN.md, section 5 (before PRs)
- [x] **P5.2** Tests from PLAN.md, section 5 for each (before PRs)

## P6: Make room for thousands

- [x] **P6.1** Families defined, and every sequence in one, with a checklist made by `scripts/families.py` (before PRs)
- [x] **P6.2** A registry entry can be one function with parameters from a table. Tried with 25 sums of powers of divisors (before PRs)
- [x] **P6.3** Fast lookup: `find_native` searches a sorted list (before PRs)
- [x] **P6.4** The page says how many sequences it can compute (before PRs)

## P7: Linear recurrences

The first full family, and the test of the whole approach.

- [x] **P7.1** Confirm decision D11, the label (before PRs)
- [x] **P7.2** `recurrences.py` reads the `signature` lines and packs those that fit the published terms, with the `n` they hold from (before PRs)
- [x] **P7.3** Label them proven or not by what the OEIS entry says (before PRs)
- [x] **P7.4** Compare with the b-files too: `fetch_bfiles.py` gets them, and `check_native` fails without them (before PRs)
- [x] **P7.5** An algorithm that reaches large `n` without computing every term before it (before PRs)
- [x] **P7.6** **LR-1 only.** The numbers are in [notes/LR.md](notes/LR.md) (before PRs)

**Gate.** Look at those numbers before doing more.

- [x] **P7.7** LR-81 to LR-372 (before PRs)
- [x] **P7.8** Split `names.txt`, so that a search doesn't download the names of all sequences (before PRs)
- [x] **P7.9** Times in the ledger, for short and long recurrences (before PRs)
- [x] **P7.10** For a conjectured recurrence, use another formula that the OEIS states as a fact (D20) (before PRs)
- [x] **P7.11** LR-2 to LR-10 (before PRs)
- [x] **P7.12** LR-11 to LR-20 (before PRs)
- [x] **P7.13** LR-21 to LR-40 (before PRs)
- [x] **P7.14** LR-41 to LR-80 (before PRs)
- [x] **P7.15** Tables as CSV files with named columns (D21) (before PRs)

**Gate.** Review the size of the new data before committing it.

## P8: Core sequences and building blocks

- [x] **P8.1** The 164 `core` sequences that weren't native after P5, where a practical algorithm exists. The 13 others are in [NOTES.md](../NOTES.md), under "Core sequences", with the reason (#3)
- [x] **P8.2** Sequences that many others build on, such as A010051 (is n prime), A006530 (greatest prime factor), A003415 (arithmetic derivative) and A032742 (largest proper divisor). These are the 102 that at least 100 other entries use, see [NOTES.md](../NOTES.md), under "Building blocks" (#5)

**Gate**

## P9: The other families

For each family: write the function, do **one batch**, stop at a gate, then do the rest. Families that work from a table alone come first, because they cover the most for the least work.

- [x] **P9.1** Power series (SR): those whose entry has a generating function that the script can read. P9.16 has the rest (#32)
- [x] **P9.2** Multiplicative functions (MU) (#14)
- [x] **P9.3** Digits of constants (CD), then continued fractions (CF) (#15, #16, #21, #24, #27, #30, #31, #33)
- [x] **P9.4** Formulas (FM), then other recurrences (RC): those whose entry has a formula or a rule that the scripts can read. P9.17 has the rest (#13, #46)
- [ ] **P9.5** Divisors and factors (FF), then digit functions (DF)
  - [x] **P9.5.1** `FF-1` and `FF-2` (#37, #40)
  - [x] **P9.5.2** `FF`: formulas from the entries over the whole family (#69)
  - [x] **P9.5.3** `DF-1` to `DF-6` (#41, #47, #49, #50, #52, #53)
  - [x] **P9.5.4** `DF`: first table pass over the whole family (#63, #70)
  - [x] **P9.5.5** `FF`: counts and sums over the prime factors of n and their exponents (1,400) (#81)
  - [x] **P9.5.6** `FF`: totients, multiplicative orders, gcds and lcms (1,500) (#86)
  - [x] **P9.5.7** `FF`: Dirichlet convolutions, restricted growth transforms and formulas with terms of other sequences (4,300) (#102)
  - [x] **P9.5.8** `FF`: the last groups that share an algorithm, then the cutoff (#106)
  - [ ] **P9.5.9** `DF`: counts of digits and of patterns in the expansion of n in a base (4,700) — **Standard**
  - [ ] **P9.5.10** `DF`: digit functions of the terms of other sequences (4,100) — **Standard**
  - [ ] **P9.5.11** `DF`: concatenations, and numbers made of given digits (2,700) — **Standard**
  - [ ] **P9.5.12** `DF`: lexicographically earliest sequences and permutations about digits, and p-adic digits (900) — **Standard**
  - [ ] **P9.5.13** `DF`: the last groups that share an algorithm, then the cutoff — **Standard**
  - [ ] **P9.5.14** `FF`: a table for sums, counts and products over the divisors of n, also with a condition (3,500) — **Standard**
  - [ ] **P9.5.15** `FF`: lexicographically earliest sequences and others where each term depends on gcds or prime factors of the ones before (500) — **Standard**
- [ ] **P9.6** Primes with a property (PS), then numbers with a property (NS)
  - [x] **P9.6.1** `PS-1`: prime-search engine/table format and batch 1 (**Gate**) (#64)
  - [x] **P9.6.2** `PS`: `primes.py` over the whole family, for the names that it can already read (5,100) (#77)
  - [x] **P9.6.3** `NS-1`: number-search engine/table format and batch 1 (**Gate**) (#84)
  - [x] **P9.6.4** `NS`: conditions with sigma, phi, tau or the prime factors of k, and others that names and programs give (7,866) (#95)
  - [x] **P9.6.5** After P9.6.2: prove that primes above 3.3 · 10^24 are prime (APR-CL), and run `primes.py PS` again: A004051 and 304 of the 412 searches with the status `unproven` became Native. The other 108 need too much work for a proof, and stay Unproven (#103)
  - [ ] **P9.6.6** `PS`: forms that `primes.py` can't read yet, such as those with multifactorials (3,500 names have a form, with those of P9.6.2) — **Standard**
  - [ ] **P9.6.7** `PS`: primes with a condition on their digits, such as emirps and truncated primes (3,200) — **Standard**
  - [ ] **P9.6.8** `PS`: twin primes, gaps and neighbors, and primes p where another formula in p is prime too (2,800) — **Standard**
  - [ ] **P9.6.9** `PS`: orders and primitive roots, and how a polynomial or a number field splits modulo p (800) — **Deep**
  - [ ] **P9.6.10** `PS`: the last groups that share an algorithm, then the cutoff — **Standard**
  - [ ] **P9.6.11** `NS`: numbers k where one or more formulas in k are prime (5,500) — **Standard**
  - [ ] **P9.6.12** `NS`: conditions on the digits of k in a base, and palindromes (6,300) — **Standard**
  - [ ] **P9.6.13** `NS`: conditions on the digits of k^2, of other functions of k, or of a string in them (2,200) — **Standard**
  - [ ] **P9.6.14** `NS`: conditions with terms of another sequence (5,200) — **Standard**
  - [ ] **P9.6.15** `NS`: sums of squares, cubes and other powers, and quadratic forms (2,700) — **Standard**
  - [ ] **P9.6.16** `NS`: divisibility, such as k that divide 2^k + 1, and conditions with squares (2,100) — **Standard**
  - [ ] **P9.6.17** `NS`: Heinz numbers and prime indices of partitions (700) — **Standard**
  - [ ] **P9.6.18** `NS`: class numbers, periods of continued fractions and elliptic curves (650) — **Deep**
  - [ ] **P9.6.19** `NS`: the last groups that share an algorithm, then the cutoff — **Standard**
- [ ] **P9.7** Transforms of other sequences (TF), once most of the sequences they need are native
  - [x] **P9.7.1** `TF-1`: sequence-transform engine/table format and batch 1 (**Gate**) (#65)
  - [x] **P9.7.2** `TF`: `transforms.py` over the whole family, for what it can already read (3,979 rows) (#97)
  - [ ] **P9.7.3** `TF`: rows, columns, diagonals and row sums of triangles, after P9.8 (5,300) — **Standard**
  - [ ] **P9.7.4** `TF`: names about positions, records, complements and runs that P9.7.2 couldn't read (5,400, with those of P9.7.2) — **Standard**
  - [ ] **P9.7.5** `TF`: Hermite, Euler, Bernoulli and Laguerre polynomials at a fraction, as numerators and denominators (2,800) — **Standard**
  - [ ] **P9.7.6** `TF`: formulas with terms of other sequences that P9.7.2 couldn't read (11,700, with those of P9.7.2), and terms of others at an n above 2^63 — **Standard**
  - [ ] **P9.7.7** `TF`: run `transforms.py` again after `FF`, `PS`, `NS` and `TR`, for those that wait for a sequence (7,538) — **Light**
  - [ ] **P9.7.8** `TF`: the last groups that share an algorithm, then the cutoff — **Standard**
- [ ] **P9.8** Triangles and arrays (TR)
  - [x] **P9.8.1** `TR-1`: triangle/array indexing engine/table format and batch 1 (**Gate**) (#67)
  - [x] **P9.8.2** Whole-family pass for formulas: `scripts/triangles.py` reads closed forms, sums and recurrences for T(n,k), also from Mathematica, PARI and Maple definitions, into `triangle` rows (#72)
  - [x] **P9.8.3** Whole-family pass for generating functions in one variable: rows, columns, `[x^n]` and Riordan arrays (#75)
  - [x] **P9.8.4** Engine and whole-family pass for generating functions in two variables, and rows of polynomials given by a recurrence (#91)
  - [x] **P9.8.5** Whole-family pass for triangles made from others: matrix products, powers and inverses, mirror images, and differences and sums of rows or columns (#96)
  - [ ] **P9.8.6** Engine and whole-family pass for definitions with a helper recurrence, such as `b(n,i,k)` in Maple and Mathematica — **Deep**
  - [ ] **P9.8.7** Hand-coded: what is left of `TR-2` to `TR-6` — **Standard**
  - [ ] **P9.8.8** Hand-coded: the largest groups of entries that share one algorithm in the rest of `TR`, up to about 500 sequences (**Gate**: more groups as new subtasks, or the cutoff) — **Standard**
  - [ ] **P9.8.9** Cutoff for `TR`, as in D30: move what is left to `UN` or mark it `hard` — **Light**
- [ ] **P9.9** Partitions (PT), then walks and lattices (WL), then grids and tilings (GT)
  - [x] **P9.9.1** `PT-1`: partition/composition engine and batch 1 (**Gate**) (#66)
  - [x] **P9.9.2** `PT`: what the scripts for power series and formulas can read (5,800 entries state a generating function or a formula) (#82)
  - [x] **P9.9.3** `WL-1`: lattice-walk engine and batch 1 (**Gate**) (#88)
  - [x] **P9.9.4** `WL`: walks within N^2 and N^3 with a given set of steps (3,500) (#98)
  - [x] **P9.9.5** `GT-1`: transfer-matrix/grid-counting engine and batch 1 (**Gate**) (#100)
  - [ ] **P9.9.6** `GT`: n X k arrays with a condition on neighboring elements (15,000) — **Standard**
  - [ ] **P9.9.7** `PT`: rules for the parts, as table rows for the engine of P9.9.1 (3,600) — **Standard**
  - [ ] **P9.9.8** `PT`: partitions with a condition on the whole partition, such as its mean, median or multiplicities (3,400) — **Standard**
  - [ ] **P9.9.9** `PT`: set partitions and multiset partitions (1,000) — **Standard**
  - [ ] **P9.9.10** `PT`: ways to write n as a sum of squares, primes or other numbers, and totals over all partitions (1,400) — **Standard**
  - [ ] **P9.9.11** `PT`: the last groups that share an algorithm, then the cutoff — **Standard**
  - [ ] **P9.9.12** `WL`: coordination sequences of the k-uniform tilings Gal.u.t.v, with where their definitions come from (6,000) — **Deep**
  - [ ] **P9.9.13** `WL`: coordination sequences of zeolites and of lattices such as A_n and D_n (1,100) — **Standard**
  - [ ] **P9.9.14** `WL`: Dyck, Motzkin, Schröder and other lattice paths (1,300) — **Standard**
  - [ ] **P9.9.15** `WL`: self-avoiding walks, polygons and Hamiltonian paths (230) — **Deep**
  - [ ] **P9.9.16** `WL`: the last groups that share an algorithm, then the cutoff — **Standard**
  - [ ] **P9.9.17** `GT`: n X k arrays with a condition on their 2 X 2 or 3 X 3 subblocks or diagonals (9,800) — **Standard**
  - [ ] **P9.9.18** `GT`: n X k arrays with a condition on their rows and columns, or that avoid a pattern (4,600) — **Standard**
  - [ ] **P9.9.19** `GT`: triangular n X n X n arrays, and arrays of length n (2,400) — **Standard**
  - [ ] **P9.9.20** `GT`: tilings, and ways to place pieces on a board (600) — **Deep**
  - [ ] **P9.9.21** `GT`: the last groups that share an algorithm, then the cutoff — **Standard**
- [ ] **P9.10** Permutations and words (PW), then graphs, trees and other counts (CT)
  - [ ] **P9.10.1** `PW-1`: permutation/word engine and batch 1 (**Gate**) — **Deep**
  - [ ] **P9.10.2** `PW`: words and strings with a condition on their letters or substrings (2,000) — **Standard**
  - [ ] **P9.10.3** `CT-1`: symmetry-counting (Pólya/Burnside) engine and batch 1 (**Gate**) — **Deep**
  - [ ] **P9.10.4** `CT`: what the scripts for power series and formulas can read (9,400 entries state a generating function or a formula) — **Standard**
  - [ ] **P9.10.5** `PW`: permutations that avoid or contain a pattern (530) — **Deep**
  - [ ] **P9.10.6** `PW`: permutations with restricted positions or a given statistic (1,600) — **Standard**
  - [ ] **P9.10.7** `PW`: subsets with a condition (1,000) — **Standard**
  - [ ] **P9.10.8** `PW`: the last groups that share an algorithm, then the cutoff — **Standard**
  - [ ] **P9.10.9** `CT`: reduced words of Coxeter groups and inverse cyclotomic polynomials, from rational generating functions (2,500) — **Standard**
  - [ ] **P9.10.10** `CT`: necklaces, bracelets and words up to symmetry (1,300) — **Standard**
  - [ ] **P9.10.11** `CT`: trees and forests (1,900) — **Standard**
  - [ ] **P9.10.12** `CT`: graphs, posets and matchings (2,800) — **Deep**
  - [ ] **P9.10.13** `CT`: tuples such as (w,x,y,z) with a condition, solutions of equations, and functions on [n] (1,900) — **Standard**
  - [ ] **P9.10.14** `CT`: permutations of [n] with a condition (1,400) — **Standard**
  - [ ] **P9.10.15** `CT`: groups, rings and other algebraic structures (1,100) — **Deep**
  - [ ] **P9.10.16** `CT`: the last groups that share an algorithm, then the cutoff — **Standard**
- [ ] **P9.11** Least and largest (VS), iterations (IT), greedy (GR), cellular automata (CA)
  - [x] **P9.11.1** `VS-1`: value-search engine and batch 1 (**Gate**) (#83)
  - [ ] **P9.11.2** `VS`: the least or largest prime with a property (2,800) — **Standard**
  - [ ] **P9.11.3** `IT-1`: iteration/trajectory engine and batch 1 (**Gate**) — **Deep**
  - [ ] **P9.11.4** `IT`: trajectories, and numbers of steps until something happens (2,500) — **Standard**
  - [ ] **P9.11.5** `GR-1`: greedy/self-describing engine and batch 1 (**Gate**) — **Deep**
  - [ ] **P9.11.6** `GR`: lexicographically earliest sequences (1,100) — **Standard**
  - [x] **P9.11.7** `CA-1`: first batch of cellular automata (#48)
  - [x] **P9.11.8** `CA`: table-driven 1D and 2D rules (#56)
  - [x] **P9.11.9** `CA`: 315 more by hand, where several share a rule, then the cutoff (#73)
  - [ ] **P9.11.10** `VS`: the least or largest number with a condition about primes (4,000) — **Standard**
  - [ ] **P9.11.11** `VS`: conditions with terms of another sequence (2,500) — **Standard**
  - [ ] **P9.11.12** `VS`: conditions on digits (2,100) — **Standard**
  - [ ] **P9.11.13** `VS`: conditions on divisors, multiples, squares and powers (2,500) — **Standard**
  - [ ] **P9.11.14** `VS`: the last groups that share an algorithm, then the cutoff — **Standard**
  - [ ] **P9.11.15** `IT`: the last groups that share an algorithm, then the cutoff — **Standard**
  - [ ] **P9.11.16** `GR`: fixed points of morphisms, and complementary equations (570) — **Standard**
  - [ ] **P9.11.17** `GR`: the last groups that share an algorithm, then the cutoff — **Standard**
- [ ] **P9.12** Unsorted (UN): move each one to a family
  - [ ] **P9.12.1** Add classification rules to `scripts/families.py` for recurring `UN` patterns — **Standard**
  - [ ] **P9.12.2** Move what the rules of P9.12.1 leave in `UN-1` to `UN-50` with `families.py move` — **Light**
  - [ ] **P9.12.3** The same for `UN-51` to `UN-100` — **Light**
  - [ ] **P9.12.4** The same for `UN-101` to `UN-142` — **Light**
- [x] **P9.13** Constants (CD) that are slow sums or products with logarithms or roots, such as the sum of log(p)/p^2 over the primes, and zeta at fractions: 238, with their continued fractions (#33, #35)
- [x] **P9.14** Constants (CD) from L-functions and from primes in classes, such as those that are 1 mod 4: 160, with their continued fractions (#35)
- [x] **P9.15** Constants (CD) with derivatives of zeta, such as the Stieltjes and Glaisher-Kinkelin constants: 162, with their continued fractions (#33, #35)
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

## P10: Polish and launch

It doesn't depend on P6 to P9, so it can move up (decision D12).

- [x] **P10.1** About screen with credits, licenses, snapshot date and what the labels mean (#36)
- [x] **P10.2** Works offline for sequences already opened (#36)
- [x] **P10.3** Accessibility check, and tests in Chromium, WebKit and Firefox (#36)
- [x] **P10.4** README with a screenshot. The code is under the GNU GPL, version 3 (D32) (#36)
- [x] **P10.5** GitHub Actions workflow that builds and deploys to Pages from the branch `prod` (D27). It has to be another job in `prod.yml`, because a push from a workflow starts no others (#36, #39, #57)
- [x] **P10.6** Overhaul the design of the page, so that it has a look of its own (#36)

**Gate.** The developer makes the repo public and turns on Pages. Before that, check the whole history for anything that shouldn't be public.

## P11: Optimization

It doesn't depend on the other phases, so it can be done at any time.

- [x] **P11.1** `BigInt`: measure which of its operations take the most time in the native sequences, then speed those up. Every result stays the same. That is multiplication: Montgomery multiplication in the NTT, in regular C++, and a separate path for squares, with one transform less. The numbers are in [NOTES.md](../NOTES.md), under "Speed of `BigInt`" (#17, #23)

**Gate.** Look at the measurements before changing any code.

- [x] **P11.2** Check the speed on Windows too, with the GCC from MSYS2: Fibonacci(4,000,000) went from 490 to 57 ms in a cloud session (#23)
- [ ] **P11.3** Copy the new NTT to `big_integer.cpp` in the competitive programming library, and submit it to Yosupo: multiplication and division of big integers, decimal and hexadecimal — **Standard**
- [x] **P11.4** A benchmark of `BigInt` in this repo that also runs in WebAssembly, because Yosupo only tests normal processors (#23)
- [x] **P11.5** SIMD128 for the web page (#26)
- [x] **P11.6** AVX2 for the command line, chosen when the program starts. Test it on Windows: GCC has a known bug there with AVX data on the stack (#29)
- [x] **P11.7** Tests that compare all versions of the NTT with each other, added together with P11.5 and P11.6 (#29)

What to speed up next, the most useful first. The measurements are in [NOTES.md](../NOTES.md), under "What to speed up next".

- [x] **P11.8** Formulas: go on from the last value, within a sum and from one term of a range to the next. They took about 60% of the time of checking all sequences, and ranges on the page get faster too (#38)
- [x] **P11.9** `check_native`: don't wait for the slowest sequence after every 50, and use more of the cores. All sequences take 20 minutes now, on 4 cores (#42)
- [x] **P11.10** Larger n: raise the largest n of formulas and constants, because most now take far less time there than allowed. Measured on the page too, which is slower. A typical formula goes 1.5 times as far, and a typical constant 2.7 times (#54)
- [x] **P11.11** Continued fractions: Euclid's algorithm in halves (half-GCD), so that its time no longer grows with the square of the length. Fractions in lowest terms use it too (#55)
- [x] **P11.12** Power series: SIMD for the transforms modulo a prime, like in `BigInt` (#55)
- [x] **P11.13** Short numbers in `BigInt`: fewer memory allocations, and faster products below 60 limbs (#55)
- [ ] **P11.14** Time all native sequences again for the ledger, after the steps above: most of its times are from before P11.1 — **Light**

Measured again after P11.13 on 100,840 native sequences (including power series and the new tables). The measurements are in [NOTES.md](../NOTES.md), under "What to speed up next":

- [x] **P11.15** Linear recurrences: add a `list` path for ranges and `check_native`, and faster single-term polynomial squaring/reduction in `src/native/linear_recurrences.cpp` (#89)
- [x] **P11.16** `BigInt` division: lower the Newton cutoff from 500 limbs, avoid redundant full products in `inverse()`, and add a quotient-only path in `src/num/big_integer.hpp` (#90)
- [x] **P11.17** Power series CRT and field setup: subproduct-tree or batched Garner reconstruction and cached prime/root/SIMD tables in `src/native/modular_series.cpp` (#92)
- [x] **P11.18** Power series infinite sums/products and equations: sparse log accumulation in `add_infinite`, fewer redundant zero-checks, and faster `solve` / `zero` in `src/native/generating_functions.cpp` (#94)
- [x] **P11.19** Formulas: binary splitting for rational `sum(...)` expressions and lower loop overhead in `src/native/formulas.cpp` (#99)
- [x] **P11.20** Constants: fast `zeta(2k)`, binary-split odd `zeta` and flat-array Hurwitz `Powers::sum`, and AGM formulas for `Gamma(1/2)`, `Gamma(1/4)`, `Gamma(1/3)` in `src/native/constants.cpp` and `src/native/zeta_functions.cpp` (#101)
- [x] **P11.21** 64-bit factoring and multiplicative sieves: prime-only trial division and `OddModulus` in `pollard_rho` (`src/native/divisors.cpp`), plus a linear-sieve `list` path for multiplicative functions (#104)
- [ ] **P11.22** Fast paths for `digit` `map` (allocation-free 64-bit ops in `src/native/digit_table.cpp`) and SIMD-NTT `convolution` / `inverse_convolution` / `binomial_transform` in `src/native/transforms.cpp` — **Standard**
- [x] **P11.23** Power series products and inverses: SIMD for `multiply_few` and for the sums in `reverse` and `compose`, in `src/native/modular_series.cpp`, and a faster search for the terms that aren't 0 (#109)

Measured again after P11.23 on a random sample of 5,741 native sequences. Most of the time now goes into work that is done again and again. The measurements are in [NOTES.md](../NOTES.md), under "What to speed up next":

- [ ] **P11.24** Lists for compiled-in sequences that have none, so that a range doesn't start again for every term, from the engine for power series where there is a generating function. Start with the 73 where 0..1000 takes more than a second, such as the Bell, Fubini and Bernoulli numbers — **Standard**
- [ ] **P11.25** One table of primes for all calculations, in `src/native/primes.cpp`. Reading the rows of constants makes a new one for each, which is most of the time of loading the tables — **Standard**
- [ ] **P11.26** Terms of other sequences in formulas: make a list as soon as the single terms took as long as one, in `src/native/formula_memory.cpp`, instead of after a fixed number of them. Ranges where that doesn't pay off, such as A250474 from 5000 to 5200, must not get slower — **Standard**
- [ ] **P11.27** Multiplicative functions: remember the primes of each residue class and the terms of other sequences from one prime to the next, in `src/native/multiplicative_formulas.cpp` — **Standard**
- [ ] **P11.28** Constants with `zeta`, `L` and `stieltjes`: the Bernoulli numbers from one reciprocal of a power series, instead of the quadratic loop of `tangent_numbers` in `src/native/constants.cpp` — **Deep**
- [ ] **P11.29** Power series: calculate modulo 8 primes at once with AVX2, and 4 with SIMD128, for the loops that still take one number at a time in `src/native/generating_functions.cpp` and `src/native/modular_series.cpp` — **Deep**

The full check. Making the rows of the tables again takes most of its time now, at least 11 hours for what was merged until 2027-01-01. The measurements are in [NOTES.md](../NOTES.md), under "What takes the time of the full check":

- [ ] **P11.30** Keep the rows of the tables that a branch found: `finish.py` saves them in a file for the branch in `docs/to_finish/`, and `full_check.py` puts them into the tables, instead of running the steps again. `check_native` still compares every term. The steps that were merged without rows have to run once more, and several sessions can each do some of them. This changes how the full check works, so record it in [DECISIONS.md](DECISIONS.md) — **Standard**
- [ ] **P11.31** Time new sequences for the ledger on all cores, in `families.py`. Do it before P11.14, which times all of them — **Light**
- [ ] **P11.32** `fetch_bfiles.py`: remember the size and date of every b-file with the right checksum, and only read those again where one of them changed — **Light**
- [ ] **P11.33** A faster memory allocator for `check_native`, such as jemalloc or mimalloc, if the computer has one. The build must not download it, and it must still work without one, also on Windows — **Standard**

## Later

- [ ] Published terms for sequences that have no algorithm yet — **Standard**
- [ ] Identify a sequence from its first terms
  - [ ] Index format and lookup engine — **Deep**
  - [ ] Web UI and tests — **Standard**
