# Finished

The finished steps and subtasks of [CHECKLIST.md](CHECKLIST.md), with the pull requests that did the work (D36).
A step with open subtasks is here without a box.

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

- [x] **P7.1** Confirm decision D11, the label (before PRs)
- [x] **P7.2** `recurrences.py` reads the `signature` lines and packs those that fit the published terms, with the `n` they hold from (before PRs)
- [x] **P7.3** Label them proven or not by what the OEIS entry says (before PRs)
- [x] **P7.4** Compare with the b-files too: `fetch_bfiles.py` gets them, and `check_native` fails without them (before PRs)
- [x] **P7.5** An algorithm that reaches large `n` without computing every term before it (before PRs)
- [x] **P7.6** **LR-1 only.** The numbers are in [notes/LR.md](notes/LR.md) (before PRs)
- [x] **P7.7** LR-81 to LR-372 (before PRs)
- [x] **P7.8** Split `names.txt`, so that a search doesn't download the names of all sequences (before PRs)
- [x] **P7.9** Times in the ledger, for short and long recurrences (before PRs)
- [x] **P7.10** For a conjectured recurrence, use another formula that the OEIS states as a fact (D20) (before PRs)
- [x] **P7.11** LR-2 to LR-10 (before PRs)
- [x] **P7.12** LR-11 to LR-20 (before PRs)
- [x] **P7.13** LR-21 to LR-40 (before PRs)
- [x] **P7.14** LR-41 to LR-80 (before PRs)
- [x] **P7.15** Tables as CSV files with named columns (D21) (before PRs)

## P8: Core sequences and building blocks

- [x] **P8.1** The 164 `core` sequences that weren't native after P5, where a practical algorithm exists. The 13 others are in [NOTES.md](../NOTES.md), under "Core sequences", with the reason (#3)
- [x] **P8.2** Sequences that many others build on, such as A010051 (is n prime), A006530 (greatest prime factor), A003415 (arithmetic derivative) and A032742 (largest proper divisor). These are the 102 that at least 100 other entries use, see [NOTES.md](../NOTES.md), under "Building blocks" (#5)

## P9: The other families

- [x] **P9.1** Power series (SR): those whose entry has a generating function that the script can read. P9.16 has the rest (#32)
- [x] **P9.2** Multiplicative functions (MU) (#14)
- [x] **P9.3** Digits of constants (CD), then continued fractions (CF) (#15, #16, #21, #24, #27, #30, #31, #33)
- [x] **P9.4** Formulas (FM), then other recurrences (RC): those whose entry has a formula or a rule that the scripts can read. P9.17 has the rest (#13, #46)
- **P9.5** Divisors and factors (FF), then digit functions (DF)
  - [x] **P9.5.1** `FF-1` and `FF-2` (#37, #40)
  - [x] **P9.5.2** `FF`: formulas from the entries over the whole family (#69)
  - [x] **P9.5.3** `DF-1` to `DF-6` (#41, #47, #49, #50, #52, #53)
  - [x] **P9.5.4** `DF`: first table pass over the whole family (#63, #70)
  - [x] **P9.5.5** `FF`: counts and sums over the prime factors of n and their exponents (1,400) (#81)
  - [x] **P9.5.6** `FF`: totients, multiplicative orders, gcds and lcms (1,500) (#86)
  - [x] **P9.5.7** `FF`: Dirichlet convolutions, restricted growth transforms and formulas with terms of other sequences (4,300) (#102)
  - [x] **P9.5.8** `FF`: the last groups that share an algorithm, then the cutoff (#106)
  - [x] **P9.5.9** `DF`: counts of digits and of patterns in the expansion of n in a base (4,700) (#125)
  - [x] **P9.5.10** `DF`: digit functions of the terms of other sequences (4,100) (#127)
  - [x] **P9.5.11** `DF`: concatenations, and numbers made of given digits (2,700) (#130)
  - [x] **P9.5.12** `DF`: lexicographically earliest sequences and permutations about digits, and p-adic digits (900) (#131)
- **P9.6** Primes with a property (PS), then numbers with a property (NS)
  - [x] **P9.6.1** `PS-1`: prime-search engine/table format and batch 1 (**Gate**) (#64)
  - [x] **P9.6.2** `PS`: `primes.py` over the whole family, for the names that it can already read (5,100) (#77)
  - [x] **P9.6.3** `NS-1`: number-search engine/table format and batch 1 (**Gate**) (#84)
  - [x] **P9.6.4** `NS`: conditions with sigma, phi, tau or the prime factors of k, and others that names and programs give (7,866) (#95)
  - [x] **P9.6.5** After P9.6.2: prove that primes above 3.3 · 10^24 are prime (APR-CL), and run `primes.py PS` again: A004051 and 304 of the 412 searches with the status `unproven` became Native. The other 108 need too much work for a proof, and stay Unproven (#103)
  - [x] **P9.6.6** `PS`: forms that `primes.py` couldn't read, such as those with multifactorials, and the programs of entries (2,617) (#112)
  - [x] **P9.6.7** `PS`: primes with a condition on their digits, such as emirps and truncated primes (3,200) (#128)
- **P9.7** Transforms of other sequences (TF), once most of the sequences they need are native
  - [x] **P9.7.1** `TF-1`: sequence-transform engine/table format and batch 1 (**Gate**) (#65)
  - [x] **P9.7.2** `TF`: `transforms.py` over the whole family, for what it can already read (3,979 rows) (#97)
  - [x] **P9.7.3** `TF`: rows, columns, diagonals and row sums of triangles, after P9.8 (1,352 more rows) (#108)
  - [x] **P9.7.4** `TF`: names about positions, records, complements and runs that P9.7.2 couldn't read (5,400, with those of P9.7.2) (#129)
- **P9.8** Triangles and arrays (TR)
  - [x] **P9.8.1** `TR-1`: triangle/array indexing engine/table format and batch 1 (**Gate**) (#67)
  - [x] **P9.8.2** Whole-family pass for formulas: `scripts/triangles.py` reads closed forms, sums and recurrences for T(n,k), also from Mathematica, PARI and Maple definitions, into `triangle` rows (#72)
  - [x] **P9.8.3** Whole-family pass for generating functions in one variable: rows, columns, `[x^n]` and Riordan arrays (#75)
  - [x] **P9.8.4** Engine and whole-family pass for generating functions in two variables, and rows of polynomials given by a recurrence (#91)
  - [x] **P9.8.5** Whole-family pass for triangles made from others: matrix products, powers and inverses, mirror images, and differences and sums of rows or columns (#96)
  - [x] **P9.8.6** Engine and whole-family pass for definitions with a helper recurrence, such as `b(n,i,k)` in Maple and Mathematica (#123)
- **P9.9** Partitions (PT), then walks and lattices (WL), then grids and tilings (GT)
  - [x] **P9.9.1** `PT-1`: partition/composition engine and batch 1 (**Gate**) (#66)
  - [x] **P9.9.2** `PT`: what the scripts for power series and formulas can read (5,800 entries state a generating function or a formula) (#82)
  - [x] **P9.9.3** `WL-1`: lattice-walk engine and batch 1 (**Gate**) (#88)
  - [x] **P9.9.4** `WL`: walks within N^2 and N^3 with a given set of steps (3,500) (#98)
  - [x] **P9.9.5** `GT-1`: transfer-matrix/grid-counting engine and batch 1 (**Gate**) (#100)
  - [x] **P9.9.7** `PT`: rules for the parts, as table rows for the engine of P9.9.1 (3,600) (#111)
- **P9.10** Permutations and words (PW), then graphs, trees and other counts (CT)
  - [x] **P9.10.1** `PW-1`: permutation/word engine and batch 1 (**Gate**) (#110)
  - [x] **P9.10.2** `PW`: words and strings with a condition on their letters or substrings, and what the scripts for power series, formulas and transforms can read (1,865) (#118)
- **P9.11** Least and largest (VS), iterations (IT), greedy (GR), cellular automata (CA)
  - [x] **P9.11.1** `VS-1`: value-search engine and batch 1 (**Gate**) (#83)
  - [x] **P9.11.7** `CA-1`: first batch of cellular automata (#48)
  - [x] **P9.11.8** `CA`: table-driven 1D and 2D rules (#56)
  - [x] **P9.11.9** `CA`: 315 more by hand, where several share a rule, then the cutoff (#73)
- [x] **P9.13** Constants (CD) that are slow sums or products with logarithms or roots, such as the sum of log(p)/p^2 over the primes, and zeta at fractions: 238, with their continued fractions (#33, #35)
- [x] **P9.14** Constants (CD) from L-functions and from primes in classes, such as those that are 1 mod 4: 160, with their continued fractions (#35)
- [x] **P9.15** Constants (CD) with derivatives of zeta, such as the Stieltjes and Glaisher-Kinkelin constants: 162, with their continued fractions (#33, #35)

## P10: Polish and launch

- [x] **P10.1** About screen with credits, licenses, snapshot date and what the labels mean (#36)
- [x] **P10.2** Works offline for sequences already opened (#36)
- [x] **P10.3** Accessibility check, and tests in Chromium, WebKit and Firefox (#36)
- [x] **P10.4** README with a screenshot. The code is under the GNU GPL, version 3 (D32) (#36)
- [x] **P10.5** GitHub Actions workflow that builds and deploys to Pages from the branch `prod` (D27). It has to be another job in `prod.yml`, because a push from a workflow starts no others (#36, #39, #57)
- [x] **P10.6** Overhaul the design of the page, so that it has a look of its own (#36)

## P11: Optimization

- [x] **P11.1** `BigInt`: measure which of its operations take the most time in the native sequences, then speed those up. Every result stays the same. That is multiplication: Montgomery multiplication in the NTT, in regular C++, and a separate path for squares, with one transform less. The numbers are in [NOTES.md](../NOTES.md), under "Speed of `BigInt`" (#17, #23)
- [x] **P11.2** Check the speed on Windows too, with the GCC from MSYS2: Fibonacci(4,000,000) went from 490 to 57 ms in a cloud session (#23)
- [x] **P11.4** A benchmark of `BigInt` in this repo that also runs in WebAssembly, because Yosupo only tests normal processors (#23)
- [x] **P11.5** SIMD128 for the web page (#26)
- [x] **P11.6** AVX2 for the command line, chosen when the program starts. Test it on Windows: GCC has a known bug there with AVX data on the stack (#29)
- [x] **P11.7** Tests that compare all versions of the NTT with each other, added together with P11.5 and P11.6 (#29)
- [x] **P11.8** Formulas: go on from the last value, within a sum and from one term of a range to the next. They took about 60% of the time of checking all sequences, and ranges on the page get faster too (#38)
- [x] **P11.9** `check_native`: don't wait for the slowest sequence after every 50, and use more of the cores. All sequences take 20 minutes now, on 4 cores (#42)
- [x] **P11.10** Larger n: raise the largest n of formulas and constants, because most now take far less time there than allowed. Measured on the page too, which is slower. A typical formula goes 1.5 times as far, and a typical constant 2.7 times (#54)
- [x] **P11.11** Continued fractions: Euclid's algorithm in halves (half-GCD), so that its time no longer grows with the square of the length. Fractions in lowest terms use it too (#55)
- [x] **P11.12** Power series: SIMD for the transforms modulo a prime, like in `BigInt` (#55)
- [x] **P11.13** Short numbers in `BigInt`: fewer memory allocations, and faster products below 60 limbs (#55)
- [x] **P11.15** Linear recurrences: add a `list` path for ranges and `check_native`, and faster single-term polynomial squaring/reduction in `src/native/linear_recurrences.cpp` (#89)
- [x] **P11.16** `BigInt` division: lower the Newton cutoff from 500 limbs, avoid redundant full products in `inverse()`, and add a quotient-only path in `src/num/big_integer.hpp` (#90)
- [x] **P11.17** Power series CRT and field setup: subproduct-tree or batched Garner reconstruction and cached prime/root/SIMD tables in `src/native/modular_series.cpp` (#92)
- [x] **P11.18** Power series infinite sums/products and equations: sparse log accumulation in `add_infinite`, fewer redundant zero-checks, and faster `solve` / `zero` in `src/native/generating_functions.cpp` (#94)
- [x] **P11.19** Formulas: binary splitting for rational `sum(...)` expressions and lower loop overhead in `src/native/formulas.cpp` (#99)
- [x] **P11.20** Constants: fast `zeta(2k)`, binary-split odd `zeta` and flat-array Hurwitz `Powers::sum`, and AGM formulas for `Gamma(1/2)`, `Gamma(1/4)`, `Gamma(1/3)` in `src/native/constants.cpp` and `src/native/zeta_functions.cpp` (#101)
- [x] **P11.21** 64-bit factoring and multiplicative sieves: prime-only trial division and `OddModulus` in `pollard_rho` (`src/native/divisors.cpp`), plus a linear-sieve `list` path for multiplicative functions (#104)
- [x] **P11.22** Fast paths for `digit` `map` (64-bit operations without allocations, and the last digit of n! without n!, in `src/native/digit_table.cpp`), conversions between bases in blocks, and SIMD-NTT for convolutions, their inverse, and the binomial and boustrophedon transforms in `src/native/transforms.cpp` (#107)
- [x] **P11.23** Power series products and inverses: SIMD for `multiply_few` and for the sums in `reverse` and `compose`, in `src/native/modular_series.cpp`, and a faster search for the terms that aren't 0 (#109)
- [x] **P11.24** Lists for compiled-in sequences that have none, starting with the 73 slowest (#116)
- [x] **P11.25** One table of primes for all calculations, in `src/native/primes.cpp` (#117)
- [x] **P11.26** Terms of other sequences in formulas: a list as soon as it is clearly quicker than the terms alone, in `src/native/formula_memory.cpp` (#119)
- [x] **P11.30** Full check: puts in the rows that `finish.py` saved, instead of running the steps again (D42) (#124)
- [x] **P11.27** Multiplicative functions: remember primes and terms of other sequences, in `src/native/multiplicative_formulas.cpp` (#120)
- [x] **P11.28** Constants: Bernoulli numbers from a quotient of power series modulo many primes, in `src/native/bernoulli_numbers.cpp` (#121)
- [x] **P11.29** Power series: 8 primes at once with AVX2, and 4 with SIMD128, in `src/num/several_primes.hpp` (#122)
- [x] **P11.33** A faster memory allocator for `check_native`, if the computer has one: mimalloc or jemalloc, in `CMakeLists.txt` (#126)
