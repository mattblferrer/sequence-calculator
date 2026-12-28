# Checklist

The phases in order, from first to last. The next step is the first `[ ]`. The design is in [PLAN.md](PLAN.md), the decisions in [DECISIONS.md](DECISIONS.md).

Legend: `[ ]` to do · `[x]` done · **Gate** = run the tests, summarize what changed, then stop and wait for the developer

A sequence or batch is only done when every term matches the OEIS (D18).

This file has the phases. P7 is phase 7, and P7.4 is its fourth step. IDs never change, so new steps go at the end of a phase. The checklist of every sequence, by family and in batches of 100, is in [families/README.md](families/README.md).

## P1: Numbers and engine

- [x] **P1.1** CMake project with a native build, a sanitizer build and CTest, and a GitHub Actions run
- [x] **P1.2** `AGENTS.md` with the commands, layout and rules from PLAN.md; `CLAUDE.md` containing `@AGENTS.md`
- [x] **P1.3** `BigInt` copied in with its source commit noted, then extended as in PLAN.md, section 3
- [x] **P1.4** `Num`, limits, the engine with its trust labels, and `seqcalc`
- [x] **P1.5** Tests: `BigInt` checked against Python integers on random inputs, 64-bit boundaries, limits, and every failure reason

## P2: Names and terms

- [x] **P2.1** `import_oeis.py` reads a local clone of `oeis/oeisdata`, the official export, and records the commit
- [x] **P2.2** Two runs on the same input give identical files
- [x] **P2.3** `pack_site.py` packs the names and terms of the native sequences for the page

## P3: Checks

- [x] **P3.1** `check_native` checks every native sequence against its published terms on all cores, or a single batch
- [x] **P3.2** It measures how far each one gets in 100 ms, for the ledger

## P4: Web page

- [x] **P4.1** Emscripten build with the exported functions, checked with the same tests as the native build
- [x] **P4.2** Worker, limits, Cancel, on-demand data loading
- [x] **P4.3** Main screen, name search, ranges, big-number display, share links
- [x] **P4.4** Trust labels and all error messages
- [x] **P4.5** Browser tests: a normal calculation, a cancel, a limit, a sequence that isn't available, an `n` below the offset

## P5: Native library

- [x] **P5.1** Registry and the first 19 sequences in PLAN.md, section 5
- [x] **P5.2** Tests from PLAN.md, section 5 for each

## P6: Make room for thousands

- [x] **P6.1** Families defined, and every sequence in one, with a checklist made by `scripts/families.py`
- [x] **P6.2** A registry entry can be one function with parameters from a table. Tried with 25 sums of powers of divisors
- [x] **P6.3** Fast lookup: `find_native` searches a sorted list
- [x] **P6.4** The page says how many sequences it can compute

## P7: Linear recurrences

The first full family, and the test of the whole approach.

- [x] **P7.1** Confirm decision D11, the label
- [x] **P7.2** `recurrences.py` reads the `signature` lines and packs those that fit the published terms, with the `n` they hold from
- [x] **P7.3** Label them proven or not by what the OEIS entry says
- [x] **P7.4** Compare with the b-files too: `fetch_bfiles.py` gets them, and `check_native` fails without them
- [x] **P7.5** An algorithm that reaches large `n` without computing every term before it
- [x] **P7.6** **LR-1 only.** The numbers are in [NOTES.md](../NOTES.md), under "Linear recurrences"

**Gate.** Look at those numbers before doing more.

- [x] **P7.7** LR-81 to LR-372
- [x] **P7.8** Split `names.txt`, so that a search doesn't download the names of all sequences
- [x] **P7.9** Times in the ledger, for short and long recurrences
- [x] **P7.10** For a conjectured recurrence, use another formula that the OEIS states as a fact (D20)
- [x] **P7.11** LR-2 to LR-10
- [x] **P7.12** LR-11 to LR-20
- [x] **P7.13** LR-21 to LR-40
- [x] **P7.14** LR-41 to LR-80
- [x] **P7.15** Tables as CSV files with named columns (D21)

**Gate.** Review the size of the new data before committing it.

## P8: Core sequences and building blocks

- [x] **P8.1** The 164 `core` sequences that weren't native after P5, where a practical algorithm exists. The 13 others are in [NOTES.md](../NOTES.md), under "Core sequences", with the reason
- [x] **P8.2** Sequences that many others build on, such as A010051 (is n prime), A006530 (greatest prime factor), A003415 (arithmetic derivative) and A032742 (largest proper divisor). These are the 102 that at least 100 other entries use, see [NOTES.md](../NOTES.md), under "Building blocks"

**Gate**

## P9: The other families

For each family: write the function, do **one batch**, stop at a gate, then do the rest. Families that work from a table alone come first, because they cover the most for the least work.

- [x] **P9.1** Power series (SR): those whose entry has a generating function that the script can read. P9.16 has the rest
- [x] **P9.2** Multiplicative functions (MU)
- [x] **P9.3** Digits of constants (CD), then continued fractions (CF)
- [x] **P9.4** Formulas (FM), then other recurrences (RC): those whose entry has a formula or a rule that the scripts can read. P9.17 has the rest
- [ ] **P9.5** Divisors and factors (FF), then digit functions (DF)
- [ ] **P9.6** Primes with a property (PS), then numbers with a property (NS)
- [ ] **P9.7** Transforms of other sequences (TF), once most of the sequences they need are native
- [ ] **P9.8** Triangles and arrays (TR)
- [ ] **P9.9** Partitions (PT), then walks and lattices (WL), then grids and tilings (GT)
- [ ] **P9.10** Permutations and words (PW), then graphs, trees and other counts (CT)
- [ ] **P9.11** Least and largest (VS), iterations (IT), greedy (GR), cellular automata (CA)
- [ ] **P9.12** Unsorted (UN): move each one to a family
- [x] **P9.13** Constants (CD) that are slow sums or products with logarithms or roots, such as the sum of log(p)/p^2 over the primes, and zeta at fractions: 238, with their continued fractions
- [x] **P9.14** Constants (CD) from L-functions and from primes in classes, such as those that are 1 mod 4: 160, with their continued fractions
- [x] **P9.15** Constants (CD) with derivatives of zeta, such as the Stieltjes and Glaisher-Kinkelin constants: 162, with their continued fractions
- [ ] **P9.16** The about 5,400 power series that P9.1 left out. Many need new algorithms, such as theta series of any quadratic form, McKay-Thompson series, and systems of equations with several unknown series. See [NOTES.md](../NOTES.md), under "All batches"
- [ ] **P9.17** The about 9,500 formulas and 2,030 recurrences that P9.4 left out. Many need rules or formulas that the scripts can't read yet, and others need prime factors of numbers above 2^63. See [NOTES.md](../NOTES.md), under "FM-2 to FM-187" and "Other recurrences"

**Gate** after the first batch of each family, and after each family.

## P10: Polish and launch

It doesn't depend on P6 to P9, so it can move up (decision D12).

- [x] **P10.1** About screen with credits, licenses, snapshot date and what the labels mean
- [x] **P10.2** Works offline for sequences already opened
- [x] **P10.3** Accessibility check, and tests in Chromium, WebKit and Firefox
- [x] **P10.4** README with a screenshot. The code is under the GNU GPL, version 3 (D32)
- [ ] **P10.5** GitHub Actions workflow that builds and deploys to Pages from the branch `prod` (D27). It has to be another job in `prod.yml`, because a push from a workflow starts no others
- [x] **P10.6** Overhaul the design of the page, so that it has a look of its own

**Gate.** The developer makes the repo public and turns on Pages. Before that, check the whole history for anything that shouldn't be public.

## P11: Optimization

It doesn't depend on the other phases, so it can be done at any time.

- [x] **P11.1** `BigInt`: measure which of its operations take the most time in the native sequences, then speed those up. Every result stays the same. That is multiplication: Montgomery multiplication in the NTT, in regular C++, and a separate path for squares, with one transform less. The numbers are in [NOTES.md](../NOTES.md), under "Speed of `BigInt`"

**Gate.** Look at the measurements before changing any code.

- [x] **P11.2** Check the speed on Windows too, with the GCC from MSYS2: Fibonacci(4,000,000) went from 490 to 57 ms in a cloud session
- [ ] **P11.3** Copy the new NTT to `big_integer.cpp` in the competitive programming library, and submit it to Yosupo: multiplication and division of big integers, decimal and hexadecimal
- [x] **P11.4** A benchmark of `BigInt` in this repo that also runs in WebAssembly, because Yosupo only tests normal processors
- [x] **P11.5** SIMD128 for the web page
- [x] **P11.6** AVX2 for the command line, chosen when the program starts. Test it on Windows: GCC has a known bug there with AVX data on the stack
- [x] **P11.7** Tests that compare all versions of the NTT with each other, added together with P11.5 and P11.6

What to speed up next, the most useful first. The measurements are in [NOTES.md](../NOTES.md), under "What to speed up next".

- [x] **P11.8** Formulas: go on from the last value, within a sum and from one term of a range to the next. They took about 60% of the time of checking all sequences, and ranges on the page get faster too
- [x] **P11.9** `check_native`: don't wait for the slowest sequence after every 50, and use more of the cores. All sequences take 20 minutes now, on 4 cores
- [x] **P11.10** Larger n: raise the largest n of formulas and constants, because most now take far less time there than allowed. Measured on the page too, which is slower. A typical formula goes 1.5 times as far, and a typical constant 2.7 times
- [x] **P11.11** Continued fractions: Euclid's algorithm in halves (half-GCD), so that its time no longer grows with the square of the length. Fractions in lowest terms use it too
- [x] **P11.12** Power series: SIMD for the transforms modulo a prime, like in `BigInt`
- [x] **P11.13** Short numbers in `BigInt`: fewer memory allocations, and faster products below 60 limbs
- [ ] **P11.14** Time all native sequences again for the ledger, after the steps above: most of its times are from before P11.1

## Later

- Published terms for sequences that have no algorithm yet
- Identify a sequence from its first terms
