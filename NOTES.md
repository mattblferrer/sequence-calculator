# Notes on Phases 1 to 9

Decisions made while building that aren't in `docs/PLAN.md`, problems, and things worth a look.

Those about one family of sequences are in `docs/notes/`, in a file with its code, such as `docs/notes/LR.md` for linear
recurrences. This file has the rest.

## Numbers and engine

- **Installed outside the repo:** Emscripten 7.0.5 in `$HOME\emsdk`, and a shallow clone in
  `$HOME\GitHub\oeisdata`. Inside the repo, `.venv` (ignored by Git) has CMake, Ninja and Playwright.
- **`BigInt` changes** are all marked `changed:` in `src/num/big_integer.hpp`. A `long long` operand that is too large
  for the fast path now takes the slow path by itself instead of overflowing.
- **The NTT tables** were `static`, so two threads multiplying at once would have corrupted each other. They are now built
  once and shared. At first they were `thread_local`, but on MinGW that crashed now and then when a thread ended, because
  it frees their memory before it destroys them. `test_threads` covers it.
- **`BigInt +=`** adds in place, which made partitions about 3.5 times faster (n = 60,000) and Bell numbers about 2 times
  (n = 1,000).
- **`using namespace std`** stays in the `BigInt` header, as in the developer's templates, so the whole project uses it.
- **Sanitizers** don't exist for MinGW, so that build runs in WSL or on GitHub Actions. It passes in WSL.
  At most 4 of its tests run at once. Each needs up to 2 GB, and 33 at once used up the memory of the computers at GitHub.
- Some functions in `src/num/big_math.hpp`, such as `big_gcd`, `big_root` and `bitwise`, have no caller yet. They are
  tested, and meant for later families.

## Speed of `BigInt`

Measured for P11.1 on 2026-12-26, in a cloud session with GCC 13, by timing each operation in a copy of the source. The
sample has 1,193 sequences at the n of the ledger: all outside of LR, CD and MU, and 300 random ones from each of those.

- **Multiplication took 75% of the time:** 95% in LR and 96% in CD, but nothing in MU. Nearly all of that was in
  products where both numbers have more than 60 limbs, so that it uses the NTT. Division by a `BigInt` took 0.1%,
  apart from the multiplications in it, and all other operations together 6%.
- **The NTT now uses Montgomery multiplication**, instead of `%`, and squares need one transform less. The sample
  takes 7.7 s instead of 19.4 s: LR is 5.1 times faster, CD 4.4 times, and CT and FM about 2 times. MU, primes and
  searches don't multiply long numbers, so they stay the same. The times in the ledger are from before this.
- **The old NTT was 2 to 3 times slower with `-O3`** than with `-O2`, from about 140 limbs on. `-O2` for everything
  would have made SR and MU slower, by about a quarter. The new one had a similar problem, but only for squares:
  in `bench_bigint`, GCC 13 turned the comparison in `NTT::add` into a jump, which made them 4 times slower. `seqcalc`
  didn't have it, and neither did the benchmark on Windows. `min` avoids it, and makes other products 3 to 5% slower.
  `reduce_once` has the same comparison, but `min` only makes it slower there.
- **Windows gains as much** (P11.2), with GCC 16.2 from MSYS2 in GitHub Actions: Fibonacci(4,000,000) takes 60 ms
  instead of 473. From 9,000 digits on, products are 5.5 to 6.8 times faster, and squares 7.4 to 9.4 times.
- **In WebAssembly** (P11.4), products are 1.5 to 2.0 times faster from 549 digits on, squares 1.4 to 2.9 times, and
  Fibonacci(4,000,000) 2.2 times. `scripts/benchmark.py` measures all of this again.
- **The switch to the NTT at 60 limbs stays.** The two methods now break even at 64 to 100 limbs natively, and at
  about 60 in WebAssembly. `big_mul` in `big_math.cpp` counts the work with the same number, so change both together.
- **Tried, and slower:** two levels of the NTT at once (radix 4), natively and in WebAssembly.
- **SIMD128 makes the page faster again** (P11.5), measured in Node.js: products and squares are 1.6 to 2.0
  times faster than with the regular NTT, from 549 digits on, and Fibonacci(4,000,000) 1.9 times. Whole calculations in
  `seqcalc`, such as 100,000 digits of pi, are about 1.5 to 1.7 times faster. What was needed:
  - Clang replaces the fast product of two 32-bit numbers with a slow 64-bit one if it knows that a factor is constant.
    With that, SIMD only gained 15%.
  - Products with roots use Shoup's method instead of Montgomery reduction. That was 1.3 times faster.
  - `-msimd128` for the whole program made the regular NTT 13% slower, and other sequences no faster.
- **The page needs a browser with SIMD128:** Chrome 95, Firefox 100 or Safari 16.4 (March 2023). Before, Safari 15.2
  was enough. Older ones can't load the calculator, and the page says so. A second build without SIMD would
  fix that. The developer decided to leave it out for now.
- **AVX2 makes the command line faster again** (P11.6): products and squares are 2.3 to 2.7 times faster than with the
  regular NTT, from 900 to 90,000 digits, and Fibonacci(4,000,000) 2.2 times. Whole calculations are 1.5 to 1.9 times
  faster.
  - `ntt_simd.hpp` has the algorithm for both SIMD128 and AVX2, and `lanes_*.hpp` the instructions.
  - `seqcalc` asks the processor once if it has AVX2. Without it, it uses the regular NTT, which was tested in an
    emulator (`qemu-x86_64 -cpu Nehalem`). No other function has AVX instructions.
  - **On Windows**, `test_num` passes with GCC 16.2 from MSYS2, and Fibonacci(4,000,000) takes 25 ms, instead of 533
    with the old NTT. GCC bug 54412 can make AVX programs crash there, so `CMakeLists.txt` has an option against it. It
    is a precaution: it never crashed, and the cross compiler of Ubuntu avoids those instructions even without it.
- **Newton's division** was used from 500 limbs in the divisor and 150 in the quotient on, instead of 800 and 200,
  because SIMD makes its products faster. P11.16 changed it again, see "Division".
- **The switch to the NTT at 60 limbs** could be a bit earlier with AVX2: at 61 limbs, it is already 1.4 times faster.
- **The full check barely gets faster**, because it spends its time on adding and copying small numbers. That would be a
  separate task.

## Division

P11.16 rewrote Newton's division in `big_integer.hpp`. It is used from 33 limbs in the divisor and the quotient on.

- **Shorter transforms:** in x - q d, everything above the length of d cancels. So the product is only calculated mod
  BASE^n - 1, with transforms of half the length. A transform that is used again is kept.
- **Blocks:** the quotient is calculated in blocks, like in long division, so the inverse only has to be as long as one
  block. `blocks_for` counts what each number of blocks costs. That matters most just above a power of 2. Measured
  against all other numbers of blocks for 24 pairs of lengths, its choice was the best or up to 10% slower for 21 of
  them, and 33% slower for the worst, 200 by 200 limbs.
- **Only the quotient:** `/` leaves out the limbs of the divisor that can't matter. It calculates one more limb of the
  quotient, and only needs the remainder if that one is within 10 of 0 or BASE. That is always so if there is no
  remainder, so then `/` can take as long as `divmod`.
- **Long divisor, short quotient:** the same way is faster there for short numbers too, for `/` from 10 limbs more than
  the quotient on, and for the remainder from 20.
- **How much faster,** with AVX2, by limbs of the divisor and the quotient. Without it, it is about the same:

  | Limbs | `/` in us | times faster | `%` in us | times faster |
  |---|---|---|---|---|
  | 40, 40 | 3.3 | 1.5 | 4.3 | 1.2 |
  | 100, 100 | 8.8 | 3.1 | 12.6 | 2.2 |
  | 300, 300 | 48 | 4.9 | 64 | 3.7 |
  | 1000, 1000 | 144 | 3.4 | 176 | 2.8 |
  | 12000, 12000 | 2555 | 4.1 | 3171 | 3.3 |
  | 1000, 40 | 3.5 | 32 | 17.6 | 6.5 |
  | 500, 5000 | 445 | 14 | 538 | 12 |

- **From 100 limbs on, `/` takes 2.3 to 2.7 times as long as a product** of numbers as long as the divisor. Before, that
  was 6 to 25 times.
- **What is left:** below 33 limbs, Knuth's algorithm takes about 6 times as long as a product, because it divides by
  BASE after every step. And if the divisor is far longer than a quotient of more than 100 limbs, most of the time goes
  into one product of very different lengths for the remainder. Cutting the longer factor into pieces would help all
  products like that.

## What to speed up next

Measured for P11.8 to P11.14 on 2026-12-27, in a cloud session with 4 cores and AVX2, on random samples of 15 to 400
sequences for each family. So the numbers are estimates. The 18,565 power series of P9.1 weren't in the tables yet.

- **Checking all sequences** took about 1.5 hours of the full check, with the times of the new ones. Of the processor time
  for checking, formulas (FM) take about 60%, although they are 15% of the sequences: about 120 minutes, against 40 for LR
  and 17 for CD. Each term is calculated alone, so a sum over k = 1..n starts again for every n. CD, CF and most of SR
  calculate all terms at once. On the page, ranges have the same problem: A000172, from 1000 to 1200, takes 3.2 seconds.
  P11.8 changed this, see `docs/notes/FM.md`.
- **`check_native` doesn't keep its threads busy.** It uses all cores but two, so 2 of 4 here, and those worked for only
  1.1 to 1.7 of 2 cores, because it waits for the slowest sequence after every 50. Since P11.9, each thread takes the next
  piece of any open sequence, and opens another if there is none, on all cores. The same 900 sequences take 22 seconds
  instead of 60. All 61,983 took 20 minutes, with 3.8 of 4 cores busy and at most 0.9 GB of memory.
- **Timing new sequences for the ledger stays one at a time**, about 0.1 seconds each. With two at once, it took half as
  long, but in two of three runs most times were about 1.5 times as long.
- **The largest n is often too careful.** There, formulas take 0.1 seconds in the median and constants 0.4, with a limit
  of 10. But some are close to it: the slowest took 6.7 and 8.6 seconds. So one factor for all of them won't work.
  P11.10 raised it, see "Larger n".
- **Continued fractions and GCDs** (P11.11): 47% of continued fraction time was in Euclid's algorithm, and 14% of formulas
  below n = 1,000 in greatest common divisors. `euclid_quotients` got half-GCD in P9.3; P11.11 also gave it to `big_gcd`
  (Moeller's guarded half-GCD without building a quotient list) and rational reconstruction (`euclid_half` in
  `modular_series.cpp`), skipped matrix-matrix products at the top level, multiplied only by the lower limbs when updating
  from recursive calls, and raised the split cutoff to 400 limbs. On 4 cores with AVX2, `big_gcd` is 3.0 times faster at
  3,000 limbs (34 vs 98 ms) and 7.6 times faster at 10,000 limbs (132 vs 1,007 ms); `euclid_quotients` is 1.2 to 1.5 times
  faster from 120 to 10,000 limbs. Later, unrolled 63-bit unsigned Lehmer steps (with a `4 * 10^9` bound), single-pass
  in-place updates of numbers and half-GCD matrices, a compact 64-bit quotient buffer without recursive copies (lowering
  the split cutoff to 120 limbs), and `euclid_length` for length-only sequences cut `check_native --only A070986` from
  65.5 s (past the 60 s limit on a 2.3 GHz CPU) to 28.6 s.
- **Power series** (P11.12): 28% was in the transforms modulo a runtime prime, in regular C++. `DynamicSimdNTT` in
  `ntt_simd.hpp` runs the same AVX2 / SIMD128 Shoup transforms directly on `Field`'s Montgomery residues, with lazy
  per-level root tables, SIMD pointwise multiplication, and one transform less for squares. On AVX2, transforms and series
  products at lengths 256 to 65,536 are 4.3 to 6.9 times faster (and the large-series test `series_5` drops from 28.2 to
  13.3 s).
- **Short numbers** (P11.13): in constants below n = 1,000, products below 60 limbs took 28% of the time and memory
  allocations another 14%. `BigIntBase` now stores up to 8 limbs (72 decimal digits) inline in `Limbs` without heap
  allocation, does `-=` and `/=` in place, computes `mod_small` without allocating a quotient, uses stack buffers for
  small Knuth D divisions, and multiplies short numbers by columns with four 64-bit accumulators and a dedicated squaring
  path (raising the NTT cutoff from 60 to 100 limbs, in `tick_product` too). Products of 16 to 60 limbs are 1.4 to 3.5
  times faster, squares 1.8 to 4.2 times, and 1 to 4 limb additions 1.7 times; `benchmark.py` shows 1.5 to 2.2 times
  faster products and squares at 180 to 900 digits, with no regression at larger sizes (`mul_ntt` is kept out-of-line so
  GCC doesn't inline it into cold callers like `main` and replace `/ BASE` with `divq`).
- **The ledger is out of date:** in 29 of 40 of those constants, the largest n in 100 ms is 10 times larger now. Timing all
  sequences again takes about 4 hours, one at a time, so do it once, at the end.
- **Not worth it now:** LR, whose time only grows in proportion to n, and MU, where a term takes 0.02 ms in the median.

Measured again for P11.15 to P11.22 on 2026-12-30 on 100,840 native sequences (commit `b432963`, 4 cores with AVX2),
using 200-sequence random samples per table kind for `check_native`, 40-sequence samples for 100 ms reach (`--time`),
80-to-100-sequence sub-category drilldowns, and `scripts/benchmark.py`. Now that power series, digits, automata, and
new tables are included and formulas/constants got faster, the bottlenecks shifted:

- **Power series (`series`, 18,595 sequences) now take 33.3% of `check_native` time**, with median and P10 100 ms reach
  both at `n = 97`. By sub-category, `sum`/`product` (4,438 sequences) take 46% of `series` time (20.1 s per 80
  sequences), `elementary` (5,762) 19% (6.4 s/80), `solve` (3,715) 19% (9.7 s/80), `rational`/`alg` (2,844) 6%,
  `reverse` (1,435) 5%, `zero` (145) 3.3% (0.55 s/sequence), and `compose` (71) 1% (0.36 s/sequence). The hot spots are
  quadratic `O(N * P^2)` Garner CRT reconstruction (`Primes::digit` and `from_digits`) and per-call `Field` table
  rebuilds in `src/native/modular_series.cpp` (P11.17), plus per-term `Series` allocations and `log_of` calls in
  `add_infinite` and quadratic `solve_in_steps` / `solve_by_testing` / `solve_term_by_term` in
  `src/native/generating_functions.cpp` (P11.18). P11.17 changed the first two, see "Power series modulo primes", and
  P11.18 the others, see "Equations, one coefficient after the other".
- **Linear recurrences (`recurrence`, 37,117 sequences) take 20.2% of `check_native` time**: order <= 5 (23,015
  sequences) takes an estimated 726 s, order 6 to 15 (11,278) 510 s, and order > 15 (2,824) 113 s. `read_linear_recurrence`
  in `src/native/linear_recurrences.cpp` had no `list` callback, so ranges and `check_native` recomputed `power_of_x(n/2)`
  from scratch for every single term; `squared` and `reduce` also used naive `O(k^2)` `Num` arithmetic (P11.15). P11.15
  added a `list` path (fast 128-bit integer loop + `k`-element `BigInt` ring buffer with a ~200 MB limb cap, plus
  optional-`largest` guards in `engine.cpp` and `formula_memory.cpp`) and rewrote `power_of_x` / `squared` / `reduce` on
  `BigInt` directly with pre-parsed sparse coefficients, fused `x`-shift, deferred doubling in schoolbook squaring, and
  signed Kronecker substitution into a single `BigInt` NTT square for larger orders and limbs. On 200 recurrences with
  b-files, `check_native` compute time dropped ~5x (12.70 s -> 9.07 s wall time including ~8.2 s table load; all 1,024
  local recurrences took 11.26 s total); ranges `0..5000` sped up 2.7x to 6.8x (`A000073` 248 -> 74 ms, `A000078` 399 ->
  84 ms, `A001045` 204 -> 94 ms); and single-term queries at `n = 10^6` sped up 1.6x to 1.8x at orders 10–15 (`A001873`
  164 -> 115 ms, `A017846` 163 -> 104 ms).
- **`BigInt` division lags behind multiplication by 6 to 25 times** in `scripts/benchmark.py` (`src/num/big_integer.hpp`).
  At 4,500 digits (500 limbs), `divide` takes 0.5904 ms vs 0.0234 ms for `multiply` (25x slower), and is slower than at
  9,000 digits (0.4159 ms) because `divmod` still uses the pre-P11 Knuth-D cutoff `m <= 500 || n - m + 1 <= 150`. At
  90,000 to 495,000 digits, `divide` takes 6.71 to 39.15 ms vs 1.07 to 4.36 ms for `multiply` (6.3 to 9.0x slower)
  because `inverse()` performs three full products per Newton step and `operator/` always computes the remainder (P11.16).
  P11.16 changed this, see "Division".
- **Formulas (`formula`, 15,135 sequences, plus 5,160 new FF formulas) take 14.3% of `check_native` time**, with median
  100 ms reach `n = 9,997` and P10 `n = 97`. Within `formula`, `sum`/`product` (3,620 sequences) take 37% of the time,
  `recurrence a(...)` (3,921) 32%, and other closed forms (4,696) 20%. Rational sums in `src/native/formulas.cpp` do a
  `make_fraction` (`BigInt::divmod` / GCD) on every term instead of binary splitting (P11.19). P11.19 changed this, see
  "Sums and products in formulas".
- **Constants (`constant`, 11,629 sequences, 13.6%) and continued fractions (`fraction`, 1,519 sequences, 2.6%) take
  16.2% combined**, with median 100 ms reach `n = 9,997` and P10 `n = 997`. `zeta`/`L`-functions (360 sequences) take
  43.9 s per 100 sequences (10x slower per sequence, due to `O(D^2)` Borwein loops in `constants.cpp` and `std::map`
  lookups in `Powers::sum` in `zeta_functions.cpp`), and `gamma`/`Gamma` (1,151 sequences) take 11.5 s per 100 sequences
  (incomplete gamma series with about `6.26 * D` terms even for `Gamma(1/2)`, `Gamma(1/4)`, `Gamma(1/3)`) (P11.20).
  P11.20 changed all three, see "Zeta and Gamma".
- **Remaining families (`triangle` 4.8%, `compiled-in` 4.1%, `digit` 3.1%, `multiplicative` 2.6%, `automaton` 1.2%,
  `transform` 0.2%, `prime` 0.1%)** have two concentrated bottlenecks plus one upcoming one: `digit` `map` (310 sequences)
  accounts for ~47.6 s of ~55 s in `digit` due to per-term `std::vector<long long>` allocations in
  `src/native/digit_table.cpp`; `multiplicative` (2,856 sequences) has no linear-sieve `list` path and `factorize` in
  `src/native/divisors.cpp` trial-divides composite numbers up to 99 and uses 128-bit `% n` in `pollard_rho` (P11.21);
  and `src/native/transforms.cpp` uses `O(N^2)` schoolbook `convolution`, `inverse_convolution`, and `binomial_transform`
  ahead of the 3,600+ sequences planned in `P9.7.2` (P11.22). Both are done, see "Factoring and multiplicative
  functions" and "Digits and transforms of sequences".

Measured again for P11.24 to P11.29 on 2027-01-01, on `main` with P11.22 and P11.23 (#107 and #109), on 4 cores with AVX2.
The sample has 2,000 formulas, and up to 400 sequences of every other kind: 5,741 in total. The prototypes of P11.25 to
P11.27 ran on the same sample, and every term still matched.

- **A few sequences take most of the time.** The slowest 1% take about 70% of the processor time of `check_native`, and the
  slowest 5% about 91%. The median is 0.1 to 5 ms for every kind. So the shares are rough: power series 31%, formulas 29%
  (give or take half of that), constants 20%, compiled-in sequences 7%, and everything else less than 5% each.
- **Compiled-in sequences without a list** (P11.24): 1,243 have none, so a range calculates each term alone. Estimated from
  five terms of each, 0..1000, or up to the largest n if that is smaller, takes more than 10 seconds for 41 of them, and 1
  to 10 seconds for 32. The engine for power series already gives the same terms: 0..1000 takes 0.04 instead of 15.1
  seconds for the Bell numbers A000110, from `exp(exp(x)-1)`, and 0.03 instead of more than 30 for the Fubini numbers
  A000670, from `1/(2-exp(x))`. For the superfactorials A000178, one product after the other takes 0.9 instead of 10.6
  seconds up to 800. Some have no quick list, such as the partitions into non-integral powers and the counts of matrices.
  P11.24 added lists for the others, see "Lists for compiled-in sequences".
- **Loading the tables** (P11.25): 58% of it was `primes_up_to`, because every constant with a sum over primes makes its own
  sieve when its row is read. With one shared table, all tables take 1.1 instead of 3.1 seconds, and 1.2 instead of 3.7 in
  WebAssembly. Opening a sequence on the page reads one file: that of A382000 to A382999 takes 17 instead of 441 ms there.
  `limits.work()` must still count as if the table was new, because it must not depend on what ran before.
  This is done, see "One table of primes".
- **Terms of other sequences in formulas** (P11.26): `OtherTerms` makes a list after more than 8 terms, but only if it was
  asked for at least 1/32 of the index, or after more than 2 if `slow_alone` is set. That isn't set for 48 compiled-in
  sequences where one term takes at least a quarter of the time of the list. The prototype tries a list when the single terms
  took a certain amount of work, and allows it twice that work. Checking A064741, which needs the EKG sequence A064413, took
  0.3 instead of 76 seconds. But A250474 from 5000 to 5200 took 6.6 instead of 4.6, because it tried lists in vain.
  This is done, see "Lists for terms of other sequences in formulas".
- **Multiplicative functions** (P11.27): `primes_with` goes through all primes again for each one, and `term` calculates
  each term of another sequence alone. With both remembered, checking A389081 takes 0.03 instead of 5.6 seconds, and
  A387133 0.09 instead of 6.0. This is done, see "What multiplicative functions remember".
- **Zeta functions** (P11.28): `tangent_numbers` is 15% of the time of constants. It takes 0.75 seconds for 1,000 numbers
  and 6.8 for 2,000. A reciprocal of a power series whose coefficients are packed into one `BigInt` would take about 3
  products of that length, so 3 to 10 times less. That is only an estimate from timing such a product.
  This is done in another way, see "Bernoulli numbers".
- **Power series** (P11.29): about 32% of their time is in loops that take one number at a time, 28% in those with SIMD, and
  9% in memory allocations. So this can save a third at most, and it is the largest change of the six.
  This is done, see "Power series modulo several primes at a time".
- **`BigInt`** isn't a bottleneck anymore: from 180 to 495,000 digits, `/` takes 2.3 to 6.5 times as long as `*`.

Where to make each of these changes, and what it must keep:

- **P11.24:** use the engine for power series where there is a generating function, and start with the 73 sequences that
  take more than a second for 0..1000.
- **P11.27:** remember the primes of each residue class, and the terms of other sequences, from one prime to the next, in
  `src/native/multiplicative_formulas.cpp`.

## What takes the time of the full check

Measured for P11.30 to P11.33 on 2027-01-01, on 4 cores. `check_native` isn't the slowest part anymore.

| Part | Time |
|---|---|
| The steps of the branches merged until then, which make rows of the tables | at least 11 hours: almost 6 for NS, 2 for TF, 1.5 for FF, over 1 for PT, and about half an hour each for PS and TR, as their pull requests say |
| Timing up to 40,000 new sequences for the ledger | about 1 hour |
| `check_native` | about 22 minutes for 100,840 sequences, estimated from 1,788 of them, and more for the new ones |
| Checksums of the b-files | a few minutes |
| The other tests | 2 minutes |

- **The steps only repeat what `finish.py` did** (P11.30). It makes the rows of a branch, checks them, and undoes them. Saved
  rows can go straight into the tables: as a test, 40,000 rows were taken out and put back in 0.7 seconds, and all files
  were the same as before. These rows have 2.7 MB, or 0.8 MB compressed.
- **Timing four sequences at once** (P11.31) takes 11 instead of 31 seconds for 300 of them. 298 get the same n, and in the
  median, the times are 1% longer, with 80% of them between 1% shorter and 6% longer. That was different in the
  measurements for P11.9, where two at once made most times 1.5 times as long, so compare them again on the computer that
  times all of them. No script calculates with these times.
- **Checksums** (P11.32): `fetch_bfiles.py` reads every b-file of a family again each time. That takes 42 seconds for SR and
  67 for LR if the files aren't in memory yet, and 6 for SR if they are.
- **The memory allocator** (P11.33, done): CMake links `check_native` with mimalloc or jemalloc if the computer has one.
  1,585 sequences gave the same output with each of them and with the one of the system. Times vary by 20% from run to run
  in a cloud session, so two builds ran at the same time on two cores each, then swapped, with 793 of them and 4 pairs
  each: with mimalloc, `check_native` took 12% less processor time on average, and less in all 4 pairs, and with jemalloc 2%
  less, and less in 3 of 4. So mimalloc is preferred. The times in the ledger come from `check_native` too, so they can be slightly shorter
  than those of `seqcalc`, which keeps the allocator of the system. On Windows nothing changes: the programs are static
  there, and linking one of these wouldn't replace `malloc`.
- **One table of primes** (P11.25) also helps here, because it takes 2 of the 3 seconds that a program needs to load all
  tables, and the full check starts many of them. This is done.
- **Tried, and no clear difference:** a build of `check_native` with a profile (`-fprofile-use`), made from 250 other sequences.
- **Not a good idea:** to leave out sequences that didn't change. A change to shared code can break any of them, and D18 and
  D26 say that all are checked.

What each of these changes has to do:

- **P11.34 to P11.36:** the steps that were merged before P11.30 have no saved rows, so they have to run once more, with
  `finish.py` and the names of their files. Several sessions can each do some of them. See "Saved rows" below.
- **P11.31:** in `families.py`. Do it before P11.14, which times all sequences.
- **P11.32:** remember the size and date of every b-file with the right checksum, and only read those again where one of
  them changed.

### Saved rows

P11.30 is done, see D42. `finish.py` saves the rows that the steps of a branch changed in a file such as
`docs/to_finish/mu-2.csv`, and `full_check.py` puts them into the tables.

- **Tried with the steps of NS-1 and VS-1:** the saved rows give exactly the same files as running the steps again.
- **The order is that of the merges.** Before, it was that of the names of the files. Some steps need others before them,
  such as those of TF, which use the terms of other families. A branch can only know what was merged before it.
- **`finish.py` first puts in the rows of what was merged before.** So the steps of a branch see the same tables as in the
  full check, and can use the sequences that are new there. It warns about branches without saved rows.
- **`families.py` still runs,** because all branches would conflict in the ledger. If steps change anything else, such as
  the published terms, no rows are saved, and the full check runs all of them.
- **A branch stays unchecked if its saved rows change** after the quick check, just like for the code.
- **Steps that are merged already:** the same step, such as `formulas.py ... FF`, is in several files. In one run of
  `finish.py`, it only runs once, so name these files together. TF needs the rows of FF, PS and TR, so save those first or
  name all of them at once.

### The work of perfect powers

**`perfect_power` doesn't count its work (P11.37).** In the full check after #117, `transforms.py ... TF` waited more than
an hour for one sequence. A stack trace showed `fit_formula` in `find_largest`, for a formula with a sum that needs
A001597. Each term lists the perfect powers again in `perfect_power` (`src/native/number_searches.cpp`), and
`nth_by_count` doesn't charge `Limits` for that, so the limit on the work stops the search much too late. It did finish.
Which sequence it was isn't known.

## Power series modulo primes

P11.17 changed what `modular_series.cpp` does around the series themselves: the tables for each prime, and the whole
numbers from the remainders.

- **The tables stay** for later calculations, in all threads, up to 64 MB. Each calculation starts with the same primes, so
  if there is no more room, those that were there first stay. The tables for other lengths go first. New tables are
  faster to make too, because only the longest list of roots and one inverse are calculated, and the rest follows from them.
- **The work is counted as if the tables were new,** because `limits.work()` must not depend on what ran before.
- **The next digit of a number** (Garner's algorithm) is a sum over its earlier digits with weights that are the same for
  all numbers. So SIMD adds up 16 numbers at a time, and only divides at the end. This is still quadratic, but it is now
  a small part of the time, so a method with remainder trees wasn't worth it.
- **The number from its digits:** 32 digits at a time are added up, each times the product of the primes before it, and
  then two parts are put together at a time. All numbers share these products.
- **Measured** on 2026-12-31, on 4 cores with AVX2. Without the series themselves, 500 numbers of up to 1,500 digits take
  4.4 instead of 19 ms, and 3,000 numbers of up to 18,000 digits 1.5 instead of 14.7 s. In a random sample of 142 power
  series, at the last n of their b-files, the typical one takes 20% less time and all together 10% less. All terms are the
  same.
- **What takes the time now,** in the shorter ones of that sample: the transforms about 30%, `multiply_few` 15%, `reverse`
  6%, and the numbers from the remainders below 1%. P11.18 and P11.23 changed that.

P11.23 uses SIMD for the loops of `modular_series.cpp` that still took one number at a time.

- **Products with few terms and `compose`** add a multiple of one list to another: `add_multiple` in `ntt_simd.hpp`. The
  factor is the same for the whole list, so its quotient is calculated once, as for the roots of the transforms.
- **The sums in `reverse`** are the same as for short products, so they use `reversed_products`.
- **Looking for the terms that aren't 0** took as long as multiplying by them. Now `few_terms` skips 16 zeros at a time.
- **Measured** on 2027-01-01 with AVX2, and in WebAssembly with Node.js. All terms and the counted work are the same. The
  first table has random samples at the last n of their b-files, without those that take longer than 1 second, or 0.4
  seconds in the last row.

  | Sample | Before | After |
  |---|---|---|
  | 47 `reverse` | 4.4 s | 2.8 s |
  | 56 `compose` | 5.4 s | 4.7 s |
  | 320 power series of all kinds | 11.4 s | 10.5 s |

  | 1,000 coefficients, in microseconds | Before | After | Web before | Web after |
  |---|---|---|---|---|
  | times 1 + 3x | 1.6 | 0.6 | 3.3 | 2.1 |
  | times 8 terms | 7.9 | 1.7 | 13.8 | 6.2 |
  | `reverse` | 1,337 | 794 | 2,023 | 1,394 |
  | `compose` | 1,706 | 900 | 2,647 | 1,874 |

- **What is left:** the transforms, 57% of the time of `reverse`. It and `compose` multiply by the same series again and
  again, and transform it each time. Keeping that transform would save up to a third of them. Powers of a series with few
  terms (`power`) still take one number at a time, and are about 6% of the time of the 320 power series.

## Power series modulo several primes at a time

P11.29 calculates power series modulo four or eight primes at once. A number is then a `Several<4>` or `Several<8>`
(`src/num/several_primes.hpp`), with one residue for each prime. So SIMD also helps in loops where each number depends on
the one before it: a long division by a polynomial is 4 to 9 times as fast, and the more terms it has, the more.

- **The algorithms are the same.** Those in `modular_series.cpp`, `online_series.cpp` and `generating_functions.cpp` are
  templates for a `Field`, with one prime, or a `SeveralField`. Both have functions for the loops over lists. WebAssembly
  only has four primes at a time, because its SIMD has four numbers.
- **Transforms gain little,** because SIMD was fast there for one prime too: eight primes take as long as 5 to 7 single
  ones, and four as long as eight. A recurrence with eight primes takes as long as 1.5 to 3 single ones.
- **How many primes to use** is a guess, because how many are needed only shows at the end. Every number needs at least
  four. So short series start with four at once, and those with more than 1,100 coefficients with four single ones. Then
  the share of numbers that are complete says about how many primes are left: eight are used at once if that is at least
  three, and otherwise one after the other. That was the best of about 100 rules for 643 sequences. A rule that also
  looked at the share of the transforms was only 1% better. Groups always start at the same primes, so that their tables
  can be used again. In WebAssembly, transforms with four primes take as long as 4 to 5 single ones, so they are never
  better. There, the first prime is alone, and then four are used at once if less than 70% of its work was for transforms.
- **The primes, the terms and the counted work are the same as with one prime at a time,** because `limits.work()` must
  not depend on the computer. So the work of eight primes counts for one, and again for each of the others that is used.
  What only the first prime needs, the terms of other sequences, counts once (`Remainders::shared_work`). There is one
  exception that doesn't matter: a coefficient that is 0 modulo only one of the primes, by chance, can change which method
  is used there, by a few ticks.
- **Square roots** only exist modulo half of the primes. Now the first prime that is refused says which root it was, and
  later primes are tested for that before the calculation. What a refused prime took doesn't count as work anymore.
  Otherwise, it would depend on how many were used at once. So the counted work is less for sequences with roots, such as
  A116637.
- **Dividing by a number that is 0 modulo only some of the primes** isn't possible for all at once. Then these primes are
  used one by one.
- **Memory:** the lists are up to eight times as long, and getting them from the system took half of the time. So each
  thread keeps up to 32 MB for the next lists (`ReusedMemory`). Series above 131,072 coefficients only use single primes.
- **Measured** on 2027-01-01, on 4 cores with AVX2, and in WebAssembly with Node.js, at the last n of the b-files, on random
  samples of power series. All terms are the same. In WebAssembly, "before" is the new code with single primes only.

  | Sample | Before | After | The typical one |
  |---|---|---|---|
  | 653 that took below 0.25 s | 16.7 s | 11.5 s | 32% less time |
  | 25 slower ones | 12.5 s | 7.5 s | 32% less |
  | 160 of the 653, WebAssembly | 6.7 s | 5.9 s | 14% less |

  The best 5% of the 653 take less than a third. But 31 take more than 1.2 times as long, such as A047641 (56 instead of 31
  ms): powers of theta series and quotients of eta functions. There, almost everything is transforms, and five primes are
  enough, which the first four don't show.
- **What is left:** generating functions with their own C++ function (`maker`), and series in two variables still use one
  prime at a time.

## Equations, one coefficient after the other

P11.18 changed how `generating_functions.cpp` solves equations and adds up long sums and products.

- **Equations without a slope,** with A(A(x)), derivatives or integrals, and `zero(...)`, calculated every series in them
  again for each coefficient of A. Now each series keeps its coefficients, and the next one is a sum over the earlier ones
  (`online_series.cpp`). So for all coefficients, each one takes about as long as a product without transforms.
- **The next coefficient of A is a variable e** until the equation says what it is. All others are value + slope * e, so
  one calculation gives both numbers, instead of putting in 0, 1 and 2. Where e^2 comes up, or the coefficient after the
  next one, it gives up, and the older methods try. They are still needed for 27 of 3,860 equations.
- **That is also faster than Newton's method for short series,** up to 300 coefficients, or 100 if there is a sum in the
  equation. Longer ones start with it. Newton's method also calculates only as many coefficients of the slope as it needs.
- **Short divisions, exp and log** are such sums too: up to 900 coefficients, or 1,800 for exp. An exp of 300
  coefficients takes 13 instead of 112 microseconds, and a division 10 instead of 49. `reversed_products` in
  `ntt_simd.hpp` is the sum of products with SIMD. The sums in `reverse` use it too since P11.23.
- **Sums and products:** the logarithm of a factor with few terms, such as 1 - 3 x^n + x^(2n), goes straight into the total,
  also if the few terms are a sum themselves. Terms that are only a power of x need no series, and no second calculation to
  find the end of the sum. Exponents such as 2^k are calculated without `BigInt` if they fit.
- **Measured** on 2026-12-31, on 4 cores with AVX2, at the last n of the b-files, on random samples. All terms are the
  same.

  | Sample | Before | After |
  |---|---|---|
  | 250 `solve` | 28.6 s | 6.2 s |
  | 22 `zero` | 26.6 s | 5.6 s |
  | 400 `sum` and `product` | 154 s | 67 s |

  The slowest one, A304393, takes 0.6 instead of 22 seconds.
- **The largest n in the tables didn't change.** Most equations stop at n = 100 to 300, and could go further now.
- **What is still slow:** sums of products that are different for each n, such as A194017, and rows with an `N`, which need
  another series for each term, such as A322233.

## Sums and products in formulas

P11.19 changed how `formulas.cpp` calculates `sum(k=1,n,...)`, `product(...)` and the other ranges.

- **Many values at once** (`formula_blocks.cpp`): as long as all numbers fit in 64 bits, it goes through the formula once
  for up to 256 values of k, and not once for each. If one doesn't fit, it calculates the next ones alone and then tries
  again, because often only the first values are too large, as in `floor(n/k)^6`. This also works for a sum inside a sum.
- **Sums of fractions** (`fractions.cpp`) are added up in halves, and stay in lowest terms with common divisors of the
  denominators only. Before, each term needed a common divisor of the whole total.
- **Products** multiply the numerators and the denominators in halves, and only cancel at the end. If one of them gets
  longer than the limit on the way, it cancels earlier.
- **Sums without their terms** (`ratio_sums.cpp`): in `sum(k=0,n,(2*k+1)*binomial(n,k)^2*3^k)`, the ratio of two terms is a
  short fraction, 3 (n-k)^2 / (k+1)^2, apart from the factor 2k + 1. With binary splitting, n terms of n digits take about
  n log(n)^3 steps instead of n^2. The other factor can be anything that fits in 64 bits, such as `A000040(k)` or 1/k.
  Below 40 terms, or if a rough count of the steps says so, the terms are still added one by one.
- **Terms of other sequences** that have no list of all terms are kept in an array if they are close to each other. The
  map before took more time than most formulas.
- **Every value is the same,** and where a formula fails, so is the error.
- **Measured** on 2026-12-31, on 4 cores with AVX2, as the time of all cores together:

  | Sample | Before | After |
  |---|---|---|
  | all 4,600 formulas with a sum or product, for every n in their b-files | 430 s | 60 s |
  | 240 of them, only at their largest n | 254 s | 140 s |
  | 160 of those with fractions in the terms, only at their largest n | 143 s | 29 s |

- **What is still slow:** `binomial(n*k,k)`, where the ratio isn't short, Stirling and Bernoulli numbers, sums over all
  earlier terms of a recurrence, and terms of multiplicative functions, which P11.21 is about.

## Lists for compiled-in sequences

P11.24 gave 23 compiled-in sequences a list of all terms, so that a range doesn't start again for every term. Six more
that are calculated from them, such as A000146 and A006936, got faster too. The terms alone are calculated as before, so
the tests compare two algorithms.

| Sequences | How all terms come at once | 0..1000, before | After |
|---|---|---|---|
| A000110, A000670, A000311, A002493 | the engine for power series, `list_from_series` in `generating_functions.hpp` | 21 to 128 s | 0.04 to 0.5 s |
| A027641, A004150 | one table of tangent and secant numbers | 20 to 25 s | 0.1 to 0.2 s |
| A002195 to A002198, up to 700 | each polynomial from the one before | 22 to 24 s | 1 to 4 s |
| A000409, up to 200 | Stirling numbers and binomials from those of the term before | 30 s | 0.2 s |
| A002387 | `e^(n - gamma)` from the one before | 11 s | 0.1 s |
| A000178, up to 800, and A005130 | each term from the one before | 11 and 3 s | 1.5 and 1 s |
| A000085, A000166, A000262, A001003, A001006, A002426, A006318, A014137, A014138 | the recurrence goes on | 0.1 to 0.3 s | below 0.01 s |

The times before are estimates from five terms of each, and the single terms of A002387 are also four times faster now.

- **`with_steps` in `tools.hpp`** is for sequences where each term quickly gives the next one. It adds a list, and a function
  that goes on from the last term. The list stops where it would take too much memory: all superfactorials up to 930 have
  300 million digits together. After that, only the last term is kept.
- **A000504** has a short formula now instead of a triangle of Stirling numbers: only three terms of a power can give x^3.
  0..1000 takes 0.04 instead of 430 seconds, and it goes up to 100,000 instead of 1,500.
- **No list, because no term helps with the next:** the partitions into non-integral powers (A000158, A000160, A000345,
  A000347, A000397), the matrices counted with Burnside's lemma (A002724, A002725, A002728, A006383), the Cotesian numbers
  A002176 to A002179, where the weights of each rule take most of the time, the cellular automata on rings (A180001, A334506,
  A367054), tournaments (A002638), the class numbers A000927, and the continued fractions A091941 to A091944.

## Lists for terms of other sequences in formulas

A formula such as `A061395(A064413(n))` asks `OtherTerms` for single terms of A064413. It still makes a list right away
if it was asked for many of them, or for three if `slow_alone` is set. For all others, P11.26 compares the work:

- **When:** each time that the work of the single terms has doubled, it estimates that of a list. It makes the list if that
  is at most 1/4 of the work so far. A list that takes as long as the terms so far only pays off if as many follow.
- **The estimate** comes from two lists that are 16 and 8 times shorter, and from how the work grows between them. With
  32 and 16 times shorter ones, A250474 from 5000 to 5200 still took 27% more work, because the list of A000879 grows
  unevenly: its work is multiplied by 3.5 to 5 when the length doubles.
- **If the estimate is wrong,** `WorkLimit` in `src/num/limits.hpp` stops the list once it has used what was allowed.
- **The old rule stays.** With the same estimate for "many of them" too, all ranges together take only 1% less work, but
  more of them get slower, such as the first 125 terms of A250474.
- **Not for more than 2^20 terms,** because some lists reserve the memory for all of them before they count any work.

Measured on up to three ranges of each of the 4,841 formulas, transforms and triangles with other sequences, 11,162 in total,
like those of `check_native`. All values are the same. 636 ranges take at least 20% less work, and 14 seconds less together.
Only one takes over 3% and 300,000 units more: A011756 from 951 to 1000, with 5% more work.

| Terms | Before | After |
|---|---|---|
| A064741 from 60000 to 60300, with the EKG sequence | 0.85 s | 0.03 s |
| A072123 from 30000 to 31000 | 1.09 s | 0.12 s |
| A109722 from 20000 to 20100 | 0.14 s | 0.01 s |
| A250474 from 5000 to 5200 | 2.79 billion units of work | 2.84 billion |

What is still slow there are mostly single terms with a large index, such as prime(n^4), where no list helps.

## Zeta and Gamma

P11.20 changed how `constants.cpp`, `whole_zeta.cpp` and `zeta_functions.cpp` calculate these. D is the number of digits.

- **zeta(2k)** is a Bernoulli number times a power of pi. Its denominator is known (von Staudt and Clausen), so a few digits
  from the product over the primes are enough to know the numerator.
- **zeta(3), zeta(5), zeta(7), ...** have a series with 3 digits from each term, like the one of Amdeberhan and Zeilberger for
  zeta(3), but its terms are polynomials in a variable, and the coefficients are the zeta values. It is added up by binary
  splitting. If s mod 4 is 3, half of the coefficients are 0, so zeta(7) doesn't take much longer than zeta(5).
- **The alternating series stays** where it is faster: few digits, or a larger s. Its powers now only need divisions by short
  numbers. For very large s, it is the product over the primes.
- **Gamma(k/12)** comes from Gamma(1/3) and Gamma(1/4), and these from arithmetic-geometric means. All other fractions still
  need the series for the integral, but its numbers are now rounded to D digits during the binary splitting.
- **zeta(s, a) and L(d, s)** are sums of powers. Such a sum now goes over the primes, with the part that has no smaller
  prime in a list, instead of a power for every number. L(d, s) is one sum with signs, instead of one for each class.
  About 0.8 D terms are enough for the best speed, and more for whole s. With fewer, the error bound gets too large.
- **The logarithms of all primes** up to some n: log(p) is a mean of two logarithms of numbers with smaller primes, plus a
  short series. The larger the multiple of p that this starts from, the shorter it is, so it takes the largest one that works.
- **Measured** on 2026-12-31, on 4 cores with AVX2. `zeta(5)` with 10,000 digits takes 35 instead of 518 ms, and `zeta(21)`
  327 instead of 1,316. These are all 1,397 rows of the tables that use such functions, at the last n of their b-files.
  All their digits are the same as before.

  | Expressions with | Before | After |
  |---|---|---|
  | `Gamma(k/12)` | 31.3 s | 14.2 s |
  | `zeta` of whole numbers | 19.1 s | 2.5 s |
  | `L(d,s)` | 14.2 s | 9.5 s |
  | `Gamma` of other fractions | 5.6 s | 3.2 s |
  | all, with the other kinds | 77.8 s | 32.8 s |
- **The largest n is higher:** 1,000,000 digits for zeta(2k), 150,000 for zeta(5) and zeta(7), 250,000 for Gamma(k/12), and
  130,000 for other fractions. For zeta(9) and up, it goes down with the length of the series, but not below 21,000.
  Before, it was 20,000 for zeta and 80,000 for Gamma. zeta(s, a) and L(d, s) stay at 10,010.
- **What is still slow:** L(d, s) and zeta(s, a) with s = 1/4 and similar, because every prime needs a root, and what uses
  Glaisher's constant, a derivative of zeta.

## Bernoulli numbers

P11.28 put Bernoulli, tangent and secant numbers into `bernoulli_numbers.cpp`, instead of three copies of the same quadratic
loop in `constants.cpp`, `power_series.cpp` and `rational_fractions.cpp`. Each list is one quotient of two power series
modulo many primes, such as x cosh(x) / sinh(x), from the engine for power series.

- **Not as one long number:** for that, every coefficient needs twice as many places as the constant, so each product would
  have 3.3 million limbs for 1,500 numbers of 10,000 places. Modulo primes, the numbers are exact, and only as long as they
  have to be.
- **The numerators come directly,** because the denominators are known (von Staudt and Clausen). So nothing has to be
  divided by 4^i (4^i - 1) anymore.
- **The tests** still have the quadratic loop, as a second method.
- **The number of terms in the Euler-Maclaurin formula stays,** and so does `FEW` in `zeta_functions.cpp`, where the direct
  sum for zeta(2i) takes over. With faster Bernoulli numbers, other values for 3,000 places weren't clearly better.
- **Measured** on 2027-01-01, on 4 cores with AVX2, as processor time. All digits and terms are the same. The constants are
  all at 10,000 places. In a random sample of 300 constants with sums, zeta and similar functions, at the last n of their
  b-files, `tangent_numbers` was 22% of the time. Checking them takes 132 instead of 152 s.

  | | Before | After |
  |---|---|---|
  | 1,000 tangent numbers | 932 ms | 113 ms |
  | 1,500 tangent numbers | 3.0 s | 0.33 s |
  | A000111 up to 3000 | 6.4 s | 0.7 s |
  | A027641 up to 3000 | 4.1 s | 0.3 s |
  | `zeta(3/2)` | 5.3 s | 1.6 s |
  | `zeta(3,1/3)` | 3.2 s | 1.0 s |
  | `stieltjes(1)` | 5.2 s | 2.9 s |
  | `L(-4,1/2)` | 6.5 s | 3.3 s |
- **For few places,** it makes little difference: `zeta(3,1/3)` with 1,000 takes 5 instead of 6 ms.

## Factoring and multiplicative functions

P11.21 changed `factorize` in `divisors.cpp`, and lists all terms of multiplicative functions at once (`prime_powers.cpp`).

- **Factoring:** trial division only by the primes up to 251, with a product instead of a division for each. Pollard's rho
  uses `OddModulus`, and a common divisor without divisions. It has no random numbers anymore, so `limits.work()` doesn't
  depend on what ran before. Below 4,759,123,141, `is_prime` needs three bases instead of seven.
- **Lists:** a linear sieve finds the least prime power in each number, and then each term is a product of two earlier
  ones. So each a(p^e) is only calculated once. A list goes up to n = 100,000 for a range on the page, or 1,000,000 for
  d(n), sigma(n), phi(n) and the like, because after that a few terms alone are quicker.
- **No list for about 200 of them,** where a(p) takes long, such as the points on a curve, tau, or p^(p e). For someone who
  asks for a few terms, a list would calculate thousands of slow values. They remember their values at prime powers
  instead, from one term of a range to the next. `is_slow` in `multiplicative_formulas.cpp` decides that.
- **Measured** on 2026-12-31, on 4 cores with AVX2, as the time of all cores together. All terms are the same. The times
  for factoring vary by up to a third between runs.

  | Sample | Before | After |
  |---|---|---|
  | `factorize`, random numbers of 14 bits | 0.44 us | 0.1 us |
  | the same, 32 bits | 2.3 us | 1 to 1.3 us |
  | the same, 63 bits | 28 to 33 us | 14 to 20 us |
  | `check_native` on all 2,994 sequences of MU with a b-file | 260 s | 163 s |
  | 139 formulas with terms of such functions | 17.6 s | 15.7 s |

- **What is still slow:** the functions without a list. Their values at large primes take as long as before.

## What multiplicative functions remember

P11.27 gives each calculation in `multiplicative_formulas.cpp` a `Memory`, which stays from one prime power to the next.

- **Primes r mod m:** `ResidueClass` keeps those that it found, and sieves further when more are needed. Before, each
  `primepi(a,r,m)` and `prime(k,r,m)` went through all primes again. The limit of 2*10^7 is the same.
- **Terms of other sequences** come from `OtherTerms`, as in formulas, so it makes a list when that is worth it.
- **`add_shared_prime_powers`** gets a function that starts a calculation instead of the values themselves, so nothing is
  shared between calculations or threads.
- **Measured** on up to four ranges of each of the 479 functions with primes r mod m or other sequences, and of 200 more.
  All values are the same. 231 of the 2,700 ranges take at least 20% less work. The times of single terms with primes r mod m
  are 10 to 20 times shorter, though they count more work, because a sieve counts each step and `next_prime` didn't. The
  others take at most 3% or 400,000 units more.

  | Terms | Before | After |
  |---|---|---|
  | `check_native` on A389081 and A387133, of which about 1.3 s is loading tables | 4.3 s | 1.4 s |
  | A381013 from 5000 to 5200 | 104 ms | 11 ms |
  | A267099(1000003) | 65 ms | 6 ms |

- **Found, and not changed:** A265399 from about n = 100,000 on crashes, also before P11.27. Its formula has
  `a(prevprime(p))`, so it goes down through all smaller primes, and the stack overflows.

## Digits and transforms of sequences

P11.22 changed `digit_table.cpp`, `transforms.cpp`, and the conversion between bases in `big_math.cpp`.

- **The notes above were wrong about digits:** memory for the digits of each term hardly mattered. 91 of 99 seconds went
  into the last digit of n! that isn't 0, in four bases, because n! was written out in that base.
- **That digit needs no n!:** it only counts how often the primes of the base divide n!, and keeps the rest modulo the base.
- **Other bases:** `to_base` and `from_base` take as many digits at a time as fit in 10^9, such as 29 for base 2.
- **Counts and sums of decimal digits** of long numbers come from a table with all blocks of three digits. The first digit
  only needs the highest limbs, unless it is too close to call.
- **Numbers of 64 bits** have their digits in an array, and every operation changes them there. A `map` of n is 2.5 to 5
  times faster.
- **Convolutions, their inverse, and the binomial and boustrophedon transforms** are products of power series modulo primes
  if that is faster (`modular_series.cpp`). `cost_modulo_primes` in `transforms.cpp` estimates this from the number of terms
  and their length. Most change at 100 to 400 terms, triangles already at about 50. If the terms grow very fast, such as
  2^(n^2), sums of products can stay faster up to several hundred terms.
- **Measured** on 2027-01-01, on 4 cores with AVX2. All terms are the same.

  | Sample | Before | After |
  |---|---|---|
  | all 310 rows with `map`, for every n in their b-files | 99.3 s | 2.7 s |
  | `convolution(A000045,A000108)`, 2,000 terms | 808 ms | 56 ms |
  | `inverse_convolution(A000108)`, 2,000 terms | 3,231 ms | 51 ms |
  | `binomial_transform(A000045)`, 2,000 terms | 479 ms | 14 ms |
  | `boustrophedon(A000045)`, 2,000 terms | 1,415 ms | 222 ms |

- **The largest n in the tables didn't change.** The rows with these transforms could go further now.
- **What is still slow:** `shifted_by_binomial` and `shifted_by_boustrophedon`, where each term needs those before it, so
  they still use the triangle. And a single term of a transform calculates all terms before it.

## One table of primes

P11.25 made `primes_up_to` and `first_primes` read from one table in `primes.cpp` instead of making a new sieve each time.

- **The table grows** when a calculation needs more, at least to twice as far, and ends at 2^24, enough for the first
  million primes, in 8.6 MB. Above that, each call still makes its own sieve. The array never moves, so threads read it
  without waiting, and only one that needs more primes takes the lock.
- **`Primes`** is what the functions return: a view of the table, or the owner of a separate sieve. Making a `vector` from it
  is explicit, so that a copy can be seen in the code.
- **The work is counted as before,** with the same costs in the same order, so `limits.work()` doesn't depend on what ran
  before. It is counted before the table grows, which doesn't look at the clock but only takes some hundredths of a second.
- **Measured** on 2027-01-01, on 4 cores. All terms are the same.

  | `check_native` on | Before | After |
  |---|---|---|
  | one sequence, which is mostly loading all tables | 3.5 s | 1.3 s |
  | 100 random constants with primes | 11.4 s, 31.0 s of all cores | 7.6 s, 23.7 s of all cores |
  | 600 random sequences from the tables | 10.7 s, 26.7 s of all cores | 7.3 s, 22.2 s of all cores |

- **Left out:** `primes_between` and `PrimeSieve`, which only need the small primes from the table, and the sieves in
  `big_math.cpp` and `prime_proofs.cpp`, which aren't part of reading tables.

## Larger n

Measured for P11.10 on 2026-12-27, in the same kind of session, on 150 formulas and 120 constants from the tables. The
page was timed in Node.js, which takes up to twice as long as the command line.

- **Work counts were out of date.** Since P11.1 to P11.6, long products and divisions were counted 6 to 7 times too high,
  and greatest common divisors 15 times too low. A unit of work was 0.1 to 21 ns in these formulas, and is 0.7 to 3.4 now.
  `fit_series` uses the same counts, so some largest n of power series will change when it runs again.
- **Formulas** may take 1,000,000,000 units now, up to 3 seconds here and 3.5 on the page. The typical one goes 1.5 times
  as far, a quarter of them 3 times or more, and one 15 times. About half stop at 1,000,000 digits, not at the time.
  `formulas.py --largest` does this without a new fit, in about 45 minutes, and never lowers a largest n.
- **Constants** go 2.7 times as far in the middle, and up to 4 times. Those that got more places take up to 5 seconds on
  the page. The slowest ones didn't change: 8.5 seconds for one with a slow sum.
- **Sines and exponentials stopped working** at about 75,000 and 320,000 places, because the bound for the error got larger
  than the largest double. No digit was wrong: none was certain. Now sines work up to 250,000 places.
- **`zeta(5)` had become slow,** over 25 seconds for 20,000 digits, because the general zeta functions of P9.14 also took
  over whole numbers. It takes 2 seconds again.
- **The digits near the new ends** agree with mpmath, or with another series for zeta(3), for one example of each of 22
  ingredients.
- **What still fails at its largest n,** as before: some products over primes with powers of 1/(1-1/p), such as A308042,
  because the estimate of how many terms they need overflows. And the continued fraction A123251, whose terms keep growing.

## Data

- **Snapshot:** `oeisdata` at `1e1949b9` (2026-12-24), with 403,118 sequences.
- **`reference/` is ignored by Git**, because it can be made again from the clone. GitHub Actions doesn't have it, so
  `check_native` only runs on a PC that does.
- **The C++ code asks for its data files** (`missing_files`), so neither the page nor `seqcalc` knows how they are split.

## Web page

- **To try it:** `cmake --build --preset web`, then `python tests/e2e/serve.py`, and open the address it prints.
- **Ranges** share one time limit and can have at most 10,000 terms. A range stops at the first problem and keeps the
  terms before it.
- **Look** (P10.6): the form is the mathematics itself, `A000045(100) =`, and the `=` calculates. The question
  is in chalk white on blackboard green, chosen by the developer, and the answer is on plain paper. Dark mode only makes
  the paper dark.
- **Fonts:** Computer Modern, as KaTeX packages it, for the mathematics, and Atkinson Hyperlegible for the text and long
  numbers. They are 93 KB in `web/fonts/`, unchanged, with their license. There are still no requests to other sites (a
  content security policy enforces that).
- **The first terms** below the form are computed like any others, within half a second, up to the first one with more
  than 12 digits.
- **Offline** (P10.2): the service worker `web/sw.js` keeps every file that was downloaded, but only uses it without a
  connection. So a new version of the site shows up at once, and nothing in the build has to number the versions. When the
  calculator changes, the kept data files are downloaded again, because a new one may not understand the old files. A
  new file of the page itself, such as a font, has to be added to the list in it.
- **Credits** are on the About screen (P10.1), and in short in the footer.
- **Accessibility** (P10.3): checked with axe-core in all states, in light and dark, and by hand with the keyboard only,
  with text at 200% on a phone, at 320 px, and in high-contrast mode. It hasn't been tried with a real screen reader yet.
- **Browsers:** GitHub Actions runs the browser tests in Chromium, Firefox and WebKit. CTest only runs Chromium.

## Native library

- **Changes to the developer's templates:** `pollard_rho` has a fixed seed instead of the clock, and a generator per
  thread. Everything checks the time limit. The 100,000,000,000th prime takes 2 seconds: it estimates the prime with
  Riemann's R function, counts the primes up to there, and sieves the short rest.
- **Largest n** is in the registry. It is where a sequence gets too slow (2 to 8 seconds on the developer's PC), where the
  value gets millions of digits long, or where 64 bits end. Larger n is refused with that number in the message.
- **A table instead of 25 functions:** `divisor_power_sums` covers sigma_2 to sigma_25 and sigma_29. The power is the
  only parameter. They are spread over many batches of the multiplicative family, so none of those batches is complete.

## Core sequences

- **170 of the 183 `core` sequences are native:** 19 from P5, 35 linear recurrences from P7, and 116 from P8.1. All of
  their terms match the OEIS, b-files included.
- **13 are left out.** 12 of them are marked `hard` or `more`, so they weren't on the checklist anyway:

  | Sequences | Why |
  |---|---|
  | A000001 groups of order n, A000019 primitive and A002106 transitive permutation groups | They come from long classifications. There is no known way to count them without redoing those |
  | A000043 Mersenne exponents | The last ones in the entry stand for primes with tens of millions of digits. One such test is already far too slow here, and all smaller exponents need one too |
  | A000105 polyominoes | The number grows about 4 times with each n, and every known method grows exponentially too. The b-file goes to n = 59 |
  | A000112 posets, A000798 topologies, A006966 and A055512 lattices, A000609 threshold functions | No practical formula is known. The terms come from listing the structures, or large parts of them |
  | A000109 triangulations, A003094 and A005470 planar graphs | There is a method: count the maps that each possible symmetry keeps (Tutte 1980, and James Guillochon's programs from 2026, linked there). But every kind of symmetry needs its own count, so it would be a project of its own |

- **A000396, perfect numbers,** stops at n = 17. After that, nobody has ruled out that an odd perfect number comes first.
- **`list`:** in 23 of them, a term needs all the ones before it, or all come out of one calculation. Those have a function that
  gives all terms at once. `check_native` compares that list with every published term, and computes about 40 terms alone
  as well. Starting over for each of the 200,000 lucky numbers in the b-file would be far too slow.
- **A000088, graphs,** went through all partitions of n at first, and took over a minute for n = 87. Now it merges the choices that
  make no difference later, and takes 4 seconds.
- **Direct calculations** are in `tests/test_core.cpp`, in 19 parts that CTest runs at the same time. For A005588, A000088, A000273,
  A000612, A001034 and the necklaces they don't go further than the entries, because listing every structure is only possible
  for small n. Those rely on the b-files, and on a second formula where there is one.
- **A001034, simple groups,** is a list of formulas from the classification. The b-file confirms it up to order 5 * 10^14.
  Above that, only the formulas speak for it.
- **Moved to another family:** A000959 (GR), A001003, A002487 and A006318 (RC), A020653 and A038567 to A038569 (TR), A000140 (PW),
  A001190 (CT), A001285 (DF) and A003415 (FF).
- **`calculator.wasm`** grew from 333 KB to 584 KB, and to 626 KB with MU-1.

## Building blocks

- **P8.2 is 102 sequences:** those that at least 100 other OEIS entries use in their name or in a formula, and that weren't
  native yet. The number 100 is a choice, so more can follow. All of their terms match the OEIS, b-files included.
- **2 are left out.** A000043, the Mersenne exponents, is under "Core sequences". A000668, the Mersenne primes themselves,
  has the same problem.
- **Searches count instead of sieving where they can.** The n-th squarefree, cubefree, powerful or 3-smooth number, or
  perfect power, comes from a formula for how many there are up to x. So A004709 gets to n = 10^18.
- **A007504, the sum of the first n primes,** adds them up the way Lucy_Hedgehog counts primes, without listing them.
  A002144, the primes 4k + 1, uses the same function.
- **The slow ones** are A001223, A001359, A002182 and the constants. Their largest n takes 3 to 8 seconds here, below the 10
  seconds that a calculation gets by default. A005132 and A064413 are fast, but need over 200 MB at theirs.
- **A001620, Euler's constant,** stops at 56,800 digits. Its method works with a power of 2, and the next one takes twice
  as long.
- **A001008 and A002805, harmonic numbers,** stop at n = 180,000. The answers are short, but a number on the way there
  passes the limit of 1,000,000 digits soon after.
- **Direct calculations** are in `tests/test_building_blocks.cpp`, in 13 parts. For the constants, they use other series,
  to 1,200 digits. A074962, Glaisher's constant, gets 150 that way, because the only other way here is its definition.
- **`tests/native_checks.hpp`** has what `test_core.cpp` and `test_building_blocks.cpp` share.
- **`calculator.wasm`** grew from 626 KB to 762 KB.

## b-files

- 221,284 sequences have one, 25,644 of them in LR. Those of the 37,212 native sequences take 4.9 GB. With the entries,
  that is 63,579,214 terms, and all match.
- `check_native` loads the lists of 50 sequences at a time, so memory grows slowly:
  117 MB for LR-1 to LR-80, 709 MB for all of LR. Checking everything takes 9 minutes.
- The sanitizer build still needs over 3 GB to check all of them in one run. With `--only` and 100 sequences at a time,
  it fits.
- The clone only has their checksums. `fetch_bfiles.py` gets them with Git LFS, from oeis.org, and checks the
  checksums.
- 11,526 sequences in LR have none, so only the terms in their entries were compared.
