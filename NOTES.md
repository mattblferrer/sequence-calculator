# Notes on Phases 1 to 9

Decisions made while building that aren't in `docs/PLAN.md`, problems, and things worth a look.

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
- **Newton's division** is now used from 500 limbs in the divisor and 150 in the quotient on, instead of 800 and 200,
  because SIMD makes its products faster. Without AVX2, that is up to about 20% slower close to those lengths.
- **The switch to the NTT at 60 limbs** could be a bit earlier with AVX2: at 61 limbs, it is already 1.4 times faster.
- **The full check barely gets faster**, because it spends its time on adding and copying small numbers. That would be a
  separate task.

## What to speed up next

Measured for P11.8 to P11.14 on 2026-12-27, in a cloud session with 4 cores and AVX2, on random samples of 15 to 400
sequences for each family. So the numbers are estimates. The 18,565 power series of P9.1 weren't in the tables yet.

- **Checking all sequences** took about 1.5 hours of the full check, with the times of the new ones. Of the processor time
  for checking, formulas (FM) take about 60%, although they are 15% of the sequences: about 120 minutes, against 40 for LR
  and 17 for CD. Each term is calculated alone, so a sum over k = 1..n starts again for every n. CD, CF and most of SR
  calculate all terms at once. On the page, ranges have the same problem: A000172, from 1000 to 1200, takes 3.2 seconds.
  P11.8 changed this, see "Formulas".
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

## Linear recurrences

- **All of LR** matches the OEIS, b-files included: 37,170 sequences in 372 batches. 37,168 come from the tables, and
  Fibonacci and Lucas from their own algorithm. 36,592 recurrences are listed as facts, 310 are conjectures that the
  entry confirms, 105 use another formula, generating function or recurrence that is stated as a fact, and 161 are
  Unproven. `recurrences.py` prints the counts, and `web/data/tables` has the status of each.
- **A005045 is a close call.** Its entry says that the generating function is "now known to be correct", but also that
  the proof may not be written down in full. The linked one has 3 of 12 cases. So it stays Unproven.
- **The b-files caught two:** A004829 and A004830, the sums of at most 7 and 8 cubes. Their recurrence fits every term
  in the entry, but only holds after the last exceptions, 454 and 239. So `recurrences.py` now reads the b-files too,
  up to 3,000 terms, to see where each recurrence starts. Terms before that are stored, and labeled Published.
- **Without a b-file, that can't be seen.** 11,526 of the 37,170 have none, so for those a late start could go unnoticed.
- **A004829, A004830, A071451 and A192336** start later than their entries can show. A094914 only fits from n = 1167 on.
  Its entry says so, and it is in `LATE` in `recurrences.py`, like A071451.
- **Four weren't linear recurrences.** The one in the entry only fits the first terms, so they moved to other families:
  A135358 and A338433 (NS), A227728 (RC) and A297466 (GR). That is why four batches have 99 sequences.
- **Conjectures** are found by words such as "Conjecture", "Empirical" and "Apparently" in the entry. Over the whole
  family, 578 entries have such a line about a recurrence or generating function. The rule prefers Unproven if in doubt.
- **What counts as confirmed** needed several corrections after reading the entries. "Confirmed for more terms", "if
  the conjecture is true" and "it would not be difficult to prove" don't count. "The conjecture is correct" only counts
  if the entry has no other conjecture that it could mean.
- **By hand:** where the script can't read a formula or a proof, `recurrences.py` has it in `BY_HAND` or
  `CONFIRMED_BY_HAND`, with what the entry says. `UNPROVEN_BY_HAND` is the opposite: the formula there is only the
  conjecture in other words.
- **Speed in 100 ms:** 16,569 of the 37,170 get to n = 10^18 (polynomials, periodic sequences), 1,330 to 10^6 or 10^7,
  15,682 to 10^5, 3,588 to 10^4, and one to 10^3. What counts is how fast the terms grow, not the length: of the 100
  recurrences with more than 50 coefficients, all but one get to 10^18.
- **Size:** 2.6 MB of tables, 10.6 MB of terms and 2.5 MB of names. The page downloads one file per thousand sequences
  (at most 75 KB of tables and 210 KB of terms), and names in files of ten thousand A-numbers, only as many as a search
  needs (P7.8).
- **The tables are CSV files** with named columns, like the ledger. The names and terms stay plain text: many names have
  commas, and a spreadsheet would round the long numbers (D21).
- **Memory:** `recurrences.py` needs about 1 GB for the whole family, and reading the clone takes more while it runs.
- **Don't read the ledger while `families.py` writes it.** Windows refuses to replace a file that is open, so
  `families.py` now tries again for 10 seconds.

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

## Multiplicative functions

- **P9.2 covers all 3,009 sequences that are left in MU:** 135 are in the code, 2,856 are lines of a table with a formula
  for a(p^e), and 18 are power series. All of their terms match the OEIS, b-files included, except in the b-file of
  A357975, which is wrong. See below.
- **Size:** the table takes 195 KB for the whole family.
- **Where the formulas come from:** `oeis_multiplicative.py` reads 2,403 of them from the entries. It only uses a
  sentence that it understood completely, and none that the entry calls a conjecture. If two of them give every known
  term but differ after those, neither is used. That didn't happen.
- **By hand:** `multiplicative_by_hand.py` has the other 442, each with its source. Most are stated in the entry in words
  that the reader doesn't know, or are the definition itself. 50 are derived by counting, such as the solutions of an
  equation mod n. They have the status `derived` in the table, so that the page doesn't say that the OEIS lists the
  formula. `tests/test_multiplicative_by_hand.py` compares those with a direct count.
- **A language of its own:** `multiplicative_formulas.cpp` has its own reader and fractions, instead of those in
  `formulas.cpp`, because P9.1 changes that file. They could be merged later.
- **The last 202,** after the first table:
  - **12 counted here:** the solutions of x^k + y^k = z^k mod n for k = 3 to 10, and of 3 to 5 other sums of powers,
    such as x^3 + y^3 + z^3 = 1 (A254073). `count_diagonal` in `multiplicative.cpp` counts them mod p by the classes
    of k-th powers, in about p steps, and lifts them to p^e (Hensel). `tests/test_multiplicative.cpp` lists all
    solutions instead, beyond the b-files too. Each gets to n = 10^7 in 0.1 seconds.
  - **18 cusp forms,** such as A002288 and A030210, are rows of the table of power series from P9.1. `power_series.py`
    read 17 of them, and A226010 is written by hand. A279371 has a formula instead: its name, in terms of A006571.
  - **10 more formulas by hand,** for A031366 and A300382 from the Euler products in their programs, A349867, A354202
    to A354206 and A366643.
  - **147 moved to other families,** with `docs/to_finish/mu-leftovers.txt`. 111 of them aren't multiplicative
    functions: their name starts with "Multiplicative" or "Additive", such as orders mod n, persistences, digital roots
    and encodings. The other 36 are, but would be computed in another way: with a sequence that isn't native yet (TF),
    by counting groups, matrices or residues (CT), greedily (GR), as a maximum (VS), or with nim arithmetic (DF).
  - **14 too hard** (`x-hard` in the ledger, so not on the checklist):

    | Sequences | Why |
    |---|---|
    | A065501, A364847 and A086768, conjugacy classes in SL(2, Z/n) and GL(3, Z/n) | No formula for prime powers is known, and listing the classes only works for small n |
    | A066060 nilpotent groups | a(p^m) is the number of groups of order p^m, which is only known for small m |
    | A248107 affine Mendelsohn triple systems | Only a conjectured formula, and the terms come from listing the systems |
    | A331140 to A331143, coincidence site lattices and modules | Their Dirichlet series are in papers, not in the entries |
    | A325709, A353397 and A357979 | They need prime(k) for numbers k far beyond what A000040 can do, such as prime(21!) |
    | A389084 and A389085 | They need A130789, whose order of the primes is only known to be right for primes below 10^18 |
- **Probably wrong in the OEIS:**
  - A357975: the b-file has 1 at n = 233, 239, 241, 251 and so on. By the definition, a(233) = 97, because 233 is
    prime(51) and 97 is prime(25). The entry says that a(prime(n)) = A109763(n-1), and A109763(50) is 97 too. All 4,655
    wrong terms are what comes out if the primes above 229, the 50th, are left out. So the definition is used (D24).
  - A398964: "for primes p >= 5 and k >= 2, a(p^k) = p^(2k-2) (p^2+p-1)" is wrong for p = 1 mod 3 and k >= 4. A direct
    count for 7^4 gives 7,882,483, not 6,470,695. The table has a formula that agrees with the count. No published term
    is that far.
  - A098513: the "multiplicative rule" is wrong for powers of 31. The b-file is right: a(961) = 961, not 992.
  - Misprints in formulas, where the terms show what is meant: A045771 (a(2^p) for a(2^e)), A053381, A113261, A258260 and
    A386470 (A048760 for A000196).
- **Slow ones:** counting the points of an elliptic curve takes p steps, so those stop at 10^7, and so do the formulas
  that list the primes 4k + 1.
- **`calculator.wasm`** grew from 762 KB to 837 KB.

## Power series

- **SR-1:** 95 of the 100 are native, 91 of them new. All of their terms match the OEIS, b-files included.
- **One method and a table:** a row has the generating function as text, such as `exp(x*exp(x))`, and 64 of the 91 are
  such rows. Three more need a few lines for their series, and one is a fraction. The other 23 have a formula for a(n).
- **How it calculates:** modulo primes just below 2^30, one after the other, so no coefficient is ever long. Then it puts
  the whole number back together (`whole_numbers` in `src/native/modular_series.cpp`). It stops when three more primes
  change nothing. By chance, that would happen too early about once in 2^90 numbers, so it isn't a proof.
- **Time:** at the largest n of each row, 0.1 to 8 seconds on a cloud machine. That is n = 1,500 to
  6,000 for most exponential ones, and 1,000,000 for powers of eta.
- **Left out, because they aren't power series:**

  | Sequence | Suggested family |
  |---|---|
  | A000425, A000426 coefficients of ménage hit polynomials | FM: sums of factorials and binomials |
  | A001171 swap moves for traveling salesman tours | FM: a double sum of factorials |
  | A001466 greedy Egyptian fraction of Pi - 3 | TF, where A001467 and A006487 are, or GR |
  | A001664 coefficients of converging polynomials | RC: a recurrence in two variables |

### Equations, and reading the entries

- **The language** of a row can now have equations, such as `solve(A=1+x*A^3,1)`: the series A for which this holds, and
  what it starts with. It also has more functions, products, sums over k, theta functions and terms of other native
  sequences. `src/native/generating_functions.hpp` lists all of it.
- **How `solve` works:** Newton's method, which doubles the number of coefficients each round. That needs the slope: how
  the equation changes with A. A(A(x)), derivatives and integrals have none here, so those equations are solved one
  coefficient after the other. The result is put into the equation again at the end. An equation that doesn't determine
  A is an error.
- **`scripts/power_series.py`** makes the rows for a batch. `oeis_series.py` translates the generating functions that an
  entry states as a fact, from its name and formulas. `tools/fit_series.cpp` keeps those that give every known term, and
  of those the one with the least work. It also finds out which coefficient a(n) is, and the largest n. That limit counts
  the work, not the time, so it is the same on every computer.
- **When it leaves a sequence out:** fewer than 8 terms, a polynomial that only lists the terms, or several choices of
  coefficients that differ after the known terms.
- **Formulas that depend on n:** a row with an `N` in it, such as `product(k=1,N,1/(1-k*x))`, has another series for each
  term. `[x^n] f(x)^n g(x)` doesn't need that, because Lagrange's formula gives one series for all terms.
- **Conditions such as** `[x^n] A(x)^(n+1) = (n+1)^n` are written `zero(...)`, which finds A one coefficient after the other.
- **Sequences in formulas** that aren't native are replaced by their own generating function, from the tables or from
  their entry. That one only has to give the terms in its entry, because the terms of the final row are all compared.
- **Where a sum ends:** after 16 terms that are 0 because the powers of x are too high. It used to count all terms that are
  0, so `sum(n=1,A010051(n)*x^n)` ended at the gap between the primes 523 and 541, and gave 0 for 541. No row in
  `web/data/` had such a sum.
- **Too much work:** all known terms together may take about 25 seconds.
- **As a test of the fit,** one term was changed in each of 698 sequences, and then none of them got a row.

### All batches

- **18,565 sequences of SR got a row,** and with those from SR-1 that is 78 percent of the family. All batches ran
  together, because a formula can use the sequence of any other. The rows take 1.3 MB in `web/data/tables/`.
- **1,390 sequences moved to other families,** with `docs/to_finish/sr-rest.txt`. They aren't power series, but their
  names have words such as "expansion of n": 641 to TF, 588 to DF, 80 to FF, 48 to CD and 33 to GR.
- **About 5,400 are left,** so most batches aren't complete:

  | Why | Sequences |
  |---|---|
  | No generating function that the script can read | 2,915 |
  | Too much work | 1,042 |
  | The formula has a sequence that isn't native and has no row | 432 |
  | The formula doesn't give the terms, often because the script misunderstood it | 319 |
  | An equation that can't be solved one coefficient after the other | 230 |
  | Powers such as 1/x are left over | 120 |
  | A sum such as `sum(n=0,(1+x)^(n^2)/2^(n+1))`, where each coefficient is an infinite sum | 89 |
  | Other reasons, each for fewer than 100 | about 230 |

- **What can't be read** mostly needs new algorithms: theta series of lattices such as A_n, or of a quadratic form that is
  given as a matrix (about 100, they need a count of vectors), constant terms of products (about 50), McKay-Thompson
  series and mock theta functions. Many others only describe their series in words.
- **No single sequence holds up many others** of those whose formula has a sequence without a row.
- **Dirichlet series** of the form Product over all n >= 2 of a power series in 1/n^s are `dirichlet(n=2,f)`, where f has
  the series of one factor. **Remainders** such as "a(n) mod 3" are `mod(f,3)`, only around a whole formula, because the
  coefficients have to be exact until then.
- **Modular forms** are read by name: Eisenstein series E_2 to E_24 and their derivatives, Delta and j. A series that
  starts below x^0, such as j, is multiplied by a power of x, and the row has the shift.
- **Lattices** with a known theta series are in `scripts/lattices.py`, by name, such as D_n, E_8 or Leech. Their roots too.
- **Other ways to write a series** that the script reads now: sums and products that go on with "...", inverse Euler
  transforms of formulas and named sequences, differential equations with `A'(x)`, `sigma(n,k)` and `mod(k,3)`.
- **Long sums and products are calculated in x^n.** The term of `product(n=1,1/(1-x^n)^n)` for n = 100 only has powers of
  x^100, so it has 100 times fewer coefficients. All terms together take about n log(n) steps instead of n^2. That
  added 353 sequences that were too much work.
- **Sums and products of numbers go on from the last one.** `product(k=0,n-1,3/2+k)` started again for each n, and those
  steps weren't counted as work. So A006633 was allowed to n = 1,000, which took over a minute. Now it takes 1 second.
- **Binomials and factorials are calculated modulo p,** also above the number of coefficients. As exact numbers, they took
  up to 19 times longer, and weren't counted either. Of 1,000 random rows, all but one now take 1 to 5 nanoseconds for
  each unit of work here.
- **Theta functions** have many ways to be written, such as `theta_3(q)` without a variable, or `theta_2` with q for q^4.
  Reading those added 124 sequences.
- **`check_native` computes few terms alone,** as for the constants, because one term of a series takes as long as the list
  of all of them. It still compares every term. That takes 1 to 3 minutes for 1,500 sequences instead of 8 to 30.
- **The calculator has to get to the end of the b-file.** `fit_series` only sees its first 20,000 terms, and
  `check_native` compared all terms from one calculation without looking at the largest n of the row. So A291748 would
  have passed or failed by chance: its row stops at n = 50,000, and its b-file at 100,000. Now `power_series.py` leaves
  such a sequence out, and `check_native` fails it.
- **Four sequences are left out by hand,** because one term takes about a minute, and `fit_series` counts only a fifth of
  that work: A206851 and A228905 have binomials such as binomial(n^2, k^2), and A321429 and A321432 are products over
  three numbers. All terms of any other row take at most about 35 seconds, and `check_native` stops at 60.
- **What could be added:** theta series of any quadratic form, by counting vectors, McKay-Thompson series (they need the
  formulas for each class), and systems of equations with several unknown series.

## Formulas

- **FM-1:** 93 of the 100 are native, 86 of them new. All of their terms match the OEIS, b-files included.
- **One method and a table:** 73 of the 86 are a formula as text in `src/native/formula_table.cpp`, such as
  `2*(3*n)!/((2*n+1)!*(n+1)!)`. Two more are rows of generating functions. The other 11 have a few lines each in
  `src/native/formula_functions.cpp`: Bessel functions, counts up to symmetry, records, and lists that a formula would
  repeat for each n.
- **The language** of formulas in n now also has n!, sums and products over k and j, round and ceiling, Stirling numbers
  of both kinds, 2-associated ones, digit sums, and terms of other native sequences, such as `A000040(n)`. The header of
  `src/native/formulas.cpp` lists it all.
- **Real numbers:** inside floor, round and ceiling, a formula can have sqrt, exp, log, sin, cos, tan, sinh, cosh and pi.
  `src/native/reals.cpp` computes them as a center and a bound on the error, and tries again with more digits until the
  result is certain. So `floor(exp(n))` is never wrong where e^n is close to a whole number. It only gets slower.
- **exp(n) for large n** is e^n by repeated squaring times e^r for the rest, with 0 <= r < 1. The series for all of e^n
  took 18 seconds at n = 100,000. This takes 0.4.
- **Time:** at the largest n of each row, under 6 seconds on a cloud machine. Rows with large factorials, such as
  A000139, stop at n = 50,000 to 100,000, because a number on the way passes the limit of 1,000,000 digits.
- **A000805** uses the recurrence of order 15 that the entry states as a fact (Irvine), checked against its b-file.
- **Direct calculations** are in `tests/test_formulas.cpp`, in 10 parts: other series for the real numbers, and trying
  every case for small n, such as all set partitions, all permutations and all 2-colorings of a cube.
- **Left out:**

  | Sequence | Why | Suggested family |
  |---|---|---|
  | A000020 primitive polynomials over GF(2) | needs the factors of 2^n - 1 | FF |
  | A000092, A000223 records of 3-dimensional lattice points | counts up to about 2 x 10^7, too slow this way | VS |
  | A000134 zeros of the Bessel function J_0 | needs a search for zeros, with certain bounds | CD |
  | A000230 first prime gaps of 2n | primes up to 10^18 | PS |
  | A000319, A000329 iterated tan | a recurrence of real numbers | RC |

- **`calculator.wasm`** wasn't built here, because the cloud session has no Emscripten.

### FM-2 to FM-187, from the entries

- **`scripts/formulas.py`** makes the rows for a batch, as `power_series.py` does for SR. `oeis_closed_forms.py`
  translates the formulas for a(n) that an entry states as a fact, from its name and formulas. `tools/fit_formula.cpp`
  keeps those that give every known term, b-files included, and of those the one with the least work. A formula may hold
  only from the second to the fifth term on, as entries often say "for n >= 2": the row then gives those terms. It also
  finds the largest n.
- **What it reads:** sums and products over k and over divisors, `x mod m`, `|x|`, binomials, Stirling numbers, n!!,
  Gamma(n+c)/Gamma(c) as a product, Gamma of whole numbers and halves, `[x]` for floor, sums written as
  `f(1) + f(2) + ... + f(n)`, definitions after "where", such as "where r = sqrt(2), s = sqrt(3)", and names such as
  "Powers of cube root of 2 rounded to nearest integer". Functions such as phi, sigma, mu, prime and Catalan become terms
  of native sequences: A000040(n) for prime(n) is in 819 rows.
- **The language** has more functions for it: `sumdiv(k,n,y)` and `proddiv(k,n,y)` over the divisors k of n, `abs(x)`,
  `sign(x)`, and `root(x,m)` among the real numbers. A row can now have its largest n in the column
  `coefficients`.
- **Work counts follow the time** more closely now. A unit of work is 1 to 10 ns for the formulas tried, where it was 1 to
  120 ns: a product by NTT, a long division, an addition of long numbers and each node of a formula were counted too
  low. A sum of a million numbers of 600,000 digits took 70 seconds, and counted as less than one. `fit_series` uses the
  same counts, so its largest n would come out lower if it ran again.
- **The table has 9,039 rows** for the 18,554 sequences of FM-2 to FM-187, 49 percent, in 521 KB. 198 of them have fewer
  than 8 terms to compare, and the least is 5.

  | Left out | Sequences |
  |---|---|
  | no formula for a(n) that can be read | 5,107 |
  | a formula, but it doesn't give the terms | 3,920 |
  | too much work for all known terms | 416 |
  | too few terms to compare with | 43 |
  | built in already | 16 |
  | gives only the first terms | 13 |

  Most formulas that don't give the terms aren't formulas for a(n), such as a recurrence read in part. Many others use a
  sequence that isn't native yet, such as A053186, so a later run will find more.
- **Of the rows:** about 3,310 have a sum or product over k, 1,561 use other sequences, 1,323 have real numbers, 349 a
  mod and 321 a sum over divisors. 1,579 are quick for every n up to 10^18, and 813 give their first terms.
- **Time:** at the largest n of each row, under 5 seconds on a cloud machine in a random sample of 500 rows of a trial.
  All batches took about 2.5 hours on 4 cores.
- **They go on from the last value** (P11.8, `formula_memory.cpp`). Two thirds of the time was in sums with n in them, such as
  `sum(k=0,n,binomial(n,k)*binomial(2*n+k,k))`, where every binomial was calculated from nothing.
  - A binomial, factorial or power that is close to the last one is reached with a few small factors.
  - A sum or product goes on where it stopped, if only its end changed. That also helps a product inside a sum.
  - The Stirling numbers of one n are kept, and so are terms of other sequences, as a list once there are many.
  - In a range, the next term uses all of that too (`remembering` in `native.hpp`). A list of all terms from the first on,
    as in other families, would be far slower for `2^n-1` from n = 99,000 on.
  - **All 9,149 formulas** still match every published term, 14,439,429 of them. Checking them took 14 minutes, where a
    sample had pointed to 70, and 26 minutes of processor time instead of 117. 60 random ranges took 16 seconds
    instead of 45, and printed the same.
  - **What is still slow:** `binomial(n*k,k)`, because it changes too much from one k to the next.
  - `fit_formula` still calculates each term alone, because the largest n is for a single term.
- **What could be added:** constants by their A-number, such as `floor(n*A065421)` in Beatty sequences, conditions such as
  "a(n) = n! if n is odd otherwise 0", real powers with real exponents, such as `sqrt(n)^sqrt(n)`, and Gamma of other
  fractions.

## Other recurrences

- **RC-1:** 97 of the 100 are native, 93 of them new. All of their terms match the OEIS, b-files included. 83 are rows
  that `formulas.py` reads from the entries, in 4 KB. The other 10 are in the code.
- **Earlier terms in the language:** a formula for a(n) can have `a(n-1)`, `a(a(n-1))`, or `a(k)` in a sum. Then it is a
  recurrence, and `src/native/formulas.cpp` calculates its terms in order from the first ones:
  - If it only has terms a fixed distance back, such as `a(n-3)`, then older ones aren't kept.
  - If it only has terms at about n/2 or further back, such as `a(floor(n/2))`, it goes down from n. It needs few terms
    then, so n can be up to 10^18.
- **Reading them:** `oeis_closed_forms.py` also reads formulas for a(n+1) or a(n+2), and equations such as
  `n*a(n) - (2*n-1)*a(n-1) + 3*a(n-2) = 0`, which it solves for the term that is furthest on. It only does that for RC, so
  the table of FM stays the same.
- **Choosing one:** `fit_formula` compares each term with what the known ones before it give. If an entry has both a
  recurrence and a formula without earlier terms, it takes the one that gets further. A recurrence can have up to 24 first
  terms, and a formula 4.
- **The largest n** is exact up to 100, because the terms can double their length with each n. A000278 ends at n = 45.
- **In the code:** A003687, A003820, A003821, A004208 and A002121 are formulas too, but they couldn't be read, or there
  are too few terms to choose one by. A002987, A003318, A003044, A003045 and A004978 have a few lines each.
- **A002987:** the name says "for all 1 < k < n", but the terms also need k = 1. Without it, a(4) would be 2, not 4.
- **Left out of RC-1:**

  | Sequence | Why |
  |---|---|
  | A000458 a(n) = sigma(a(n-1)) + sigma(a(n-2)) | its b-file needs the factors of numbers with up to 63 digits |
  | A003508 a(n-1) + 1 + its distinct prime factors | the last 253 terms of its b-file are above 2^63, too large for `factorize` |
  | A000916 smallest number with n + 2 letters in English | not a recurrence, and it needs the names of numbers |

### RC-2 to RC-63, from the entries

- **The table has 4,101 rows** for the 6,151 sequences of RC, 67 percent, in 268 KB. That includes those of RC-1. All of
  their terms match the OEIS, b-files included: 11.4 million terms.
- **Rules in words:** `scripts/oeis_rules.py` reads them, such as "a(n) = a(n-1)/2 if a(n-1) is even, otherwise
  3*a(n-1)+1" or "a(n) = smallest prime not yet in the sequence such that ...". It also reads "complementary equations"
  with a second sequence b(n), and has a row for all 247 of them.
- **A rule only counts if all of its sentence is understood.** Words that it doesn't know make it unreadable, so a
  condition can't get lost. Where a rule can mean several things, there are several suggestions, and `fit_formula` keeps
  only one that gives every known term.
- **The language** has conditions, searches such as `least(k=1,not(used(k)))`, and functions of all earlier terms for it.
  The header of `src/native/formulas.cpp` lists it all.
- **First terms:** up to 24 can be given, but the rule may be wrong for at most 6 of them. With more, a rule that is wrong
  could still pass.
- **Speed:** whole numbers below 2^63 have their own way through a formula, without `BigInt`, which is up to 10 times as
  fast for sums and searches. If anything overflows, that term is calculated the exact way. Sums also go on from those of
  the term before, as in FM, but not if they need which numbers were used, because that changes with each term.
- **Of the rows:** 1,112 have a sum or product, 596 use other sequences, 414 an "if", 268 the complement of a sequence,
  205 a search for the least or greatest number, 184 need to know which numbers were used, and 117 the digits.
- **Time:** at the largest n of each row, 3,005 of them take under a second on a cloud machine with four at a time, and
  89 over 5 seconds. 26 of these take over 10, so the calculator stops at its time limit there, such as A182559 at
  n = 100,000. Their work is counted too low, mostly for square roots and gcds of numbers with many digits. All batches
  took about an hour on 4 cores.

  | Left out | Sequences |
  |---|---|
  | a rule or formula, but it doesn't give the terms | 1,144 |
  | no rule or formula for a(n) that can be read | 717 |
  | too much work for all known terms | 92 |
  | too few terms to compare with | 57 |
  | gives only the first terms | 22 |
  | built in already | 17 |
  | wrong for too many of the first terms | 1 |

- **Why they don't give the terms:** many need primes or prime factors of numbers above 2^63, such as A007497,
  a(n) = sigma(a(n-1)). Others were read in part, or use a sequence that isn't in the code. By their names, 729 of all
  that are left out are about a smallest or least number, 466 have a condition, and 367 are about digits. These overlap.

## Digits of constants

- **CD-1: 94 of its 100 sequences are native,** 8 from before and 86 new. All of their terms match the OEIS, b-files
  included.
- **6 are left out:**

  | Sequences | Why |
  |---|---|
  | A003671 Bohr radius, A003672 electron mass, A003673 fine-structure constant, A003675 neutron mass | They are measured, not calculated, so there is no algorithm. New measurements change their last digits. They are in the group "Physical constants" now, off the checklist |
  | A004748 and A004751, "Binary expansion contains 101" and "001" | They aren't constants. They are numbers with a property (NS), found by the word "expansion" in the name |

- **A row in the table is an expression and a base,** such as `22/7-pi` and 10. `src/native/constants.cpp` calculates it.
  The offset needs no special cases: it is always the number of digits before the point.
- **Roots don't use `big_root`,** which divides. Newton's method for 1 / a^(1/k) only multiplies, so sqrt(2) to 1,000,000
  digits takes 0.7 seconds instead of 2.8. It works for every k, which the k-th roots in CD-2 to CD-8 need.
- **Largest n** comes from the slowest part of an expression (`INGREDIENTS` in `constant_digits.cpp`), so a new row needs no
  measuring. P11.10 raised it for most.
- **Speed in 100 ms:** 47 of the 94 get to n = 10^5, 38 to 10^4, 7 to 10^3, A002210 to 10^2, and A003137 to 10^18.
- **Direct calculations** are in `tests/test_constant_digits.cpp`, in 11 parts, and go further than the b-files. For roots,
  r^k <= n < (r + 1)^k proves the digits. The others use another series.
- **`calculator.wasm`** grew from 762 KB to 822 KB.

### The table of constants

- **7,428 more constants come from their OEIS entries,** half of the family. `oeis_constants.py` reads expressions such as
  "Decimal expansion of 2*Pi/sqrt(3)." from the name, or "Equals ..." from the formulas. Lines that the entry calls a
  conjecture are left alone. `fit_constants` keeps an expression only if it gives every known digit, 25.6 million in all.
- **They don't go batch by batch,** because an expression can use the constant of another sequence, in any batch.
- **At least 15 known digits** are needed, so that a wrong expression can't fit by accident.
- **Offsets that don't say where the point is:** 41 entries give the digits of 10 x or x / 10, for example. Their
  expressions get a factor, such as `Gamma(1/4)^4/pi^3/10`, so that a(n) is what the OEIS has.
- **125 physical constants are off the checklist:** measured ones, and those that are exact by definition, such as the
  magnetic flux quantum. Unit conversions such as A224235, yards in a meter, stay, and so do the few that an expression
  already gives, such as A356476.
- **New in expressions:** any power, k-th roots, angles, hyperbolic functions, Gamma of a fraction, and zeta(s). Every
  one has a bound for its error. Over 5,000 random expressions were compared with mpmath, and none was off by more than
  its bound.
- **Whole numbers can't be told apart from numbers just below them,** so A104112 = 42^42 and A248622 = 2^-50 are left out.
  They belong to another family.
- **A k-th root with few places never ended** for some large k, such as 64, because Newton's method waited for an error that
  rounding alone kept too large. It uses at least 2 k places now.
- **`check_native` compares every digit with one calculation,** and computes some alone, halfway, a quarter of the way, and
  so on. With 40 of them, as for other sequences, checking this table would have taken hours. Now it takes 12 minutes on 4
  cores, so the full check takes longer than before.
- **These entries seem to be wrong,** so the sequences aren't native. Two programs, ours and mpmath, agree on other digits:

  | Sequence | What is wrong |
  |---|---|
  | A193087 | The end is rounded up: digits 99 and 100 are 3, 0 instead of 2, 9 |
  | A298813, A343308 | The last digit of the b-file is rounded up |
  | A352484, A352485 | The b-file is wrong from digit 5,086 or 5,087 on, of 10,001 |

- **`calculator.wasm`** grew by 26 KB, and the tables by 340 KB. The equations added 35 KB and 100 KB.

### Constants that solve an equation

- **1,827 more constants are solutions of equations,** such as "least x > 0 satisfying x^2 = 2*cos(x)", which becomes
  `solve(x^2-2*cos(x),1.0)`. The number at the end says which solution it is. `fit_constants` takes it from the known
  digits, with as few as possible: 2 are enough for nearly all.
- **How it works:** Newton's method, with about twice as many right digits in each step. The slope comes from the same
  code as the value: every operation works on a value and its slope together (`Sloped` in `constants.cpp`).
- **The error bound is proven, not estimated.** The last step uses the slope everywhere in a small range around the solution.
  If that can't be 0, there is exactly one solution in the range, and the step says how far off it can be (the interval
  Newton method). So double solutions, such as that of x^2 = 0, are refused.
- **Speed:** about 2.5 times as long as calculating the equation once, because all steps but the last need few digits.
- **Compared with mpmath:** 1,597 times, with random solutions to 400 places. None was off by more than its bound.
- **23 b-files with 10,000 digits are wrong near the end,** after digit 8,400 at the earliest, so these sequences aren't
  native. mpmath gives other digits from exactly the same place on as we do, each time. The files probably ran out of
  precision:
  A198866, A199082, A199962, A199963, A200004, A200010, A200013, A200109, A200119, A200127, A200133, A200225,
  A200233, A200288, A200289, A200292, A200294, A200303, A200304, A200307, A200611, A201586, A201738.
- **A105172** isn't native: the last digit in the OEIS, number 100, is rounded up.
- **What is left,** by words in the names: about 960 infinite sums and 180 products, 540 sums and products over primes and
  other sets, 310 values of zeta and similar functions, 230 integrals, 180 continued fractions, and 3,100 others.

### Constants that are infinite sums or products

- **543 more constants are sums or products,** such as `sum(1/(2^k+1),1)` and `product(1+1/factorial(k),0)`, where the
  last number is the first k.
- **When it ends is proven.** `growth.cpp` follows bounds through the term: how large and how small each part of it is for every
  k from some K on. These show that all terms from K on, added up, are less than 1 / 10^places. If they can't, the sum is
  refused. 1/k^2 is too slow for this, and so are most sums over primes.
- **Three ways to calculate a term,** the fastest that works, see `terms.hpp`:
  1. From the one before, by multiplying and dividing by short numbers, if it only has factorials, powers and polynomials
     in it. 1/k!: 43,000 places in 0.4 seconds.
  2. As an exact fraction, if it only has whole numbers in it, divided once. 1/(2^k+1): 3,700 places in 3 seconds. The
     division leaves out digits that can't matter, which made it 4 times faster.
  3. With rounded numbers. These go up to 250 places, because a number above 10^308 would make the error infinite.
- **The largest n** depends on how many terms it takes, so that a list takes about 5 seconds.
- **Two identities make 20,000 terms into 150:** `constants.py` writes sum 1/(c^k-1) as Clausen did, and product 1-1/c^k with
  the pentagonal number theorem. All digits in the b-files match, up to 20,000.
- **A closed form comes first.** `constants.py` only tries sums once it finds no more expressions without them.
- **Mistakes in the OEIS,** where exact fractions give other digits: A261114 from digit 43 on, and the b-files of A248678 from
  digit 439 on and of A073009 from digit 9,997 on, the last 5. The latter two are native, with the definition (D25).
- **What is left:** those that converge too slowly, see below, and 43 that have more digits in their b-file than these limits, such as
  1/Fibonacci(k), sigma(k)/2^k and zeta(k)/k!.

### Sums and products that converge slowly

- **81 more constants,** such as the sum of 1/(k^2+1) or the product of cos(pi/k). Adding up the terms would take forever.
- **Power series in 1/k:** `expansion.cpp` reads the term as a power series in m/k for a whole m, and keeps a bound for the
  sizes of all coefficients that it leaves out. So the rest of the sum, from some k on, is a sum of c / k^s. The
  Euler-Maclaurin formula gives each of those, and its error is smaller than the next part.
- **With (-1)^k in it,** the even k and the odd k each have their own series. Each half can have a multiple of 1/k, which only
  cancel together, as in 1 - 1/2 + 1/3 - ...
- **The coefficients of 1 and 1/k have to be 0,** or the sum wouldn't converge. The calculator only knows them up to a tiny
  error, so it refuses the sum if they can't be 0. That they are exactly 0 follows from the OEIS giving a value.
- **The largest n** is 3,000 if the terms are fractions and 500 otherwise.
- **Mistakes in the OEIS:** the entries of A372837, the sum of sin(pi/k^2), and A372838, that of 1 - cos(pi/k^2), from digit
  27 on. Series with zeta values give the same digits as the calculator.
- **What is left:** those with log(k) or roots of k in them, about 70. For primes, see below.

### Sums and products over primes

- **220 more constants,** such as Artin's constant, the product of 1-1/(p(p-1)), and the prime zeta function at 2 to 9.
  Another 16 can be computed from those, such as A065493, which is (1 + A065474)/2.
- **The method:** `prime_sums.cpp` writes the term as a power series in 1/p, as above. So the rest only needs the sums of
  1/p^s over the primes above some n. Those come from log(zeta(s)), without the part of the primes up to n, by Moebius
  inversion. All zeta(s) are computed together, with the same weights.
- **The largest n** is 2,100 for powers of 1/p, 1,300 for other fractions and 1,100 for functions such as cos(pi/p).
- **Reading them:** entries write a set of primes in many ways, such as {primes p}, {p prime > 2} or "over the primes p".
  `oeis_constants.py` turns all of them into one.
- **Mistakes in the OEIS:** the entry of A175639 is wrong from digit 100 on. Another program, with the prime zeta function,
  gives the same digits as the calculator. The last digit in the b-files of A005597 and A085964 is rounded up, and in that
  of A179119 it is 6 instead of 8. These three count with the right digit (D28).
- **What is left:** those with log(p), about 40, with roots of p, about 8, and over the primes of a class, such as 1 mod 4,
  about 75. Four have b-files with 5,000 digits or more.

### Constants that the first passes left over

- **556 more constants,** by reading the 4,446 entries that were left over better. 347 are solutions of equations, 189 sums or
  products, and 20 neither.
- **Special functions** become sums, products or equations that the calculator already knows, in `special_functions.py`: erf,
  the exponential, sine and cosine integrals, Bessel functions I and J, Lambert's W, elliptic integrals, the
  arithmetic-geometric mean, polylogarithms, zeta(s, a), polygamma functions at fractions, and hypergeometric functions
  with simple fractions. The tests compare 37 values with mpmath.
- **Elliptic integrals are ambiguous:** K(x) can mean the modulus x or the parameter x. The script tries both, and the
  digits decide.
- **Maxima, minima and shortest segments,** in `calculus.py`: it writes the derivative, and the place is where that is 0.
- **Definitions in words:** "where t is the constant A058265", "where c is the largest root of 4*x^3-3*x-1/2", or "the solution s of
  s/c = 3/2, where s = arclength and c = chord length on the unit circle".
- **Equations inside of an expression,** such as `2*arccos(solve(f,?))`: the digits don't show the solution, so
  `fit_constants` looks for all of them between -1000 and 1000, and keeps the one that gives every digit.
- **A195471** isn't native: its entry starts at n = 0 and its b-file at n = 1, so both can't be right. The digits agree.
- **Probably wrong in the OEIS,** so these aren't native:

  | Sequence | What is wrong |
  |---|---|
  | A197013, A197030 | The last digit, number 100 |
  | A195289 | The digits are those of the triangle 5, 12, 13 |
  | A195368, A195380, A195389, A195398, A195406, A195410, A195498 | The sums don't fit their definition |

- **What was left,** 3,890, by their names or the reason: 260 sums and products that converge too slowly, 150 of them with
  logarithms or roots, about 380 limits and asymptotic constants, 200 integrals, 140 Engel and Pierce expansions, 120 with
  primes in classes or L-functions, and 50 derivatives of zeta. 335 entries state no formula that looks like one. The next
  two sections say what happened to them.

### Engel, Pierce and Egyptian expansions

- **104 of 135 sequences,** such as A028254, the Engel expansion of sqrt(2), with every right term. They write a
  constant as a sum of unit fractions: 1/a + 1/(a b) + 1/(a b c) + ... (Engel), the same with alternating signs
  (Pierce), or 1/a + 1/b + 1/c + ... (Egyptian), each time with the largest fraction that fits.
- **They use the expressions of the constants,** with the same script and the same kind of rows as continued fractions.
- **The product of n terms has about 0.217 n^2 digits,** so 2,050 terms need nearly a million, the limit. The terms of
  Egyptian fractions, and of the Pierce expansions of square roots, double their length each time, so there are at most 24.
- **Several steps at once:** the first few limbs decide some steps, and then the whole number takes these together. 2,000
  terms take 2 seconds.
- **Four b-files are wrong in their last two terms,** probably because they were made from too few digits: A006784 (pi),
  A014012 (1/pi), A059176 (the square root of 5) and A118326 (tanh(1)). mpmath gives the same terms as the calculator, so
  they are native, with the definition (D31).
- **Too long to check:** those with 1,000 terms for Euler's constant, tan(1) or cot(1), A028259 with 2,406 terms, A096167
  and A195601.

### What went where at the end of P9.3

| Where | From CD and CF | What they are |
|---|---|---|
| P9.13 | 238 | Slow sums and products with logarithms or roots, also over primes, and zeta at fractions |
| P9.14 | 160 | L-functions, and primes in classes such as 1 mod 4 |
| P9.15 | 162 | Derivatives of zeta: also the Stieltjes and Glaisher-Kinkelin constants, Barnes G and Li's criterion |
| Stay as they are | 117 | The calculator has the method, but 99 have more published terms than are practical, and for 18 a term in the OEIS is probably wrong |
| Native after all | 13 | Four have a wrong b-file (D31). The others need constants that became native later, such as A074961, the continued fraction of a mean of 2 and 3 |
| UN | 3,583 | Everything else, see P9.12. At first 4,169, but the readings of P9.13 to P9.15 fit 586 of them |

So what is still open in CD and CF is for P9.13 to P9.15, or is in one of the lists in this file.

### Zeta functions, L-functions and slow sums: P9.13 to P9.15

- **357 of the 560 sequences,** 342 constants and 15 continued fractions, with the seven wrong b-files below, such as
  A257898, the sum of (-1)^k/log(log(k)), A402020, which is L'(1, chi_13)/L(1, chi_13), and A387052, where zeta'(x) is 0
  for the second time below 0.
- **And 599 others** that the new readings fit: 586 that P9.3 had left for UN, 570 constants and 16 continued fractions,
  such as A020777, -Gamma'(1/4)/Gamma(1/4), and A074957, the arithmetic-geometric mean of pi and e, and 13 more in CD, such
  as A007525, log_2(e). Their steps no longer move them, so 956 are new in all.
- **Zeta functions,** in `zeta_functions.cpp`: zeta(s), zeta(s, a) and their derivatives, written `zeta(s,a,m)`, the
  Stieltjes constants `stieltjes(m)` and `stieltjes(m,a)`, and `L(d,s)` and `L(d,s,m)` for the character kronecker(d, .).
  All come from the Euler-Maclaurin formula, with a proven bound for its error, and all derivatives at once.
- **Large s:** zeta(s, p/q) and L(d, s) need about s log10(q) more places, because q^s is large. Above 150 more, the
  calculator refuses.
- **Primes of a class,** such as p = 1 (mod 4): `prime_sums.cpp` takes the sums of p^-s over each class from log L(s, chi)
  for the characters chi mod q, by Moebius inversion. With log(p)^r in the term, derivatives in s give them.
- **Slow sums with log(k)^r,** such as the sum of log(k)/k^2: the term is a series in 1/k for each power of log(k), up to
  log(k)^5, and the rest of each is a derivative of the zeta function. The largest n is 450.
- **Alternating sums,** such as that of (-1)^k/log(k): with the weights of Cohen, Rodriguez Villegas and Zagier, n terms are
  off by less than 2/5.8^n times the first one, if (-1)^k times the term is a completely monotone function. The type
  `Shape` proves that from the expression, with the rules for such functions in Schilling, Song and Vondracek, "Bernstein
  functions". The largest n is 1,000. 1/(k - log(k)) is completely monotone too, but the rules can't show it.
- **Reading the programs,** in `oeis_code.py`: RealDigits and N in Mathematica, and the PARI lines, with names that
  stand for an expression, `With`, `FindRoot` and PARI's `solve(x = a, b, f)`. And in the names: L(1, chi_{-4}) and
  L'(1, chi_{-4}), chi3 and chi4, the Landau-Ramanujan constant, Bernoulli and harmonic numbers, and LogGamma.
- **Zeta at numbers that aren't fractions,** such as zeta(pi), are half as fast as at fractions: 7 seconds for 5,000 places.
- **These entries seem to be wrong,** so they aren't native. mpmath gives the same digits as the calculator:

  | Sequence | What is wrong |
  |---|---|
  | A337606 | Its digits from number 97 on |
  | A337608 | The last digit, number 106, is rounded up |
  | A368645 | Its digits from number 101 on |

- **And these b-files,** which the developer decided are wrong, as in D28 and D31, so they are in `tools/wrong_bfiles.csv`
  and the seven count with our digits. mpmath gives the same digits as the calculator for all of them:

  | Sequence | What is wrong |
  |---|---|
  | A086035, A086036, A086038 | From digit 432, 518 and 689 on. The Mathematica program in the entries stops after 60 terms of its series, because its test is the wrong way around |
  | A266554, A266555, A266563, A271174 | The last digit is rounded up |

- **Too many terms to check:** 23 constants and 3 continued fractions publish more terms than are practical, such as
  20,000 digits of A211113, -zeta(-1/2). The first 200 digits of the constants fit, so they stay in CD and CF, with the 3
  entries in the first table above.
- **What moved to UN,** 174: 62 with no expression that can be read, 41 slow sums with log(p) or a root of p over the primes,
  or with log(k) in a denominator or a power, such as 1/(k log(k)^2), which would need the integral of the term, 36 other slow
  sums such as cos(k)/sqrt(k), 20 limits, 8 whose expressions give other digits, and 7 others, such as Gamma(-1/rho) in
  A247605, which needs Gamma at a number that isn't a fraction.

## Continued fractions

- **CF-1: 79 of 100 sequences,** such as A001203, the terms for pi, and A002485, the numerators of its convergents. All
  743,425 published terms match, up to 20,000 for each.
- **The constant is an expression,** as for digits. `continued_fractions.py` reads it from the name. If the entry only names
  the constant, such as Khinchin's, but says which sequence has its decimal expansion, it uses the expression of that one.
- **Which terms are certain:** the calculator has a lower and an upper bound for the constant. It runs Euclid's algorithm
  on both, and keeps the terms that they have in common. No number between them can start with other terms. The tests prove
  5,000 terms of roots and of pi in another way, with whole numbers only.
- **The largest n** is 150,000 for the terms, in about 3 seconds, or less if the constant is slow: 5,820 for Khinchin's. A
  term needs 1.03 decimal places on average. For e, tan(1/k) and tanh(1/k), the terms get larger and larger, so there it is
  40,000 or less. Convergents go up to 20,000, where they have about 10,000 digits.
- **Entries begin with different terms.** Some leave out a first 0, and some convergents begin with 0/1 and 1/0. The table
  says where, such as `numerators -2`.
- **What is left in CF-1:** 21 sequences.
  - Periods of continued fractions, such as A003285, and others that aren't about one constant: 14
  - Cahen's constant, which has a recurrence for its terms: A006279, A006280 and A006281
  - Lehmer's constant, a sum over a recurrence: A002665, A002794 and A002795
  - The Gauss-Kuzmin-Wirsing constant: A007515

### CF-2 to CF-27

- **1,284 more sequences,** all with the same method, so 1,363 of the 2,656. All 6,345,740 published terms match,
  except for 47 in the four wrong b-files below.
- **They need the newest table of constants,** so the step for it comes before the one for continued fractions.
- **"Cf. A014571" is enough** to find the constant, if that sequence has digits and there are at least 30 known digits to
  compare. Many entries don't say that it is the decimal expansion.
- **Equations need a start,** and it comes from the first 30 terms.
- **Mistakes in the OEIS.** Other programs, mpmath and PARI, give the same terms as the calculator:

  | Sequence | What is wrong |
  |---|---|
  | A225572 | b-file: term 378 is 1105, not 110, so a digit is missing |
  | A048296, A065645, A224579 | b-file: the last 14, 13 and 29 terms, because it was made from about 1,000 digits |
  | A078076, A078077, A078086, A078088, A386927 | entry: the last 1, 8, 6, 1 and 1 terms |

  The first four are native, with the definition (D29). The other five aren't.
- **What was left:** 1,293 sequences.
  - Over 1,000 aren't about one constant: periods for sqrt(n), power series of continued fractions, generalized ones, and
    positions or records of terms. The next section has 229 of them.
  - Digits written one after the other, such as Champernowne's constant in several bases: about 40
  - Constants that aren't native yet, such as Feigenbaum's
  - Seven with b-files that are longer than practical: A051007, A062072, A062093, A069285, A076391, A159672 and A230767

### Continued fractions of many numbers

- **108 sequences about sqrt(n)** in `square_roots.cpp`, such as A003285, the length of the period. The next term only needs
  whole numbers. For most statistics, n goes up to 10^14, where a period has millions of terms.
  - **Half of a period is enough** for its length, because it is a palindrome.
  - **Numbers with a given period** come from a congruence: A071296 is the least n where the period of sqrt(n) has n ones
    and then another number, and A351139 the same for 1, 2, ..., n, ..., 2, 1.
- **121 sequences about rational numbers** in `rational_fractions.cpp`: harmonic numbers, (1 + 1/n)^n, (3/2)^n, Bernoulli
  numbers, prime(n+1)/prime(n), all k/n for a given n, and others.
  - **Euclid's algorithm in halves** makes long ones practical: 150,000 digits take 0.2 seconds. The continued fractions of
    constants use it too.
  - **n [n; k, ..., k, n] = [x; ..., x]** (A213648 and similar ones) holds for the first m where n divides a term of a
    generalized Fibonacci sequence.
- **Probably wrong in the OEIS,** so these aren't native:

  | Sequence | What is wrong |
  |---|---|
  | A213893 | 2503 is missing. The least number of 4's for it is 2503, by definition |
  | A213899 | 983 is missing, in the same way with 10's |
  | A091655 | The terms are those for 2, 3, 4, ..., but it starts at n = 1 |

- **Too slow for all published terms,** although the method is there: A069655, A069880, A069887, A070267, A071529, A081837,
  A288184 and A288185 have 10,000 terms with numbers of up to 40,000 digits, or longer periods. A057213 and A138324 need
  e^n and pi^n up to n = 10,000. The last terms of A070903, A071971, A071972, A073098, A091656, A109670 and A336089 are far
  out in a search.
- **More for the same code:** about 520 sequences in NS are numbers k where the period of sqrt(k) has a given length, a given
  number of ones, or a given least or central term.

## Divisors and factors

- **FF-1: 82 of the 93 to do are native,** so 87 of the 98 in the batch. All 425,551 published terms match, 421,440 of
  them in b-files.
- **Three files, so that `formulas.cpp` stays as it is:**
  - `src/native/factor_formulas.cpp`: 33 formulas as text, such as `n!*A003418(n+1)`, and four generating functions for
    MacMahon's generalized sums of divisors, A002127 to A002132. Newton's identities write them with sums of powers of
    x^m / (1 - x^m)^2.
  - `src/native/factor_sequences.cpp`: 25 functions for one term at a time: divisors in residue classes, products and
    counts of numbers coprime to n, the sums of phi and mu with a sieve up to n^(2/3), Wallis's numerators, Cotes's
    denominators, the longest runs of quadratic residues, Kummer's theorem for the rows of Pascal's triangle, class
    numbers and genera of quadratic fields, coprime chains, and prime tournaments.
  - `src/native/factor_searches.cpp`: 20 searches and lists: sweeps with a sieve that factors block by block, Størmer's
    numbers, the values of phi, sigma, lambda and m - phi(m), superabundant numbers, and superior highly composite and
    colossally abundant numbers.
- **Formulas from the entries:** A000441, A000477 and A000499 are sums of k^e sigma(k) sigma(n - k). They use the closed
  forms with sigma and sigma_3 (Oudra), so they reach 2^63 instead of about 10^6. A002716 uses the recursion in its
  "Formula" section (Somos), and A002638 Irvine's formula with the number of tournaments. They are marked as from the
  OEIS.
- **Records:** superabundant numbers use the search of A002182 with sigma(n) / n. The same argument bounds the
  exponents, as the comment in the code shows. Superior highly composite and colossally abundant numbers multiply the
  primes of the critical values of epsilon in order. If two of these were too close to tell apart, it would stop with an
  error. Up to n = 30,000 that doesn't happen.
- **Lists:** most searches have a list of all terms too, and the lists that start over for each term are marked
  `slow_alone`. Without that, `check_native` swept once for each term: A005236 alone took over a minute.
- **Time:** at the largest n, under 6 seconds for every row on a cloud machine, most under 1. The searches stop at n =
  10^5 to 2 x 10^7, the factorials where a number passes 10^6 digits, and A002088 and A002321 at n = 10^10, because the
  sieve up to n^(2/3) takes memory.
- **Direct calculations** are in `tests/test_factor_sequences.cpp`, in 22 parts. Second methods: Dirichlet's class
  number formula, Zagier's reduced forms for real quadratic fields, Gaussian elimination for the Newton-Cotes weights,
  Neder's sums for coprime chains, all tournaments on up to 6 nodes, and known values of the sums of phi and of
  Mertens's function up to 10^10.
- **A lesson:** a global `struct Fraction` in a test broke the engine, because `expressions.hpp` has one too, and the
  linker kept one of the two constructors. Helpers in tests go in an anonymous namespace.
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A000946 Euclid-Mullin | needs the factors of numbers with over 100 digits |
  | A001599, A001600 harmonic numbers | the b-file goes to 6 x 10^19 |
  | A002025 amicable pairs | the b-file goes to 10^17 |
  | A002093 highly abundant numbers | the b-file goes to 7 x 10^27, and their primes don't have to be the first ones |
  | A002189 pseudosquares | the b-file goes to 2 x 10^26 |
  | A002975 primitive weird numbers | the b-file goes to 1.6 x 10^12 |
  | A003421 records of L(1) | needs L-functions to high precision; the entry says its table is incomplete after 1654 |
  | A003458 Erdős-Selfridge function | the b-file goes to 6 x 10^31 |
  | A005326 permanents of the coprime matrix | needs the structure that Sah and Sawhney found, up to n = 74 |
  | A005670 Mrs. Perkins's quilt | needs an exhaustive search of dissections |

### FF-2

- **91 of the 98 to do are native,** so 93 of the 100 in the batch. All 975,765 published terms match, 970,042 of them
  in b-files.
- **Where:**
  - `factor_formulas.cpp`: 32 more formulas, such as `A000005(A000040(n)-1)` and the Moebius transform of A000670. Four
    are from the "Formula" sections: A005681 (Irvine), A006580, A007817 and A013928.
  - `factor_values.cpp`, new: the gcd and lcm of two of n, d(n), sigma(n) and phi(n), the numerators and denominators
    of sigma_{-k}(n), other functions of the prime factors, recursions over divisors, three squarefree words from
    substitutions, and A016021, the orders of 1 to n in which each number comes after its divisors.
  - `factor_searches.cpp`: 15 sweeps, lists and least numbers, and the highly powerful numbers, A005934.
  - `factor_sequences.cpp`: A006643, a class number.
- **Highly powerful numbers** use the search of A002182 with the product of the exponents. A record has no exponent 1,
  and if r is the smallest prime it lacks and p^j > r^2, the exponent of p is at most 2j - 1: otherwise p^(e - j) r^2
  would be smaller with a product at least as large.
- **The values of phi with repeats** (A007614, A014197) come from a count for all values at once: one odd prime after
  the other, it adds count(v) to count(v (p - 1) p^(e - 1)), going down through v. Then the powers of 2.
- **A016021** goes through the sets of numbers up to n / 2 that hold the divisors of each member. The larger numbers
  divide none, so it only keeps how many of them are placed: each one can come at any time after its divisors. n = 45,
  the end of the b-file, takes 0.8 seconds.
- **Time:** under 6 seconds for each row at its largest n. The slowest are A013928 at n = 2 x 10^12, 5.5 seconds, and
  A015975 at n = 48, 5 seconds, where the least k is 34,591,207. Recursions with 128-bit numbers stop where the terms
  pass 2^120: A007551 at 200,000 and A007557 at 180,000.
- **Direct calculations** are in `tests/test_factor_values.cpp`, in 11 parts. Second methods: Dirichlet's class number
  formula, a Dirichlet series multiplied out factor by factor for A007896, the orders of all subsets for A016021, and
  the words letter by letter through the lengths of the images. Long lists are compared all at once, because
  `check_function` computes each term alone, which builds the list again.
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A005680 a squarefree ternary word | no definition: the entry only says it is "apparently essentially the same" as A036582 |
  | A006145, A006146 Ruth-Aaron numbers | the b-file goes to 2 x 10^9, too far for a sweep |
  | A007592 hyperperfect numbers | the b-file goes to 10^13, and a search would need a proof that it misses none |
  | A007626 sigma of superabundant numbers | the b-file needs those of up to 1,000 digits: over a minute |
  | A007691 multiply-perfect numbers | the b-file goes to 10^300 |
  | A015705 odd n with phi(n) sigma(n) a square | the b-file goes to 5.5 x 10^8: a sweep takes 24 seconds |

### Formulas across all batches

- **1,845 of the 12,201 to do in FF** are in `formulas.txt` (98,477 bytes), from running `scripts/formulas.py` across
  all 126 batches (closed-form formulas only, skipping compiled-in `FF-1` and `FF-2` sequences).
- **Reader additions (`scripts/oeis_closed_forms.py`):** added native sequence names commonly used in divisor and factor
  entries: `PrimeNu` (A001221), `PrimeOmega` (A001222), `CatalanNumber` (A000108), `sopf` (A008472), `sopfr` (A001414),
  `CarmichaelLambda` (A002322), `usigma` (A034448), `pod` (A007955), `issquarefree` (A008966), and `isprime` (A010051).
- **Work accounting (`src/native/divisors.cpp`, `src/native/primes.cpp`):** `factorize()` and the Miller-Rabin helpers
  (`is_it_prime`, `prime_after`, `index_if_prime`) previously did not tick `Limits` for trial division or `is_prime()`,
  causing `find_largest` in `fit_formula` to overestimate `largest` on sums over `phi(k)` or `isprime(k)` (such as
  `A049690` and `A063960`) and stall worker threads. Ticking `Limits` for trial division, `is_prime()`, and Pollard's
  rho steps brought those sums to realistic bounds and kept all worker threads balanced.
- **Left out:** 5,895 suggested formulas didn't match the terms, 4,297 entries had no readable formula for `a(n)`, 141
  took too much work, 22 matched only the first terms, and 1 had too few terms to compare with.

## Digit functions

- **DF-1: 93 of the 98 to do are native,** so 95 of the 100 in the batch. All 423,336 published terms match, 418,939 of
  them in b-files. `check_native` takes 15 seconds for them.
- **All in `src/native/digit_sequences.cpp`,** so that `digits.cpp` stays as it is:
  - **34 digit sums and reversals** of 2^n, n^k, F(n), Catalan, Bell and up/down numbers, n!, phi(n) and figurate
    numbers, and n! without its zeros at the end, from one table. The Bell numbers come from the Bell triangle as a
    list, because a single one takes as long.
  - **Places in a stream of digits,** such as the digits of the squares (A001191) or the labels of a ruler (A001073),
    count the numbers with 1, 2, 3, ... digits first, so they reach n = 10^17 without writing the stream. For the digits
    of the powers of 2 (A000455), it goes through the powers one by one, up to n = 10^10.
  - **Numbers with some digits** are a number in another base: n in bijective base 6 for the digits without loops, and
    a mixed base for half of a strobogrammatic number. Their complements, A001746, and A000966, the numbers of zeros that
    no factorial ends in, use bisection with a count.
  - **Periods of 1/m** are the order of 10 mod m. For 1/n! (A000976), it is the least common multiple over the prime
    powers p^e in n!, where the order mod p^e is t p^(e - s), with t the order mod p and p^s exactly dividing 10^t - 1.
  - **Iterations** are lists: seven look-and-say sequences in base 10, four in bases 2 and 3, RATS, Iccanobif numbers
    and others. Look and say stops where a term passes 10^6 digits, RATS and the Iccanobif numbers at n = 20,000.
  - **Words:** the names of numbers in US English, without spaces or hyphens, sorted in groups by length, and the
    chisel strokes of Roman numerals up to 3999.
- **Two names are easy to misread:** A001369 cuts 1234567891012345678910... into blocks, so the 11 digits
  of 1 to 10 repeat, not the digits of all numbers. A004042 rotates each period so that it starts with its first digit
  that isn't 0: 1/17 gives 5882352941176470, not 588235294117647.
- **Direct calculations** are in `tests/test_digit_sequences.cpp`, in 17 parts. Second methods: Seidel's boustrophedon
  for the up/down numbers, the sum of binomials for the Bell numbers, the greedy definition of Szekeres's sequence,
  long division for periods, square roots digit by digit as by hand, Sale's spigot for the digits of e, and the closed
  forms in the entry of A004000 for terms up to n = 10,000.
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A002069 palindromic pentagonal numbers | the b-file goes to 10^40 |
  | A002779 palindromic squares | the b-file goes to 10^45 |
  | A002781 palindromic cubes | the b-file goes to 10^52 |
  | A003098 palindromic triangular numbers | the b-file goes to 10^46 |
  | A004099 digit sums of the up/down numbers | the b-file needs A000111 up to n = 10,000, where the numbers have 33,000 digits, and the tangent and secant numbers take 4 seconds at n = 3000 |

- **DF-2: all 100 are native.** All 560,063 published terms match. `check_native` takes 4 seconds for them.
- **91 are in `digit_sequences.cpp`,** most of them in groups:
  - **Without a digit:** "Omit 1's from n" (A004176 to A004184) gives 0 if no digit is left, and "Delete all 2's from
    the sequence" (A004720 to A004728) skips such a number. So for a(n), those are counted first.
  - **Sums without carries** in bases 3 to 12, and powers of 2 and 3 in other bases. Those in bases above 10 are finite
    lists of 7 to 14 terms, because the entries end before the first digit that isn't decimal.
  - **Sorted reversals** of the Fibonacci numbers and of n! (A004170, A004192) need to know when all later ones are
    longer. n! ends in fewer than n/4 zeros, and F(n) in at most log5(n), which gives a bound that grows.
  - **From half of n:** A005536 has such a recurrence as its definition. A006583, the sum of k OR (n - k), has one for
    the sum of k AND (n - k). Both only need the binary digits of n.
- **9 are in `src/native/digit_searches.cpp`:**
  - **Lengths and digit sums of the look-and-say terms** (A005341, A004977) go up to n = 20,000, where a term has about
    10^2302 digits. By Conway's splitting theorem, the terms from the 8th on consist of 91 pieces that develop
    independently, so it only counts these.
  - **Flimsy numbers** (A005360): the least number of ones in a multiple of n comes from a walk through the remainders
    mod n, where doubling is free. No bound for the multiple is needed, which for n = 67 is 128207979 n.
  - **Kaprekar triples** (A006887) are solutions of q^3 = q mod 10^k - 1: 0, 1 or -1 modulo each prime power in it. The
    list ends after 3,060 terms with all those up to 18 digits, because 10^19 doesn't fit in 64 bits.
  - The rest are Harshad and Smith numbers, repfigits, octal palindromic primes and palindromic tetrahedral numbers. The
    entry of the last one (A006030) has only 5 terms, so it ends there.
- **Names in DF-2 that are easy to misread:** A006920 counts numbers, not digits, so a count of 11 is one 11 and not two
  1s. This only matters from the 14th term on. A006556 starts at n = 3 with p = 3, and from n = 4 on, p is the n-th
  prime. A006576 doesn't say what a "primitive" repfigit is. Not being a multiple of a smaller one with as many digits,
  and having digits without a common factor, give the same terms up to n = 32, where it ends.
- **Direct calculations for DF-2** are in `tests/test_digit_searches.cpp`, in 22 parts. Second methods: the linear
  recurrence of the look-and-say lengths, found with Berlekamp-Massey from 250 terms and checked mod a prime up to n =
  5,000, sums of powers of 2 mod n for the flimsy numbers, long division for the cycles, and Stephan's recurrence for
  A006583.
- **DF-3: 94 of the 97 to do are native,** so 97 of the 100 in the batch. All 631,003 published terms match, 625,684 of
  them in b-files. `check_native` takes about 10 seconds for them.
- **They are in `src/native/digit_patterns.cpp`.** What it shares with `digit_sequences.cpp`, such as orders mod m and
  look and say, moved to `digit_tools.cpp`.
  - **Sets of digits:** numbers with a 9 or with an even digit come from bisection with a count of the numbers without
    one, so they reach n = 10^18.
  - **First digits** of 2^n and n! (A008952, A008905) and the length of n! come from a lower and an upper bound with 60
    digits. If the two disagree, it stops with an error instead of a guess. 2^n reaches any n of 64 bits.
  - **The last digit of n! that isn't 0** (A008904) comes from the digits of n in base 5.
  - **Periods of 1/n** in bases 3 to 10 are the order of the base mod n, without the factors of n that divide the base.
  - **Primitive modest numbers** (A007627) a 10^k + b need a b that divides 10^k - 1, so it only goes through these.
  - **A008920** needs all i that give a small j = |i - (i backward)|, and these can be long. The entry says that j is at
    least 9 10^(L/2 - 1) for an i with L digits, which is where the search ends.
  - **Squarefree palindromes** (A012212) grow at both ends, and those that only differ in the names of the letters are
    counted together.
- **Direct calculations for DF-3** are in `tests/test_digit_patterns.cpp`, in 25 parts. Second methods: Gibbons's spigot
  for the digits of pi, logarithms for first digits, Legendre's formula for digit sums, long division for periods, and
  the substitutions 1 -> 2, 2 -> 21 for the Fibonacci words.
- **Left out of DF-3:**

  | Sequence | Why |
  |---|---|
  | A007498 periods that belong to a single prime | the b-file goes to periods of 6 digits, which needs prime tests of numbers that long |
  | A007573 asymmetric palindromic squares | the entry doesn't define the families, and the b-file counts numbers with 231 digits |
  | A007629 Keith numbers | the b-file has all 157 up to 45 digits |
  | A009944 left-right numbers | the b-file goes to 13 digits, and the search over p and q takes too long without a better idea |
  | A014367 Aronson's sequence in French | the terms after 73, 94, 280 and 548 don't fit the spelling of these ordinals, so the published terms can't be reproduced |
  | A014843 a sum mod n of sums mod n | by its name, it equals A014836, but the published terms are 1 less at n = 4, 8, 16, 32 and 64 |
- **DF-4: 97 of the 100 are native.** All 577,202 published terms match, 572,537 of them in b-files. `check_native`
  takes about 40 seconds for them.
- **They are in `src/native/digit_powers.cpp`,** except A022475, which is in `digit_searches.cpp` with the other
  look-and-say sums.
  - **The least k where b^k begins with n** (A018856 and others, also Fibonacci numbers, A020344) is the first multiple
    of log10(b) whose fraction is in a range. A method like Euclid's algorithm finds it without trying each k, so
    7^18839109 is no problem for n = 12345678. It searches a slightly smaller and a slightly larger range, and uses more
    places until both give the same k. n goes up to 10^17, because expressions only take whole numbers of 64 bits.
  - **A018232 and A018233:** m - k and m + k are divisors of a power of 10, and only a few of them can give a primitive
    solution.
  - **A016087** splits the digits into four quarters and looks for sums that cancel. Base 90 needs 16 digits and takes 2
    seconds.
  - **A018849 and A018885** try the digits of the root from the last one on. A018885 tries all roots with up to 21
    digits, which proves the terms up to 9 10^40.
  - **A022475:** with the digit first, the terms are those of A006751 backward, so Conway's pieces give their digit
    sums.
  - **A020665** is marked Unproven: nobody has proven that no larger power has no 0. It tries all powers with up to
    3,000 digits.
- **Direct calculations for DF-4** are in `tests/test_digit_powers.cpp`, in 18 parts.
- **Left out of DF-4:**

  | Sequence | Why |
  |---|---|
  | A016106 roots of palindromic squares that are "non-core" | the entry doesn't say what "non-core" means |
  | A018785 happy numbers without the nines at the end | the published terms are wrong from n = 11 on: it has 888888, but 178 is right, as the formulas in A001273 also say |
  | A023052 sums of equal powers of their digits | the b-file goes to 258 digits |
- **DF-5: 99 of the 100 are native.** All 651,269 published terms match. `check_native` takes 5 seconds for them.
- **They are in `src/native/digit_bases.cpp`,** except the endings of powers of 2 (A023406 to A023415), which are in
  `digit_powers.cpp` with the others.
  - **Numbers whose digits in some base are in order or all different** (A023745 to A023810) are counted by their length
    and then by each next digit, so the term for n = 10^11 takes no search. A023796, A023797 and A023803 to A023810 are
    finite, and end where the digits run out.
  - **Fractional bases** (A024629 to A024664) all follow from two numbers, p and q.
  - **A025016** sums the factorials with Horner's method, from the first one that ends in enough zeros.
- **Direct calculations for DF-5** are in `tests/test_digit_bases.cpp`, in 7 parts.
- **Left out of DF-5:**

  | Sequence | Why |
  |---|---|
  | A025491 sums of the digits of Lucas numbers in base 11 | the b-file needs all Lucas numbers up to k = 2,528,952, about 80 billion steps, so it takes minutes |
- **DF-6: 92 of the 100 are native.** All 370,436 published terms match. `check_native` takes about a minute for them.
- **They are in `src/native/digit_maps.cpp`.**
  - **Palindromes of the form a k^2 + b k + c** (A027574 to A028985, and A029806 in base 8) are searched from both ends:
    the last j digits depend on k mod 10^j, and they fix the first j digits, so k is in a small range. For L digits, that
    takes about 10^(L/4) steps. They go up to 26 digits, in about 2 seconds, and each digit more takes 3 times as long.
  - **Digits of roots** (A029683 to A029693) are the last digit of an exact root of a whole number. For A029684 to
    A029688, `check_native` takes 5 to 10 seconds each, as their b-files have 10,000 terms, and the root for n has n
    digits after the point.
  - **A029943** uses the formula of its entry, which says as a fact that the terms are the automorphic numbers times
    powers of 10. A direct search up to 10^6 finds the same ones.
  - **A028890:** by Carmichael's theorem, the product of the digits can only be 1, 2, 3, 5, 8, 21 or 144.
- **Direct calculations for DF-6** are in `tests/test_digit_maps.cpp`, in 9 parts.
- **Left out of DF-6:**

  | Sequence | Why |
  |---|---|
  | A027572 palindromes n^2 + (n + 1)^2 | the b-file goes to 35 digits, so the search takes about 10^9 steps |
  | A027676 to A027679 squares and roots of squares with only the digits 1, 4, 6 or 2, 4, 8 | the b-files and entries go to squares with 59 digits, and no fast enough method is known here |
  | A028335 digits of the Mersenne primes | the b-file needs their exponents up to 82,589,933, which takes far too long to check with Lucas-Lehmer |
  | A028987 and A028988 repdigits next to primes | they need primality proofs for numbers with up to 875 digits, and `is_prime` only goes to 64 bits |
- **Table-driven digit functions (P9.5.4, first whole-family pass): 754 sequences in `web/data/tables` (`kind = "digit"`,
  27.9 KB).** `scripts/digits.py` parses OEIS entries across all of `DF` and checks every candidate row with `check_native`
  against all published terms and b-files (~4 minutes total):
  - **`map` (303):** digit sums/power-sums, products, counts, lengths, runs, distinct digits/runs, first/last/max/min
    digits, digital roots, reversals, sorted digits, base representations, digit swaps, and digit omissions applied to
    `n`, linear functions, `n^e`, `b^n`, `n!`, `prime(n)`, `F(n)`, triangular numbers, and compiled-in native sequences.
  - **`circular` (147):** exact `BigInt` matrix-power trace `Tr(M^n)` for base-`b` circular `n`-digit numbers with
    adjacent digits differing by at most `d`.
  - **`iter` (108):** Reverse-and-Add, RATS, Sort-then-Add, reverse+k, add+reverse, and digit-increment iterations.
  - **`pal` (77):** direct $O(\log n)$ base-`b` palindromes (all, starting with a given digit, and linear transforms
    `(s(n) + c) / k`).
  - **`filter` (39):** direct $O(\log n)$ bijective/base-`k` construction for allowed-digit sets on `n`/`pos`, plus
    filtered multiples, squares, triangular numbers, and run-count congruences.
  - **`concat` (29):** `1..n`, `0..n`, `n..1`, `1..n..1`, and `n` concatenated with `n+k` across bases.
  - **`pow_first` (22):** powers of `b` with a given leading decimal digit.
  - **`frac_base` (17):** fractional base `p/q` representations and digit sums.
  - **`comp` (12):** compositions `A1(A2(n))` of compiled-in native sequences.
- **Direct calculations** for the table evaluator are in `tests/test_digit_table.cpp` (698 checks), and parser tests are
  in `tests/test_digits.py`.

## Cellular automata

- **CA-1: 92 of the 99 are native.** All 582,524 published terms match except one, and almost all are in 51 b-files.
  `check_native` takes 5 seconds for them. The batch is a mix, because it has the oldest entries:
  - **`elementary_automata.cpp`, 72:** rows of cells from a single ON cell. One class runs any of the 256 rules, 64 cells at
    a time, and an entry is a rule and what to read: the cells, their count, the middle, or a half as a number. Row
    300,000 takes 2 to 5 seconds. Rules 60, 90, 102 and 150 are powers of polynomials modulo 2, so a row is a product
    with one factor for each one of n in binary, and single cells and counts go to n = 10^18 or further. Also here:
    seven transforms of the primes by a rule, the blocks that a cell never goes through (A095950, A095951), and eight
    sequences that only have to do with automata.
  - **`automaton_cycles.cpp`, 10:** cycles on a ring of n cells. See below.
  - **`plane_automata.cpp`, 10:** automata on the square grid, five of them from n in binary, three patterns of Seeds, an
    ant, and the Schrandt-Ulam rule in a strip.
- **The definitions of A083843 and A085589 to A085596 aren't in their entries,** which only say "a certain class of
  automata" and name the paper of Martin, Odlyzko and Wolfram. So all rules that add multiples of a cell and its two
  neighbors, modulo 2 to 6, were compared with the terms. These fit all 28 to 50 terms of each entry:

  | Sequence | Rule |
  |---|---|
  | A085587, A085588 | the two neighbors modulo 2 (Rule 90), and with the cell (Rule 150) |
  | A085589, A085590, A085591 | modulo 3: the neighbors, plus the cell, plus twice the cell |
  | A085592, A085593, A085595 | modulo 4: the neighbors, plus the cell, plus three times the cell |
  | A085596 | Rule 150 plus the state two steps before, modulo 2 |
  | A083843 | the number of all cycles of Rule 90 |

- **Periods are found from a multiple of them:** a state is a polynomial modulo x^n - 1, and T(x)^p = T(x^p) modulo p. So
  the period divides p^i (p^s - 1), where p^s is 1 or -1 modulo n without its factors p. The primes of that number are taken
  away for as long as the state still comes back. It has to fit in 64 bits, so n goes up to 130, or 82 modulo 3.
- **A period of a diagonal of Rule 30 (A094605)** stays or doubles from one diagonal to the next, because each cell is the
  one above it, flipped if one of the two diagonals to the right is ON. The first 70 take 0.4 seconds.
- **Direct calculations** are in `tests/test_automata.cpp`, in 25 parts, cell by cell. Most go further than the b-files.
  These don't: A051023 (to row 10,100 of 100,000), A072272, A079314 and Seeds (to stage 150 or 130), A095950 and A095951
  (to blocks of 10 states), the periods on rings
  that are longer than 30,000, and those in a strip that are longer than 1750. For long periods on rings, powers of
  matrices show that a state comes back after the period, and not after the period without one of its primes.
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A018189 population of "Triangle" | the entry has no definition, and says so |
  | A019539 to A019543 steps from one unit vector to the next | the entries have no definition. In a trial, no rule that adds up to three cells on each side modulo 2 fit |
  | A085588 periods of Rule 150 | the b-file goes to n = 1000, which needs the prime factors of numbers such as 2^499 - 1 |

- **A006447(25) should be 124, not 62,** so the definition is used (D33). The other 51 terms match, up to a(52) = 26405,
  which only a right reading of the rule can give. With 25 columns, the rows repeat after 124, and after 62 only in the 15
  columns on the left. Two programs agree. The first one compares all cells that can still matter. It is the first wrong
  term in an entry, so `check_native` now also reads `tools/wrong_terms.csv`. The direct test finds all periods up to 1750
  for up to 53 columns.
- **Table-driven automata (CA-2 to CA-41): 3,563 more sequences in the table (`kind = "automaton"`, 134 KB) and A253908
  in `plane_automata.cpp`,** so 3,656 of the 4,033 sequences in CA are native. `scripts/automata.py` reads the rules and
  readings from the OEIS entries and checks every row with `check_native` against all published terms and b-files:
  - **2D 5-neighbor outer totalistic (3,023):** Rules 0 to 1023 on the square grid, simulated in one quadrant using
    4-fold symmetry, 64 cells at a time (`src/native/automaton_table.cpp`). An `outside` bit tracks the background for
    odd rules, and unused tail bits in each word hold `outside`. Covers ON counts, partial sums, first differences,
    stage `2n`, alternating ON/OFF counts, and the x-axis and diagonal in both directions and bases, up to stage 2,500
    (1 to 2 seconds native).
  - **1D elementary (517):** Rules 0 to 255, 64 cells at a time, up to row 300,000. Covers triangles of cells (including
    inverted starts for A226463 and A226464), rows in base 2 and base 10, ON/OFF counts, partial sums, first differences,
    and middle columns.
  - **2D 3x3 parity rules (`OddRule`, 23):** counts `P(x, y)^n mod 2` in O(log n) up to `2^63 - 1` by splitting
    `Q(x, y) * P(x, y)^b` into four parity cosets on the 15 nonzero 2x2 masks.
  - **A253908** (partial sums of Rule 614, A072272) uses an O(log n) binary-digit sum in `plane_automata.cpp`, because
    its b-file goes to n = 8,192.
- **Direct calculations** for the table simulator are in `tests/test_automaton_table.cpp` (naive cell-by-cell 1D rows,
  full-grid 2D simulation without symmetry or bit packing across the 64-bit word boundary at stage 72, and sparse
  cell-by-cell `OddRule` simulation), and parser tests are in `tests/test_automata.py`.
- **By hand, 315 of the 377 that were left (P9.11.9),** so CA has 3,971 of its 4,033. All 2.4 million published terms match,
  except three that are wrong in the OEIS.
  Six files, by what they share:
  - **`polynomial_automata.cpp`:** odd rules, where a stage is a power of a polynomial modulo 2. The count at stage n follows
    from the binary digits of n and a few helper polynomials, for any neighborhood in up to 4 dimensions and on hexagons
    and triangles. So n goes to 10^18.
  - **`automaton_sums.cpp`:** sums of c^(ones of k in binary), and toothpicks from recurrences by the highest digit. Many
    entries of one author are a multiple or a quarter of another.
  - **`plane_growth.cpp`:** stage by stage. One class runs any rule for up to eight neighbors, 64 cells at a time, and
    another keeps only the latest cells, for patterns where cells stay ON.
  - **`toothpick_automata.cpp`:** pieces on other grids that go on at free ends: E-, Y- and right-angled toothpicks.
  - **`automaton_steps.cpp`:** one step of a rule on the digits of n, and which numbers have a predecessor.
  - **`automaton_rows.cpp`:** the columns, runs, diagonals and differences of Rule 30, reversible rules, and diffusion.
  - Also cycles from a single cell on a ring, in `automaton_cycles.cpp`.
- **Definitions that weren't clear, and which reading fits all terms:** in A151895, "considered" means any earlier attempt.
  In A151895, A170896 and A267190, a cell counts all ON cells next to it, not only the new ones. A182632 starts from a
  node, so it is 2 A161644(n) + 1 from n = 1 on.
- **A shorter way for two cycles:** with an even n, Rule 26 is the same as Rule 90 on a ring, because the ON cells of a step
  are all in even or all in odd places. Rule 122 isn't, so its period of 2^30 - 2 at n = 117 takes more than 10 seconds.
- **Direct calculations** are in `tests/test_growing_automata.cpp` (33 parts) and `tests/test_automaton_rows.cpp` (20 parts),
  with sets of cells and rows without any packing. They go further than the entries. Some b-files are longer than a slow
  simulation can go, such as the columns of Rule 30 with 100,000 rows. The direct tests of these stop at row 3,000.
- **Three entries have a wrong term, so the definitions are used (D35):**

  | Sequence | In the OEIS | Should be | Checked with |
  |---|---|---|---|
  | A138276 | a(12) = 7110 | 7710 | a tree with every node by itself. Probably a typing mistake |
  | A178699 | a(5) = 8 | 16 | another program. The 10 X 10 square repeats after 16 steps, not after 8 |
  | A254731 | a(99) = 9144 | 9148 | the program in the entry cuts off its grid at the last stage. With that cut, it is 9144 |

- **19 others stay in CA,** because the method is there, but the terms are too many:

  | Sequence | Why |
  |---|---|
  | A085588 | the b-file goes to n = 1000, which needs the prime factors of numbers such as 2^499 - 1 |
  | A334496, A334505, A334508, A334515 | periods on a ring up to 2.8 * 10^11 |
  | A204714, A334499, A334500, A357950, A402575 | the longest period for all states, all rules, or a grid of n^2 cells |
  | A160657, A268754, A298819, A323382 | oscillators with periods up to 1.8 * 10^16 |
  | A317530, A319606 | need 0.5 to 1.8 million rows of Rule 30 |
  | A147552, A401828, A401829 | b-files to stage 1,023 in three dimensions, and to stage 10,000 in the plane |

- **The last 43 move to UN,** with `docs/to_finish/ca-by-hand.txt`. Either the entry has no definition or one that can be read
  in several ways (A018189, A019539 to A019543, A332087, A346223), or it is a single pattern with rules of its own,
  such as the toothpicks shaped like letters and pentagons, the Q- and L-toothpicks, and Paterson's worms.

## Primes with a property

- **PS-1: 94 of the 100 are native.** 10 were already there. Of the 84 new ones, 64 are a line of text in the table
  (`kind = "prime"`, 2.4 KB), and 20 have an algorithm of their own in `prime_sequences.cpp`. All published terms match.
- **A search is a source, conditions, and sometimes a formula for the term,** such as
  `primes; mod 40 7 19 23; prime (p-1)/2`. The top of `src/native/prime_table.cpp` has the whole language. Each condition
  is a separate function with its own direct test, so a row can combine them freely:

  | Source | In PS-1 | Such as |
  |---|---|---|
  | `primes` | 41 | A000353, A001122 with primitive root 2, A002144, A004676 written in base 2 |
  | `made` | 13 | A004611, divisible only by primes that are 1 mod 3 |
  | `form` | 5 | A002645, primes x^4 + y^4 |
  | `values` | 4 | A002383, primes k^2 + k + 1 |
  | `terms` | 1 | A002385, primes in the palindromes |

- **`scripts/oeis_primes.py` reads the names,** and gives several searches where one leaves something open, such as whether x
  and y can be 0. `primes.py` writes the first one that gives every published term. It never runs anything from a name:
  formulas are read with Python's parser, and only + - * / ^ is calculated. 13 names in PS-1 have to be read by hand.
- **How far they go:** n = 10^11 for a function of the n-th prime alone, 10^7 for conditions that only need p modulo m or a
  Kronecker symbol, 300,000 for the other conditions, and 100,000 for forms, digits and terms of another sequence. The
  slowest take about 7 seconds there, natively.
- **Large primes.** Up to 3.3 * 10^24, Miller-Rabin with 13 bases is certain. Above that, a number is only certain to be
  prime if the primes that divide n - 1 are known, as for A002200. Others only pass the Baillie-PSW test, which no composite
  number is known to pass. So a search stops there with an error, unless its row has the status `unproven`. `primes.py`
  gives it that status if the published terms need it. In PS-1, only A004051 (primes 2^a + 3^b) is Unproven. A000979 and
  A004022 stop at the last term that others have proven to be prime. A general proof is left for P9.6.5.
- **`is_prime` for 64 bits is faster,** with products modulo n that need no division (Montgomery). It takes about 0.14
  microseconds for an average number.
- **Second methods** in `tests/test_prime_sequences.cpp`, further than the published terms: Dirichlet's formula for the
  class numbers in A002142, cycles of quadratic forms for A002052, zigzag numbers for A000747, the sieve against the count
  without a list for A000879, and Fermat's test for A002200 and A004051. A000979 and A004022 are only
  compared with the exponents that are known, as far as the published terms go.
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A000101, A002386 record gaps between primes | the b-files go to primes near 10^20 |
  | A000928 irregular primes | the b-file goes to p = 294,001. Each prime takes p log p steps or more, so all of them take minutes |
  | A002230 primes with a record least primitive root | the b-file goes to 6.5 * 10^15 |
  | A002235, A002256 exponents n of primes 3 * 2^n - 1 and 9 * 2^n + 1 | the entries go to numbers with millions of digits |

- **Trials for P9.6.2,** without adding anything: PS-2 gives 19 of 98, PS-40 1 of 100, PS-90 8 of 100, and PS-140 14 of 100.
  In the whole family, `oeis_primes.py` finds a search for 5,070 of the 16,370 names, but many of those are likely to fail:
  they are wrong, too slow, or need a sequence that isn't native. Names that it can't read yet: k!3 and other multifactorials, "p such that f(prime(p)) is prime", emirps and other changes of digits, twin
  primes, the next prime q, numbers k where a formula is prime, and "Primes of form" without "the".

## Triangles and arrays

- **TR-1: 92 of the 97 are native.** 9 were before, and 83 are new. All 601,889 published terms of the new ones match, and
  74 of them have b-files. `check_native` takes 6 seconds for them.
- **Most are two texts,** a layout and a formula, explained in `src/native/triangle_formulas.hpp`:
  - **The layout** says which n and k the terms have: `rows 1 0 n-1`, with ends that can depend on n in any way, or the
    antidiagonals of an array, `down 0 0` from the first row and `up 0 0` from the first column. If the sizes of the rows
    grow in steady steps, as n, floor(n/2) or n + 4 - n%4 do, a term is found without the rows before it, so antidiagonal
    10^9 is no problem. Otherwise the rows are added up.
  - **The formula** is one in n and k from the same language as the family FM, a recurrence with other entries such as
    `k*T(n-1,k)+T(n-1,k-1)`, or a coefficient of a power series such as `n![x^n](exp(x)-1)^N/N!`, where N is the other
    index. T is 0 outside of the layout. A recurrence keeps only the rows that it can still reach, and fills a row from
    the right if an entry needs its right neighbor.
- **`triangle_table.cpp`, 74:** 69 with a layout, and 5 that are only printed as a triangle and have a formula in n alone,
  such as A000267.
- **`triangle_functions.cpp`, 9:** the Wythoff array, Farey and Stern-Brocot fractions, digits (A007376), numbers from
  repeated phi (A005239), Wythoff's queens (A004481), M-sequences (A007723) and permutations with p(i) - i in 0 to k - 1
  modulo n (A008305).
- **In tables too:** `web/data/tables` can have the same texts, with `kind = "triangle"`:
  `A008277,1,triangle,,rows 1 1 n 2001000,1,k*T(n-1,k)+T(n-1,k-1)`. `scripts/triangles.py` makes them, see below. A recurrence or
  a power series needs a largest n there.
- **The largest n** takes up to 4.4 seconds (A001100), and most take under 2. Recurrences are the slowest, because they need all the
  rows before. A005239 ends at n = 10,000 and A008305 at row 24, because these are searches.
- **The reading order is easy to get wrong.** Many entries only say "by antidiagonals". The first 7 terms of A008307
  fit both ways, and the 8th decides it.
- **Direct calculations** are in `tests/test_triangles.cpp`, in 17 parts. Permutations, set partitions, trees and orders are
  counted one by one, exponential series by the block that has n, orthogonal polynomials by their expansion of (2x)^n, and
  fractions by a sort. Layouts are compared with a plain list, also far out.
- **Left out:**

  | Sequences | Why |
  |---|---|
  | A001265, A001269, A001270, A001271 | Prime factors of 2^n - 1, 2^n + 1, 10^n - 1 and 10^n + 1. The b-files need full factorizations of numbers whose factors have up to 135 digits |
  | A001009 | Normalized Latin rectangles. The b-file goes to row 12, which is a research calculation |

- **The pass for formulas (P9.8.2): 7,634 of the other 26,666.** `scripts/oeis_triangles.py` reads closed forms, sums and
  recurrences for T(n,k) from the names, formulas, and the Mathematica, PARI and Maple lines. `fit_triangle` tries each with
  the layouts that the entry suggests, and keeps the one that gives every known term, also of the b-file. About 1,500 of them
  are recurrences.
  - **Borders** such as `T(n,0) = 1` are only kept if the formula is wrong without them.
  - **Other triangles** in a formula, such as `A028246(n,k)`, are replaced by the formula found for them, so the script goes
    through the entries that are left over again. The same goes for helper functions in programs.
  - **Fractions:** entries with the keyword `frac` often give a formula for the fraction only, so `numerator(...)` and
    `denominator(...)` of it are tried too.
  - **The largest n** may take a quarter of the work that SR allows, and a tenth of FM, because the search for it takes most of the half hour that
    the whole family needs.
  - **Exactly whole real numbers,** such as `floor(sqrt(2)*sqrt(2))`, can't be rounded with any number of digits. The
    calculator now gives up once 9,000 digits after the point are all 0 or all 9. Before, it went on until its limit.
- **Left out by this pass:**

  | How many | Why |
  |---|---|
  | About 14,600 | No formula that can be read: only words, generating functions, polynomials, or helper recurrences. See P9.8.3 to P9.8.8 |
  | About 4,300 | The formulas that can be read don't give the terms. Most are for something else, such as the polynomials or the row sums, or for another triangle |
  | About 140 | Too much work, numbers that are too large, recurrences that need a later entry, or only right for the first terms |
  | A194595, A197653, A197654, A197655 | Their formulas fit all terms, but the entries say that they aren't proved in general |

## Transforms of other sequences

- **TF-1: 96 of the 100 are native.** All 103,237 published terms match, almost all in 79 b-files. 77 are rows of the
  table (`kind = "transform"`, 6 KB), which `scripts/transforms.py` makes in a minute, and 19 are in C++. The batch is a mix,
  because it has the oldest entries: few names say "partial sums of", and most formulas are from
  `scripts/transforms_by_hand.py`.
- **Two kinds of rows,** explained in `src/native/transforms.cpp`:
  - **A formula with terms of others,** such as `A000111(n+1)-2*A000111(n)`. This is the language of FM, which can now have
    sequences from the tables too, and not only those in C++. Also new are `numerator(x)` and `denominator(x)`.
  - **A transform of whole sequences,** such as `sums(prepend(skip(A001037,2),1))`. There are 18: sums, products,
    differences, sections, convolutions and their inverse, the binomial and boustrophedon transforms, the sequences that one
    of these shifts, positions, records, complements and inverse permutations. A new one needs a function and a line in the
    list `TRANSFORMS`.
- **Rows can need other rows,** also in other files. The engine first asks for all tables that a sequence needs, directly or
  not, and refuses a circle. A sequence is only as proven as those that it is calculated from. `transforms.py` works in
  rounds: a row that needs another one of TF gets its turn after that one.
- **Speed:** `skip`, `every`, `prepend` and `differences` calculate a single term from a few terms of the other sequence, so
  their n can be as large as there. The others need the list from the start: sums go up to 5 million terms, triangles to
  n = 2000, and convolutions to 3000 or 7000. A search such as `positions` doesn't know how many terms it needs, so it
  doubles their number, and at the end of the other sequence it finds the last one that it can still use.
- **The seating problems (A000033, A000159, A000181, A000185, A000222, A000270, A000386, A000450)** count the permutations
  with 2 to 5 of the i at i or i + 1. The entries only point to columns of A058087 and A058057, so their polynomials are
  written out.
- **In C++:** `transform_functions.cpp` has 12, and the others are where their algorithm was already: A000250 with A000666
  (CT) in `structure_counts.cpp`, which are graphs with loops, A000705 and A001092 in `factor_searches.cpp`, A002177 to
  A002179 in `factor_sequences.cpp`, and A002286 in `power_series.cpp`.
  - **A001177, the first Fibonacci number that n divides,** goes to n = 4 * 10^18 at once: the place for p^e divides
    (p - (p/5)) p^(e-1), so it takes primes away from that for as long as p^e still divides F(k).
  - **A002179(n) is for n - 1 points,** although its name and its two relatives say n: it starts with C(1,2) = 0, C(2,2) = 1
    and C(3,2) = 3. So the offset of the entry is one too large. All terms are right otherwise.
- **Direct calculations** are in `tests/test_transforms.cpp` for the transforms and for C++, and in
  `tests/test_transforms_by_hand.py` for every formula by hand, by counting or with another recurrence or series. Most go to
  60 terms or further than the b-file. These don't: A000618 (to 4 variables), A001461 (to n = 16), A000116 and A000117 (to
  n = 31), and A000036 and A000323 (to a radius of 500), which need many cases to be counted.
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A000232 where the rows of Gilbreath's triangle stop being small | the b-file needs primes up to about 5 * 10^13 |
  | A002091, A002092 records for odd numbers as 2p + q | the last terms need a search up to 10^13 |
  | A002046 larger numbers of amicable pairs | the b-file has 415,523 of them, up to 18 digits |

  A000092 (FM), the radii for A000413, is also left out: its b-file goes to 79,858,350, and this algorithm to about
  1.5 million in the time.
- **What to expect from the whole family:** `transforms.py` on a random 500 of the 29,794 sequences, with the terms of their
  entries only, gave 61 rows in a minute. So a pass over all of TF would give about 3,600 rows (3,000 to 4,500) with 200 KB
  in one to three hours, minus what the b-files refuse. Of the others, 144 (29 %) say how they are made, but from a sequence
  that isn't native yet, so another pass after more of PS, NS and FF helps. For 273 (55 %), the script reads nothing: rows,
  columns and diagonals of triangles are the largest group without a transform yet.

## Partitions

- **PT-1: 87 of the 99 are native,** 75 of them new. All 458,642 published terms of the 75 match, in 64 b-files, and
  `check_native` takes 13 seconds for them (on four cores). Where they are:
  - **The engine, `partitions.cpp`, 33:** a rule such as `parts=1,5,10,25,50` or `parts=k^2;count<=3` says which parts
    there are, how many kinds of each, how often each can be used, how many parts, whether order matters, and whether
    the parts have no common factor. A finite list of parts without a count is a fraction of two polynomials, so a term
    of the coins is a linear recurrence, which goes to n = 10^21 in under 2 seconds (A001300 to 10^100). Everything else is a power series modulo
    many primes, as in `generating_functions.cpp`: exp of a sum without a count, a table by the number of parts with one,
    1/(1 - Y) for compositions, and Moebius inversion for `gcd=1`. The same rules can be rows of `web/data/tables` with
    the kind `partition`, but none are yet.
  - **Generating functions, 15:** theta(x)^k for 5 to 24 squares, half the partitions that aren't self-conjugate
    (A000701), the stacks of Auluck (A001522, A001523), two
    exponential ones (A000296, A000629), a reversion (A001005), and the bipartite partitions A000291, A000412, A000465
    and A000491, from a sum over the partitions of the black objects.
  - **Partitions into non-integral powers, 12:** sums of x^(1/2) or x^(2/3) up to n. With two parts and square roots,
    A000339 and A000263 are exact formulas with Euclid's algorithm and go to n = 10^6. With three or four parts, the
    last x is counted at once and the others are gone through. With any number of parts (A000135, A000234, A000298),
    each x is k^q s with s free of q-th powers, the whole parts are partitions, and the choices for the smallest s are a
    sorted list that is searched for each choice of the larger ones. Doubles decide unless a sum is within 10^-9 of n;
    then `Real` does, which always can, because roots of different s are linearly independent (Besicovitch).
  - **Sums of 4, 6 and 8 squares** (A000118, A000141, A000143) from the formulas of Jacobi with divisors, and A000925 from
    the primes of n, for any 64-bit n, in `modular_forms.cpp`.
  - **The rest, 11:** A000065, A000070, A001255, A001560 and two Boustrophedon transforms from the partition numbers in
    `partition_counts.cpp`, and A000680, the Bessel polynomials at 1 and 2, A001144 and A000630 in
    `partition_sequences.cpp`.
- **The largest n** is where a term takes 1 to 7 seconds here: for example 40 for A000298, 1,000 for A000158, 150,000 for
  p(n) and those from it, and none for the coins.
- **Direct calculations** are in `tests/test_partitions.cpp`, in 16 parts: tables of ways one part after the other,
  exactly to 600 and modulo 10^9 + 7 to 12,000, beyond the b-files of 10,001 terms. Partitions, compositions, towers and
  sums of roots one by one for small n, Lagrange inversion, Jacobi's formulas against convolutions at n = 100,000, the
  pairs of square roots with integer square roots at n = 8,000, and rules that aren't rows, against an enumeration.
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A000293, A000334, A000390 | solid partitions and those in more dimensions: there is no formula, only counting |
  | A000333 | sums of square roots with any number of parts, which may repeat: the search goes through each choice of the larger s, and the b-file goes to a(50) = 1.6 x 10^13 |
  | A000341, A000348 | pairs with a prime sum: permanents of 0-1 matrices of size n |
  | A000569, A001130 | graphical partitions: degree sequences of graphs, counted one by one |
  | A000784, A000785, A000786 | symmetric plane partitions, which need counts of other plane partitions by their size. A000784 may be A005987 - A048141 |
  | A000980 | the b-file goes to n = 1,668, which needs the coefficients of the product of (1 + x^k) for k up to n, of degree 1.4 million, with numbers of up to 1,000 digits |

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
