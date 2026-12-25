# Notes on Phases 1 to 6

Decisions made while building that aren't in `docs/PLAN.md`, problems, and things worth a look.

## Numbers and engine

- **Installed outside the repo:** Emscripten 7.0.5 in `C:\Users\mattb\emsdk`, and a shallow clone in
  `C:\Users\mattb\GitHub\oeisdata`. Inside the repo, `.venv` (ignored by Git) has CMake, Ninja and Playwright.
- **`BigInt` changes** are all marked `changed:` in `src/num/big_integer.hpp`. A `long long` operand that is too large
  for the fast path now takes the slow path by itself instead of overflowing.
- **The NTT tables** were `static`, so two threads multiplying at once would have corrupted each other. They are now built
  once and shared. At first they were `thread_local`, but on MinGW that crashed now and then when a thread ended, because
  it frees their memory before it destroys them. `test_threads` covers it.
- **`BigInt +=`** adds in place, which made partitions about 3.5 times faster (n = 60,000) and Bell numbers about 2 times
  (n = 1,000).
- **`using namespace std`** stays in the `BigInt` header, as in the developer's templates, so the whole project uses it.
- **Sanitizers** don't exist for MinGW, so that build runs in WSL or on GitHub Actions. It passes in WSL.
- Some functions in `src/num/big_math.hpp`, such as `big_gcd`, `big_root` and `bitwise`, have no caller yet. They are
  tested, and meant for later families.

## Data

- **Snapshot:** `oeisdata` at `1e1949b9` (2026-12-24), with 403,118 sequences.
- **`reference/` is ignored by Git**, because it can be made again from the clone. GitHub Actions doesn't have it, so
  `check_native` only runs on a PC that does.
- **The C++ code asks for its data files** (`missing_files`), so neither the page nor `seqcalc` knows how they are split.

## Web page

- **To try it:** `cmake --build --preset web`, then `python tests/e2e/serve.py`, and open the address it prints.
- **Ranges** share one time limit and can have at most 10,000 terms. A range stops at the first problem and keeps the
  terms before it.
- **Look:** green-striped computer paper for the digits, and the rest plain. No web fonts, no requests to other sites
  (a content security policy enforces that).
- **Credits** are in the footer for now, because the About screen comes with the launch phase.
- The browser tests pass in Chromium, Firefox and WebKit. CTest only runs Chromium.
- The GitHub Actions workflow has never run.

## Native library

- **Changes to the developer's templates:** `pollard_rho` has a fixed seed instead of the clock, and a generator per
  thread. Everything checks the time limit. The 100,000,000,000th prime takes 2 seconds: it estimates the prime with
  Riemann's R function, counts the primes up to there, and sieves the short rest.
- **Largest n** is in the registry. It is where a sequence gets too slow (2 to 8 seconds on the developer's PC), where the
  value gets millions of digits long, or where 64 bits end. Larger n is refused with that number in the message.
- **A table instead of 25 functions:** `divisor_power_sums` covers sigma_2 to sigma_25 and sigma_29. The power is the
  only parameter. They are spread over many batches of the multiplicative family, so none of those batches is complete.

## Linear recurrences

- **LR-1 to LR-80:** all 8,000 match the OEIS, b-files included. 7,998 come from the tables, and Fibonacci and Lucas
  from their own algorithm. 7,924 recurrences are listed as facts, 47 are conjectures that the entry confirms, 22 use
  another formula (`recurrences.py` prints which), and 5 are Unproven: A004484, A004485, A005045, A006479 and A032126.
- **A005045 is a close call.** Its entry says that the generating function is "now known to be correct", but also that
  the proof may not be written down in full. The linked one has 3 of 12 cases. So it stays Unproven.
- **The b-files caught two:** A004829 and A004830, the sums of at most 7 and 8 cubes. Their recurrence fits every term
  in the entry, but only holds after the last exceptions, 454 and 239. So `recurrences.py` now reads the b-files too,
  up to 3,000 terms, to see where each recurrence starts. Terms before that are stored, and labeled Published.
- **Without a b-file, that can't be seen.** 2,878 of the 8,000 have none, so for those a late start could go unnoticed.
- **Conjectures** are found by words such as "Conjecture", "Empirical" and "Apparently" in the entry. Over the whole
  family, 578 of the 37,174 entries have such a line about a recurrence or generating function. With D20, checked on
  the terms in the entries, 244 of them are confirmed, 109 have another formula, and 225 stay Unproven. The rule
  prefers Unproven if in doubt.
- **What counts as confirmed** needed several corrections after reading the entries. "Confirmed for more terms", "if
  the conjecture is true" and "it would not be difficult to prove" don't count. "The conjecture is correct" only counts
  if the entry has no other conjecture that it could mean.
- **By hand:** the formulas of A005517 and A011369 have three parts, which the script can't read. They are in `BY_HAND`
  in `recurrences.py`. A031149 is in `CONFIRMED_BY_HAND`, because its proof is spread over several comments.
- **Speed in 100 ms, in LR-1:** 50 of the 100 get to n = 10^18 (polynomials, periodic sequences), 46 to 10^5 or 10^6,
  and 4 to 10^4.
- **All 372 batches** would need about 2 MB of recurrences, 10.5 MB of terms and 2.5 MB of names. The page downloads
  one file per thousand sequences (at most about 210 KB of terms), and names in files of ten thousand A-numbers, only
  as many as a search needs (P7.8).

## b-files

- 221,284 sequences have one, 25,648 of them in LR. Those of the 8,042 native sequences take 836 MB. With the entries,
  that is 17,113,607 terms, and all match.
- `check_native` loads the lists of 50 sequences at a time, so memory doesn't grow with every batch (117 MB).
- The sanitizer build still needs over 3 GB to check all of them in one run. With `--only` and 100 sequences at a time,
  it fits.
- The clone only has their checksums. `fetch_bfiles.py` gets them with Git LFS, from oeis.org, and checks the
  checksums.
- 2,878 sequences in LR-1 to LR-80 have none, so only the terms in their entries were compared.
