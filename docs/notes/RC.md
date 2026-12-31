# Other recurrences (RC)

## Commands

`formulas.py` makes the rows of RC as for FM, but the formulas can also have earlier terms, such as `n*a(n-1)+1`, and
rules in words, such as "smallest number not yet used that ...". The whole family takes about an hour. If a run of a
family is interrupted, the same command goes on where it stopped:

```powershell
python scripts/fetch_bfiles.py path\to\oeisdata RC
python scripts/formulas.py path\to\oeisdata build\native\fit_formula RC    # writes web/data/tables/. A folder at the end makes it a trial
```

## Notes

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

## RC-2 to RC-63, from the entries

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
