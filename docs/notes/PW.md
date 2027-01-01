# Permutations and words (PW)

## Commands

For the whole family at once, in this order. `formulas.py` takes 20 minutes, and the others less than 10:

```powershell
python scripts/fetch_bfiles.py path\to\oeisdata PW
python scripts/power_series.py path\to\oeisdata build\native\fit_series PW
python scripts/formulas.py path\to\oeisdata build\native\fit_formula PW
python scripts/words.py path\to\oeisdata build\native\seqcalc build\native\check_native
python scripts/transforms.py path\to\oeisdata build\native\fit_formula PW
```

## Notes

- **P9.10.2: 1,850 more are native,** as rows of the tables. All their published terms match, in the entries and b-files. About
  1,300 of them count or list words and strings. The others count permutations (430) and subsets (130), which the scripts could
  read as well, so P9.10.5 to P9.10.7 have less left.
  - **1,000 have a rule from their name,** with `scripts/words.py`. The comment at the top of each file explains its rules:
    - `words.cpp`, 170: how often blocks are in a word, such as "equal numbers of 000 and 001 substrings".
    - `substitutions.cpp`, 250: infinite words that come from replacing letters or blocks. Some block rules have several
      limits by turns, so their rules say with more letters which one is meant.
    - `number_strings.cpp`, 410: strings with a given sum such as i^2 x(i), trace and subtrace, restricted growth, inversion
      sequences without some consecutive patterns, and ascent sequences.
    - `word_collections.cpp`, 170: sets and multisets of words, and words where the letters have to come in an order.
  - **The others** have a generating function, a formula or a transform in their entry, which the scripts of the other
    families can read.
  - Sequences that are in the C++ code stay out of the tables. The scripts ask `seqcalc` for them, because the ledger doesn't
    have PW-1 before the next full check.
- **What some names mean.** The published terms and the examples confirm these:
  - A184442 to A184447 say "sum i*x(i)^2 equal to n*9" (or 16 and so on, the square of the length). They count those where the sum
    is 3 n^2, the length times n^2.
  - A240608 to A240617: the condition on a new letter is about the word before it, without that letter.
- **Left out of P9.10.2:**

  | Sequences | Why |
  |---|---|
  | 40 in `TOO_SLOW` in `scripts/words.py`, such as A164147 and A213291 | the rule is right as far as it gets, but the b-file goes too far for it: to n = 3,327 for A164147 |
  | A106702 and A131803 | the words of the rule in the name aren't the published ones |
  | A317198 | has -1 as a letter |
  | A264916 | n-ascent sequences need another calculation for each n |
  | 1,060 other names, such as squarefree words, tag systems, lists of words, ballot sequences by a statistic, and strings of primes or digits | less than about 10 have the same pattern, or only searches are known. They are for P9.10.8 |

- **Direct calculations:** `tests/test_word_strings.cpp` (13 parts) compares the rules in the three new files with all strings, words
  and collections, and long ballot sequences with the hook length formula.
- **PW-1: 89 of the 100 are native,** 88 of them new. All published terms of the 88 match, in their entries and b-files. Where
  they are:
  - **Permutations with a given number of hits, `permutation_counts.cpp`, 19:** neighbors that differ by 1 (A000130, A000349,
    A001267, A001268, A002628 to A002630), other conditions on neighbors (A001277 to A001280), and discordant ones, where
    p(i) isn't i, i + 1 or i + 2 modulo n (A000183, A000380 to A000500). Inclusion and exclusion, with a rational function
    for the ways to choose blocks.
  - **Formulas, same file, 22:** orders of permutations (A000704, A001189, A001465, A001470 to A001472), cycles, pairs of
    neighbors that go up, the game of Mousetrap (A002468, A002469) and others.
  - **Generating functions, same file, 7:** such as A001250, alternating permutations, and A005772, cycles of exactly 2
    lengths.
  - **Longest increasing subsequences, same file, 7:** A001454 to A001458, A005802 and A003316, with Gessel's determinant.
  - **The engine below, 3:** A001251 to A001253, by the longest run up or down.
  - **Searches, 2:** A004206 and A004246, permutations by the sum of i p(i) modulo n, only to n = 24.
  - **Words, `word_counts.cpp`, 10:** Fibonacci words (A003842, A003849), A005434 (sets of overlaps of a word with itself),
    necklaces up to multiplication of the places (A002729, A002730), regular sequences (A003513) and others.
  - **States of strings in physics, `string_states.cpp`, 17:** A005290 to A005303 by angle, with Jacobi's triple product, and
    A005307 to A005309 in many dimensions.
  - **A002809,** with Landau's function in `partition_counts.cpp`.
- **The engine for the other batches, `words.cpp`.** A rule such as `letters=0..1;length=n;where=count(001)=count(010)`,
  `steps=n;where=count(uuu)+count(ddd)=0` or `moves=-2..1;length=n` says which words or permutations to count. The comment
  at the top of the file explains all parts. The same rules can be rows of `web/data/tables` with the kind `word`, and since
  P9.10.2 about 1,000 are.
  - It adds one letter at a time. A state is the end of the word, as far as it can begin a block, and the difference of both
    sides of each comparison. If that only grows, everything above 0 is one state.
  - Permutations by their steps also need the rank of the last number, and those by displacement which numbers near i are taken.
- **What some definitions mean.** The published terms confirm these:
  - A002468 and A002469: count 1, 2, 3 and so on while turning over the cards. A card that is the count goes away, and the
    count starts again. The game only ends after a count of n without a hit, also when fewer than n cards are left.
  - A005299: the entry starts with 1, but the product gives -1. In A005290, the same kind of first term is listed as -1. We
    give the published 1.
- **Unproven: A005819.** Its entry calls the formula a conjecture, and states no other one. The title of a linked paper, by
  Berstel and Pocchiola, suggests that it is proven, but we haven't read it.
- **Our own derivations:** they aren't in the entries, and all published terms and the direct calculations agree.
  - A005307 and A005308: for many dimensions, scalars are the product of 1 / (1 - x^k)^(floor(k / 2) - 1), see the comment in
    the file. A005307 has no formula in its entry.
  - Closed forms for A000907, A001784 and A001785, and for the permutations with a given number of pairs that go up.
  - A005128 for large primes.
  - A005434 counts with the recursion of Guibas and Odlyzko instead of listing all sets.
- **The largest n** is where a term takes at most about 10 seconds here.
- **Direct calculations:** `tests/test_permutations.cpp` (16 parts) goes through all permutations of up to 8 numbers, and uses
  second methods modulo a prime beyond the b-files. `tests/test_words.cpp` (10 parts) does the same for words and strings.
  `tests/test_word_rules.cpp` (7 parts) compares the engine with all words and permutations for many rules.
- **For P9.10.2, P9.10.5 and P9.10.6,** counted by rough patterns in the names of the 5,384 sequences of the family:
  - The engine can already do about 157 with equal numbers of two blocks, 56 with a set of displacements, 10 with a pattern
    of steps, and some of the 148 words that avoid or contain something. Only three of these were tried, and they match: see
    `test_published_rows`.
  - Not possible yet: several copies of 1..n (103), conditions on sums such as i x(i) (306), patterns in permutations (246),
    words that come from replacing letters (461), and subsets (673, P9.10.7).
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A002842 | words over 4 letters without abelian squares. The b-file goes to length 60, which is too many to go through |
  | A002848, A002849 | largest collections of X + Y = Z without common numbers, up to n = 52, about 10^14 cases |
  | A003002 to A003005 | largest subsets without arithmetic progressions, up to n = 211. Only long searches find them |
  | A004131 | postage stamps modulo m. Only a search through all sets is known |
  | A004204, A004205 | permutations by the sum of i p(i) modulo n, as A004206, but their b-files go to n = 40 |
  | A005310 | the definition is only in the reference, see below |

- **A005310 may have a wrong last term.** Twice the partial sums of A005309 gives 2, 2, 6, 14, 30, 62, 126, 246, 474, but the
  entry ends with 472. That is only a guess at the definition, so the developer decides whether to look at the paper.
