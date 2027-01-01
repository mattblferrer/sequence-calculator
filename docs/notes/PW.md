# Permutations and words (PW)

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
  at the top of the file explains all parts. The same rules can be rows of `web/data/tables` with the kind `word`, but none
  are yet.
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
