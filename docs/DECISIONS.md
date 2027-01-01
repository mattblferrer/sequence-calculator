# Decisions

D1 to D4, D11 and D13 to D27 were chosen by the developer. The ones marked *Default* can still change. If one changes, edit it here and add a line under "Changes".

The design they lead to is in [PLAN.md](PLAN.md). Smaller decisions made while building are in [NOTES.md](../NOTES.md) and [notes](notes).

| # | Question | Answer |
|---|----------|--------|
| D1 | Where do answers come from? | **Only from algorithms written here**, chosen by the developer. Cover as many sequences as possible with them. See PLAN.md, section 2. |
| D2 | Language? | **C++20**, compiled to WebAssembly with Emscripten. Everything that isn't the page itself lives in C++. The page is plain HTML, CSS and a thin layer of plain JavaScript: no TypeScript, no framework, no JavaScript build step. |
| D3 | Name? | **Sequence Calculator** |
| D4 | Hosting? | **GitHub Pages**, with the repo made public. Pages needs a public repo on GitHub's free plan, so it stays off until the launch phase. |
| D5 | Big integers? | **The developer's own `BigInt`**, copied from `cpp_templates/math/big_integer.cpp` in `mattblferrer/competitive-programming` at commit `6a4256bcedc8e6e2e1c9975e799fbf26c5e0d7be`, and extended. See PLAN.md, section 3. |
| D6 | What index does `n` mean? | *Default:* the OEIS offset. Primes start at `n = 1`, Fibonacci at `n = 0`. An `n` below the offset is an error that says where the sequence starts. |
| D7 | Limits? | *Default:* 10 seconds and 1,000,000 digits, both adjustable, with a Cancel button that always works. |
| D8 | What if a sequence has no algorithm? | *Default:* say so plainly and link to its OEIS page. |
| D9 | What if a computed value disagrees with the OEIS? | Find out which one is wrong with a third calculation, before changing anything. If it ever happens in the app, it shows the published value and says that they differ. |
| D10 | Which compiler and tools? | *Default:* GCC or Clang (not MSVC, because `BigInt` uses `__int128` and `<bits/stdc++.h>`), CMake, and CTest. Python for the scripts that pack data. |
| D11 | Which label for a recurrence listed in the OEIS? | **What the OEIS says**, chosen by the developer. **Native** if it lists the recurrence as a fact. **Unproven** if it calls the recurrence or generating function a conjecture or empirical, mentions no proof, and has no other formula (D20). |
| D12 | When to launch? | *Default:* after the native phases, but the launch phase doesn't depend on them, so it can move up at any time. |
| D13 | What is a family? | **A way to compute a term**, chosen by the developer. One family is one code file, one table of parameters and one set of tests. Each sequence is in exactly one, picked by the first rule that applies. Subjects such as primes are topics: labels to search by. |
| D14 | Which sequences are on the checklist? | **All practical ones**, about 365,000, chosen by the developer. Dead entries, complete sequences, those marked `hard` or `more`, physical constants such as the electron mass, and those that NOTES.md or the files in `notes/` list as too hard (since P9.2) are left out. |
| D15 | What is the unit of work? | **A batch of 100 sequences** of one family, in A-number order, chosen by the developer. A batch that is full or started never changes. |
| D16 | Where is the checklist kept? | **In one data file**, [ledger/ledger.csv](ledger/ledger.csv), chosen by the developer. The pages are generated from it, and a sequence only counts as native after it passed the checks of `check_native`. |
| D17 | Where are the times kept? | **In the ledger**, chosen by the developer: for each native sequence, the largest n of 7, 97, 997, ... that takes at most 100 ms, and the time. If a sequence ends before n = 7, its largest n. |
| D18 | When does a sequence or batch count as checked or implemented? | **Only when every term matches the OEIS**, chosen by the developer: those in the entry, and those in the b-file. See PLAN.md, section 5. |
| D19 | How are phases, families and batches named? | **P7.4** for step 4 of phase 7, **P9.11.1** for subtask 1 of P9.11, and **LR-12** for batch 12 of linear recurrences, chosen by the developer. See PLAN.md, "IDs". |
| D20 | What if the OEIS only conjectures a recurrence? | **Use another formula that it states as a fact, if there is one**, chosen by the developer: a formula for a(n), or a generating function or recurrence that isn't the one in doubt. It has to give every published term, in the entry and in the b-file. Having checked many terms, or a formula derived from the conjecture, doesn't count as a fact. Only without any of these, the recurrence is used and labeled Unproven. `scripts/oeis_formulas.py` decides that. |
| D21 | Which format do the files in `web/data/` have? | **CSV with named columns for `tables/`**, because the meaning of its columns depends on the row. Chosen by the developer. `names/` and `terms/` stay plain text: many names have commas, and a spreadsheet would round long terms. |
| D22 | When is a pull request ready to merge? | **When it isn't a draft and the tests are green**, chosen by the developer. GitHub Actions makes it a draft while steps are left. For that, `scripts/ready.py` compares the code and site data with those of the last full check, recorded in `docs/ledger/checked.json`. `scripts/finish.py` does what is left, also in a cloud session, one pull request at a time. Since D26, the full check comes after the merge. |
| D23 | What do titles of commits and pull requests look like? | **`area: Verb what changed (ID)`**, chosen by the developer. The area is a family or a part of the repo, and the ID is the checklist item, such as P9.3, or else the batch, sequence or decision. See AGENTS.md, "Titles". `scripts/ready.py` checks it, but only for commits made after this rule. |
| D24 | What if the b-file of A357975 is wrong? | **Use the definition**, chosen by the developer. Its b-file leaves out every prime factor above 229, so 4,655 of its 10,000 terms are wrong, from n = 233 on. The terms in the entry, its programs and A109763 all agree with the definition. `tools/wrong_bfiles.csv` lists how many terms are wrong. `check_native` reports them, and fails if the number changes or a term in the entry is wrong. That is the only exception to D18, and another b-file needs its own decision. |
| D25 | What if the b-files of A073009 and A248678 are wrong? | **Use the definitions**, chosen by the developer, as in D24. The last 5 of 10,001 digits are wrong for A073009, the sum of 1/n^n, and 507 of 1,000 for A248678, all from digit 439 on. Exact fractions give the same digits as the calculator, and the digits in the entries are right. |
| D26 | How can several pull requests be merged without finishing each one again? | **Check everything after merging, not before**, chosen by the developer. It replaces the part of D22 about the full check. Before the merge, `scripts/finish.py` only checks the sequences that a pull request changes (recording any new compiled-in IDs in `docs/to_finish/` so later pull requests don't re-check all of them), and a fixed sample of the others if it changes the code. That stays valid when others are merged. `scripts/full_check.py` then checks all sequences for everything that was merged, and is the only one that writes the ledger and the site data. The site is only published from a commit that passed it, and a sequence only counts as native after it did (D18). |
| D27 | Which version is on the site? | **The branch `prod`**, chosen by the developer. It is the newest commit of `main` that passed the full check and the tests. All pull requests go to `main`, which stays the default branch. GitHub Actions moves `prod` forward with `scripts/prod.py`, so nothing is merged into it, and the two can't drift apart. |
| D28 | What if the b-files of A005597, A085964 and A179119 are wrong? | **Use the definitions**, chosen by the developer, as in D24. Only the last digit is wrong in each: it is rounded up for A005597, the twin prime constant, and for A085964, the prime zeta function at 4, and it is 6 instead of 8 for A179119, the sum of 1/(p(p+1)). Another program gives the same digits as the calculator, and the digits in the entries are right. |
| D29 | What if the b-files of A048296, A065645, A224579 and A225572 are wrong? | **Use the definitions**, chosen by the developer, as in D24. These are continued fractions. The first three end with 13 to 29 wrong terms, because they were made from about 1,000 digits, which is too few for that many terms. In A225572, one term is 110 instead of 1105. Another program gives the same terms as the calculator, and the terms in the entries are right. |
| D30 | When is P9.3, constants and continued fractions, done? | **Now**, chosen by the developer. Three groups of constants that need new methods got their own steps, P9.13 to P9.15. Everything else that is left moves to the family Unsorted, except for those where the calculator has the method, but the terms in the OEIS are too many to check or probably wrong. |
| D31 | What if the b-files of A006784, A014012, A059176 and A118326 are wrong? | **Use the definitions**, chosen by the developer, as in D24. These are the Engel expansions of pi, 1/pi, the square root of 5 and tanh(1). Exactly the last two terms are wrong in each, probably because they were made from too few digits. Another program gives the same terms as the calculator, and the terms in the entries are right. |
| D32 | Which license for the code? | **GNU General Public License, version 3**, chosen by the developer. Before, the code had none. It is version 3 only, not "or any later version", because the developer can still allow later versions, but couldn't take that back. The data and the fonts keep their own licenses. See PLAN.md, section 7. |
| D33 | What if a term in the entry of A006447 is wrong? | **Use the definition**, chosen by the developer, as in D24. The entry has a(25) = 62, but the pattern in a strip of 25 columns repeats after 124 stages, and after 62 only in the 15 columns on the left. Two programs agree, and the other 51 terms match. `tools/wrong_terms.csv` lists the term with both values. `check_native` reports it, and fails if either value changes or another term is wrong. For n = 25, the calculator shows the published value and says that it computed something else. Another wrong term needs its own decision. |
| D34 | How are checklist tasks sized and matched to AI models? | **One pull request and one effort level per subtask**, chosen by the developer. Every open subtask in [CHECKLIST.md](CHECKLIST.md) has its own ID (such as `P9.11.1`), is scoped to a single pull request, and is tagged **Light**, **Standard**, or **Deep**, mapped in one table to recommended OpenAI, Anthropic, and Google models. After batch 1 of a family, pull requests use **whole-family table/pattern passes** first (one PR per major pattern class or engine extension, as in `SR`, `CD`, `FM`, `RC`, and `CA`), then **multi-batch PRs** (3–5 batches, ~300–500 sequences, or one shared algorithm across batches) for hand-coded work, with a D30-style cutoff to move diminishing-return one-offs to `UN` or `hard`. |
| D35 | What if a term in the entries of A138276, A178699 and A254731 is wrong? | **Use the definitions**, chosen by the developer, as in D33. The entries have a(12) = 7110 instead of 7710, a(5) = 8 instead of 16, and a(99) = 9144 instead of 9148. For the first two, a second program gives the same terms as the calculator. For the third, the program in the entry cuts off its grid at the last stage, and with that cut it is 9144. All other terms match. `tools/wrong_terms.csv` lists the three. |
| D36 | How are finished checklist tasks marked? | **With the pull requests that did the work**, chosen by the developer. An open subtask keeps its effort level (D34). A finished one drops it and lists its pull requests, such as `(#37, #40)`, or `(before PRs)` if it was done before pull requests existed. A step lists the pull requests of its work the same way. See [CHECKLIST.md](CHECKLIST.md), and PLAN.md, section 8. |
| D37 | What does an AI session do if its instructions conflict? | **It asks**, chosen by the developer. It says what each one wants and waits, instead of choosing itself, unless `AGENTS.md` already settles it. That settles the names of branches: a session that starts on a branch with a generated name renames it before starting work, even if its own instructions say to push to no other one. Before, sessions decided that differently, and the costs in [AI_USE.md](AI_USE.md) are counted by the name of the branch. |
| D38 | How are the rules in `AGENTS.md` enforced? | **By scripts where they can be**, chosen by the developer, because an AI tool can weigh them against its other instructions. `scripts/ready.py` keeps a pull request a draft if its branch has a generated name, if its text or commits say that an AI tool made it, or if its row in `docs/ai_use/` is missing. #75 is the last one that may have any branch name. |
| D39 | What if the b-file of A003102 is wrong? | **Use the definition**, chosen by the developer, as in D24. a(n) is the largest number divisible by all numbers below its n-th root. For n = 41 and 48, the calculator has larger numbers than the b-file that are also divisible by all of those. Another program, which goes through every possible root, gives the same terms as the calculator for all 50 n. The other 48 terms of the b-file match, and so do all in the entry. |
| D40 | What if the b-files of A318749 and A319786 are wrong? | **Use the names**, chosen by the developer for now, as in D24. They count the factorizations of n where no two factors are coprime. The b-files, and the PARI programs that made them, only count those where all factors have a common divisor. So they miss some such as 900 = 6 * 10 * 15, and 21 of 10,000 terms and 25 of 11,520 are too small, from n = 900 on. The Mathematica programs in the entries follow the names. Another program gives the same terms as the calculator, and those in the entries are right. |
| D41 | What if the b-files of A087870, A144255, A225625 and A225626 are wrong? | **Use the names**, chosen by the developer, as in D24. The b-file of A087870 misses 855821 = 925^2 + 14^2 and many later primes, so 1,563 of its 10,000 terms are wrong, from n = 8438 on. That of A144255 misses 1181709377 = 27073 * 43649 and 9 later semiprimes, so 1,333 of 10,000 are, from n = 8668 on. Those of A225625 and A225626 take floor(log(p)) as 16 for some primes p just below e^16, where it is 15, so 1,794 of 5,000 are in both, from n = 3207 on. Another program gives the same terms as the calculator, and those in the entries are right. |

## Changes

- **2026-12-25, D1:** native algorithms only.
- **2026-12-25, D11 and D12:** added.
- **2026-12-25, D11:** decided. The label Unproven is for recurrences that the OEIS only conjectures.
- **2026-12-25, D13 to D17:** added, after sorting all OEIS sequences into families as a test.
- **2026-12-25, D18 and D19:** added.
- **2026-12-25, D20:** added.
- **2026-12-25, D21:** added.
- **2026-12-25, D22:** added.
- **2026-12-26, D23:** added.
- **2026-12-26, D14:** physical constants are left out too, both measured ones and those that are exact by definition, because
  their digits don't come from mathematics.
- **2026-12-26, D24:** added.
- **2026-12-26, D25:** added.
- **2026-12-26, D26:** added. It changes D22: the full check comes after merging.
- **2026-12-26, D27:** added.
- **2026-12-27, D17:** a sequence that ends before n = 7, such as n^(n^n), gets the time of its largest n.
- **2026-12-27, D29:** added.
- **2026-12-27, D30:** added.
- **2026-12-27, D31:** added.
- **2026-12-27, D32:** added.
- **2026-12-28, D33:** added.
- **2026-12-29, D19 and D34:** D34 added; D19 extended with subtask IDs such as P9.11.1.
- **2026-12-29, D34:** updated family PR sizing after batch 1 from one batch per PR to table-first whole-family passes, multi-batch hand-coded PRs (3–5 batches), and a D30-style cutoff.
- **2026-12-30, D35:** added.
- **2026-12-30, D36:** added. Finished subtasks and steps in [CHECKLIST.md](CHECKLIST.md) list their pull requests instead of an effort level; the pull requests were filled in from the history of `main`.
- **2026-12-30, D37:** added.
- **2026-12-30, D38:** added.
- **2026-12-31, D39:** added.
- **2027-01-01, D40:** added.
- **2027-01-01, D41:** added.
