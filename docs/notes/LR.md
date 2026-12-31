# Linear recurrences (LR)

## Commands

The tables of linear recurrences come from the clone of `oeisdata`. Get the b-files of all these batches first, because
they show where a recurrence starts to hold:

```powershell
python scripts/recurrences.py path\to\oeisdata LR-1           # batches up to this one, writes web/data/tables/
```

## Notes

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
