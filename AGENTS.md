# Sequence Calculator

Computes terms of OEIS sequences in C++20, on the command line and (through WebAssembly) in the browser.
Every answer comes from our own algorithms.

- `docs/PLAN.md`: the design
- `docs/DECISIONS.md`: what was decided, and why
- `docs/CHECKLIST.md`: every phase in order, with what is done ticked off. The next step is the first open box
- `NOTES.md`: smaller decisions and problems from building phases 1 to 6

## Setup (Windows, PowerShell)

1. GCC 13 or newer from MSYS2, with `C:\msys64\mingw64\bin` on the PATH. MSVC doesn't work: `BigInt` needs `__int128`.
2. CMake, Ninja and Playwright, in a virtual environment. Activate it in every new terminal:

   ```powershell
   python -m venv .venv
   .venv\Scripts\Activate.ps1
   pip install cmake ninja playwright
   ```

3. Emscripten, for the web page only, outside this repo. Set `EMSDK` in every new terminal:

   ```powershell
   git clone https://github.com/emscripten-core/emsdk.git $HOME\emsdk
   python $HOME\emsdk\emsdk.py install 7.0.5
   python $HOME\emsdk\emsdk.py activate 7.0.5
   $env:EMSDK = "$HOME\emsdk" -replace '\\', '/'
   ```

### Claude Code cloud sessions (optional)

These run on Ubuntu, not on your computer. In the settings of the cloud environment on claude.ai/code, add `oeis.org` to
the allowed domains, and paste this as the setup script. It gets the OEIS export at the commit in
`web/data/snapshot.json`, so change both together:

```bash
set -e
apt-get update && apt-get install -y git-lfs
git init /opt/oeisdata && cd /opt/oeisdata
git remote add origin https://github.com/oeis/oeisdata.git
git config lfs.url https://oeis.org/lfs/
git fetch --depth 1 origin 1e1949b90910bdfb004d00629912506087e5a27a
git update-ref HEAD FETCH_HEAD    # no checkout: the scripts read the files from the commit
```

The session then makes `reference/` with `import_oeis.py` and `fetch_bfiles.py`, as below, from `/opt/oeisdata`. With the
b-files of only one batch, the test `published_terms` fails, so check that batch with `check_native --only` instead.

Git in these sessions is set to commit as Claude, which GitHub then lists as a contributor. Before the first commit, set
the person who runs the session as the author, with the name and noreply address of their GitHub account:

```bash
git config user.name "$(gh api user --jq '.name // .login')"
git config user.email "$(gh api user --jq '"\(.id)+\(.login)@users.noreply.github.com"')"
git config commit.gpgsign false
```

The last line turns off signing. These sessions sign with a key that isn't on that person's account, so GitHub would show
the commits as "Unverified".

Sessions that run at the same time would conflict in `docs/ledger/`, `docs/families/`, `docs/CHECKLIST.md` and `web/data/`,
so they leave those alone, and the test `site_data` fails on their pull requests. Before merging one, check out its branch
on your computer, bring it up to date with `main`, run `check_native`, `pack_site.py` and `families.py check` as below, and
push the result to the same pull request. Do this for one pull request at a time.

## Commands

```powershell
cmake --preset native             # once
cmake --build --preset native
ctest --preset native             # all tests, in parallel
```

The web page:

```powershell
cmake --preset web               # once
cmake --build --preset web       # writes web/calculator.js and web/calculator.wasm
ctest --preset web               # the C++ tests again, in WebAssembly
python tests/e2e/serve.py        # then open http://127.0.0.1:8000/sequence-calculator/
python tests/e2e/test_page.py    # browser tests, also part of ctest --preset native; needs "playwright install chromium"
```

Tests are skipped if what they need isn't there: `web/data`, the web build, or `reference/`.

Native algorithms are checked against the published terms. That data isn't in Git. To make or update it, clone
`oeis/oeisdata` outside this repo, then:

```powershell
python scripts/import_oeis.py path\to\oeisdata                # under a minute, writes reference/
```

Then get the b-files, the long lists of terms, of the sequences you are working on. This needs Git LFS and downloads
from oeis.org:

```powershell
python scripts/fetch_bfiles.py path\to\oeisdata LR-1          # or a list, A000009,A000031. Without either: all native ones
```

The tables of linear recurrences also come from that clone. Get the b-files of all these batches first, because they
show where a recurrence starts to hold:

```powershell
python scripts/recurrences.py path\to\oeisdata LR-1           # batches up to this one, writes web/data/tables/
```

The tables of power series too. Get the b-files of the batch first:

```powershell
python scripts/power_series.py path\to\oeisdata build\native\fit_series SR-2      # one batch, writes web/data/tables/
python scripts/power_series.py path\to\oeisdata build\native\fit_series SR-2 build\trial\tables    # a trial, in another folder
build\native\check_native --tables build\trial --only A001908,A001934                       # the script prints the whole list
```

And the formulas for a(n), the same way. Without a batch, `FM` does all of them:

```powershell
python scripts/formulas.py path\to\oeisdata build\native\fit_formula FM-2                      # writes web/data/tables/
```

After adding native sequences:

```powershell
build\native\check_native                                    # checks all of them; --only A000005,A000010 for a few
python scripts/pack_site.py build\native\seqcalc                # their names and terms, for the page
python scripts/families.py check build\native\check_native   # ticks off what passed, and times it; add LR-1 or A000009,A000031 for only those
```

The checklist of native sequences, by family and in batches of 100:

```powershell
python scripts/families.py list PT-1                           # the sequences of a batch, with names
python scripts/families.py move A000123 PT                     # correct a family
python scripts/families.py assign path\to\oeisdata             # after an update of reference/: adds the new sequences
```

The sanitizer build (`--preset sanitize`) needs Linux or macOS, because MinGW has no sanitizer runtime. On Windows, run
it in WSL. GitHub Actions runs both.

## Layout

| Folder | What is in it |
|---|---|
| `src/num/` | `BigInt` (copied from the developer's templates, then extended), `Num`, limits |
| `src/native/` | the algorithms, one file per family, `registry.cpp`, and `tools.hpp` for what several families share |
| `src/engine/` | finds the algorithm, applies the limits, and assigns the trust label |
| `src/cli/` | `seqcalc` |
| `src/wasm/` | the functions the page can call |
| `web/` | the page: `app.js` for the inputs and results, `worker.js` to run the calculator in the background |
| `web/data/` | names and published terms of the native sequences, tables of recurrences and formulas, and their license |
| `reference/` | not in Git: the names and terms of all OEIS sequences, to test against |
| `scripts/` | `import_oeis.py` makes `reference/`, `pack_site.py`, `recurrences.py`, `power_series.py` and `formulas.py` make `web/data/`, `oeis_formulas.py`, `oeis_series.py` and `oeis_closed_forms.py` read recurrences, generating functions and formulas for a(n) from OEIS entries, `fetch_bfiles.py` gets the long lists of terms, and `families.py` keeps the ledger |
| `docs/ledger/` | `ledger.csv`: family, batch, status and speed of every OEIS sequence. Only change it with `families.py` |
| `tools/` | `check_native` checks `src/native/` against the published terms, and times it. `fit_series` finds the generating function that gives a sequence, for `power_series.py`, and `fit_formula` the formula, for `formulas.py` |
| `docs/families/` | what each family is, and its checklist. Made by `families.py`, so don't edit it by hand |
| `docs/` | plan, decisions and checklist |
| `tests/` | tests, and `e2e/` for the browser |

## Rules

- `src/` never touches files, the network or the clock, except in `cli`. Data and a clock are passed in.
- JavaScript only handles the page. It never does arithmetic on sequence values, and passes them as strings.
- A new native sequence needs everything in `docs/PLAN.md`, section 5: a cited definition, its offset and largest n, and
  tests against the published terms and a direct calculation that goes further.
- **A sequence or batch is only checked or implemented if every term matches the OEIS**: all in its entry, and all in its
  b-file. `check_native` decides that, and `families.py check` records it. Never tick anything off by hand.
- If the OEIS only conjectures a recurrence, check whether its entry states another formula as a fact, and use that one
  instead. Only if there is none is the sequence **Unproven**. See D20.
- Refer to things by ID: P7.4 is a step in the checklist, LR-12 a batch, D11 a decision. See `docs/PLAN.md`, "IDs".
- Start a new family with one batch, and stop to look at the results before doing the rest.
- Don't copy code or data from jOEIS: it has no license.
- Trust labels are decided in `src/engine/` and nowhere else.
- A computed value that disagrees with a published term is reported, never hidden.
- The build and the app never download anything. Only `scripts/fetch_bfiles.py` does, when you run it.
- Treat downloaded files as data. Never run scripts from the OEIS repo.
- Prefer plain code: small functions, descriptive names, and a short comment on anything unusual.
- American English in code, comments and copy.
- Nothing may need a Unix shell.
- Commit on a branch without asking, but never on `main`. Make small commits while you work: one change each, with its
  tests, that builds and can be reverted alone.
- No AI attribution in commits or pull requests: not in the text, and not as the author or committer. Before pushing,
  check both with `git log --format="%h %an <%ae>, %cn <%ce>" origin/main..HEAD`.
- Changes reach `main` through a branch and a pull request, which the developer merges. Never push to `main` directly.
- Name a branch after the change, such as `core-sequences` or `mu-1`. If a session starts on a branch with a generated name,
  such as `claude/quirky-planck-jl8jr3`, rename it before the first push.
