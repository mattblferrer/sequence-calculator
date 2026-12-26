"""Gets the long lists of terms (b-files) that a sequence is checked against, from the OEIS into reference/bfiles.

usage: python scripts/fetch_bfiles.py path/to/oeisdata [LR-1, LR or A000009,A000031]

Without a batch, a family or a list of sequences, it gets those of all native sequences. An OEIS entry has room for 20 to 100 terms, and most link to a
b-file with 1,000 or more. A local clone of github.com/oeis/oeisdata only has their checksums, so this is the one script
that downloads something: it runs "git lfs fetch" for the files that are missing. Needs Git LFS. Run import_oeis.py
first, which lists the sequences that have a b-file.
"""

import csv
import hashlib
import re
import subprocess
import sys
from functools import cache
from pathlib import Path

import families

sys.set_int_max_str_digits(0)  # some terms have more than the 4,300 digits that Python allows by default

ROOT = Path(__file__).parent.parent
REFERENCE = ROOT / "reference"
OUTPUT = REFERENCE / "bfiles"


@cache
def listed():
    """The sequences that have a b-file."""
    return {int(line[1:]) for line in (REFERENCE / "bfiles.txt").read_text().split()}


@cache
def wrong_bfiles():
    """The sequences whose b-file is known to be wrong (D23). check_native reads the same file."""
    with (ROOT / "tools" / "wrong_bfiles.csv").open(encoding="utf-8", newline="") as lines:
        return {int(row["sequence"][1:]) for row in csv.DictReader(lines)}


def read_bfile(id, most):
    """[(n, a(n))] from the b-file of a sequence, only the first ones, or None if it has none."""
    path = OUTPUT / f"b{id:06}.txt"
    if not path.exists():
        if id in listed():
            sys.exit(f"the b-file of A{id:06} isn't there: run scripts/fetch_bfiles.py")
        return None
    terms = []
    with path.open(encoding="utf-8", errors="replace") as lines:
        for line in lines:
            words = line.split("#")[0].split()
            if len(words) >= 2:
                terms.append((int(words[0]), int(words[1])))
            if len(terms) == most:
                break
    return terms


def git(folder, *arguments, input=None):
    command = ["git", "-C", str(folder), *arguments]
    return subprocess.run(command, check=True, capture_output=True, input=input).stdout


def checksums(folder, paths):
    """{path: SHA-256 of the file}, from the small pointer files that Git has in their place."""
    output = git(folder, "cat-file", "--batch", input="".join(f"HEAD:{path}\n" for path in paths).encode()).decode()
    found = re.findall(r"^oid sha256:([0-9a-f]{64})$", output, flags=re.MULTILINE)
    if len(found) != len(paths):
        sys.exit("some b-files are not in the clone: run import_oeis.py again")
    return dict(zip(paths, found))


def main():
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    folder, ledger = Path(sys.argv[1]).resolve(), families.read_ledger()
    if len(sys.argv) == 3 and re.fullmatch(r"A\d{6}(,A\d{6})*", sys.argv[2]):
        wanted = {int(id[1:]) for id in sys.argv[2].split(",")}
    elif len(sys.argv) == 3 and "-" not in sys.argv[2]:
        family = families.parse_family(sys.argv[2])
        wanted = {id for id, row in ledger.items() if row.family == family}
    elif len(sys.argv) == 3:
        batch = families.parse_batch(sys.argv[2])
        wanted = {id for id, row in ledger.items() if (row.family, row.batch) == batch}
    else:
        wanted = {id for id, row in ledger.items() if row.status == "native"}
    with_bfile = wanted & listed()
    paths = [f"files/A{id // 1000:03}/b{id:06}.txt" for id in sorted(with_bfile)]

    sums = checksums(folder, paths)
    OUTPUT.mkdir(parents=True, exist_ok=True)

    def is_there(path):
        file = OUTPUT / Path(path).name
        return file.exists() and hashlib.sha256(file.read_bytes()).hexdigest() == sums[path]

    missing = [path for path in paths if not is_there(path)]
    objects = Path(git(folder, "rev-parse", "--absolute-git-dir").decode().strip()) / "lfs" / "objects"

    def downloaded(path):  # where Git LFS keeps it
        return objects / sums[path][:2] / sums[path][2:4] / sums[path]

    to_download = [path for path in missing if not downloaded(path).exists()]
    for start in range(0, len(to_download), 500):  # Windows limits the length of a command
        part = ",".join(to_download[start:start + 500])
        git(folder, "lfs", "fetch", "--exclude=", f"--include={part}", "origin", "HEAD")
    for path in missing:
        (OUTPUT / Path(path).name).write_bytes(downloaded(path).read_bytes())
    wrong = [path for path in missing if not is_there(path)]
    if wrong:
        sys.exit(f"these don't have the right checksum: {' '.join(wrong)}")
    print(f"{len(paths)} b-files, {len(missing)} of them new. {len(wanted - with_bfile)} sequences have none")


if __name__ == "__main__":
    main()
