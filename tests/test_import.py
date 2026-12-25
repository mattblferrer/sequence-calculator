"""Tests scripts/import_oeis.py on a tiny Git repository made for the purpose."""

import json
import subprocess
import sys
import tempfile
from pathlib import Path

SCRIPT = Path(__file__).parent.parent / "scripts" / "import_oeis.py"

ENTRIES = {
    1: "%I A000001\n%S A000001 1,-2,\n%T A000001 3\n%N A000001 Name  with \u00e9.\n%O A000001 1,2\n",
    2: "%I A000002\n%S A000002 0,-2,-4\n%N A000002 Even.\n%O A000002 0,2\n",
    1003: "%I A001003\n%N A001003 No terms.\n%K A001003 dead\n",
    1004: "%I A001004\n%S A001004 7\n%N A001004 Later.\n%O A001004 -1,1\n",
}


def make_repository(folder, entries):
    for name in ("b000002.txt", "b000002_1.txt", "a000001.txt"):  # only the first is a b-file
        file = folder / "files" / "A000" / name
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_text("a pointer to the real file")
    for id, text in entries.items():
        file = folder / f"seq/A{id // 1000:03}/A{id:06}.seq"
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_text(text, encoding="utf-8", newline="\n")
    git = ["git", "-C", str(folder), "-c", "user.name=test", "-c", "user.email=test@example.com"]
    subprocess.run([*git, "init", "-q"], check=True)
    subprocess.run([*git, "add", "-A"], check=True, capture_output=True)
    subprocess.run([*git, "commit", "-q", "-m", "files"], check=True)


def run_import(repository, out):
    return subprocess.run([sys.executable, str(SCRIPT), str(repository), str(out)], capture_output=True, text=True)


def contents(folder):
    return {path.relative_to(folder).as_posix(): path.read_bytes() for path in folder.rglob("*") if path.is_file()}


def main():
    # On Windows, Git marks its files read-only, and only newer versions of Python can delete those.
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as folder:
        root = Path(folder)
        make_repository(root / "oeis", ENTRIES)
        (root / "out" / "terms").mkdir(parents=True)
        (root / "out" / "terms" / "007.txt").write_text("left over from an earlier run")
        result = run_import(root / "oeis", root / "out")
        assert result.returncode == 0, result.stderr
        files = contents(root / "out")
        assert set(files) == {"terms/000.txt", "terms/001.txt", "names.txt", "bfiles.txt", "snapshot.json"}, set(files)
        assert files["terms/000.txt"].decode() == "A000001 1 1,-2,3 Name with \u00e9.\nA000002 0 0,-2,-4 Even.\n"
        assert files["terms/001.txt"].decode() == "A001004 -1 7 Later.\n"
        assert files["names.txt"].decode() == (
            "A000001 Name with \u00e9.\nA000002 Even.\nA001003 No terms.\nA001004 Later.\n")
        assert files["bfiles.txt"].decode() == "A000002\n"
        snapshot = json.loads(files["snapshot.json"])
        assert (snapshot["sequences"], snapshot["sequences_with_terms"]) == (4, 3)

        assert run_import(root / "oeis", root / "again").returncode == 0
        assert contents(root / "again") == files, "two runs gave different files"

        make_repository(root / "bad", {**ENTRIES, 2: "%S A000002 1,x\n%O A000002 0,1\n"})
        result = run_import(root / "bad", root / "out")
        assert result.returncode != 0 and "unexpected terms: 1,x" in result.stderr, result.stderr
    print("import tests passed")


if __name__ == "__main__":
    main()
