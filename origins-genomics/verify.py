"""Offline release checks. Run with Python 3.12 on Linux, without -O."""
import csv
import hashlib
import json
import subprocess
import sys
import tempfile
import zipfile
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARCHIVES = {
    "synthesis": "GV-Origins-Synthesis-Checks.zip",
    "code": "GV-Genetic-Code-Verification.zip",
    "human": "GV-Genome-Address-Check.zip",
    "apes": "GV-Primate-Loci-Check.zip",
    "mammals": "GV-Mammal-Loci-Check.zip",
}


def hashes(folder):
    names = set()
    for line in (folder / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        file = (folder / name).resolve()
        assert file.is_relative_to(folder) and name not in names, name
        assert hashlib.sha256(file.read_bytes()).hexdigest() == digest, name
        names.add(name)
    return names


def rows(filename):
    with filename.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def cross_check(code, human, apes, mammals):
    # Check that the two score thresholds have not been interchanged.
    model = rows(code / "sim0.csv")[0]
    values = json.loads((code / "statistics.json").read_text())
    actual = [r for r in rows(code / "combined.csv") if r["threshold"] == "actual"]
    assert len(actual) == 2 and int(model["n"]) == 500_000_000
    assert int(model["rum44_S305"]) == values["conditional1"]["both"] == 152
    assert {int(r["exact_with_rumer"]) for r in actual} == {values["main_actual"]["both"]} == {212}
    expected = Fraction(int(model["rum44"]) * int(model["S305"]), int(model["n"]))
    assert float(expected) == values["conditional1"]["expected_if_independent"]
    print(f"Joint count at 30.5 = 152. Expected under independence = {float(expected):.4f}")

    for folders, filename in [
        ([human, apes, mammals], "target.csv"),
        ([human, mammals], "gene_bounds.tsv.gz"),
        ([apes, mammals], "epo_cores.csv"),
    ]:
        assert len({(folder / filename).read_bytes() for folder in folders}) == 1, filename
    hits = rows(human / "target.csv")
    sites = [r for r in hits if r["intergenic"] == "1"]
    short, long = [rows(d / "human_windows.csv") for d in (apes, mammals)]
    assert len(hits) == 15 and len(sites) == len(short) == len(long) == 6
    assert {tuple(r.items()) for r in sites} == {
        tuple((k, row[k]) for k in hits[0]) for row in short
    }
    for a, b in zip(short, long):
        assert all(a[k] == b[k] for k in hits[0])
        assert len(a["flank1000"]) == 2015 and len(b["flank5000"]) == 10015
        assert a["flank1000"] == b["flank5000"][4000:-4000]
    primates = rows(apes / "core.csv")
    for species, count in (("pan_troglodytes", 6), ("gorilla_gorilla", 6), ("pongo_abelii", 3)):
        block = [r for r in primates if r["species"] == species]
        assert len(block) == 6 and sum(int(r["exact"]) for r in block) == count
    dist = [r for r in rows(apes / "distribution.csv") if r["mode"] == "all" and r["panel"] == "CGO"]
    prob = Fraction(sum(int(r["combinations"]) for r in dist if int(r["matches"]) >= 15),
                    sum(int(r["combinations"]) for r in dist))
    assert round(float(prob), 4) == 0.3185
    print(f"Primate panel, P(total >= 15) = {float(prob):.8f}")

    extended = [r for r in rows(mammals / "extended_cores.csv")
                if r["primate"] == "0" and r["full"] == "1"]
    assert len(extended) == 59
    assert [(r["locus"], r["species"]) for r in extended if r["exact"] == "1"] == [
        ("2", "tupaia_belangeri")
    ]
    controls = [r for r in rows(mammals / "windows.csv") if r["target"] == "0"]
    assert len(controls) == 6371
    zero = Fraction(1)
    for i in range(1, 7):
        group = [r for r in controls if r["locus"] == str(i)]
        zero *= Fraction(sum(r["EXT"] == "0" for r in group), len(group))
    result, = [r for r in rows(mammals / "tests.csv") if (r["panel"], r["test"]) == ("EXT", "AT12")]
    assert 1 - zero == Fraction(int(result["tail"]), int(result["total"]))
    assert float(1 - zero) == float(result["p_ge"]) == 0.4088538154955695
    print(f"Extended panel, P(total >= 1) = {float(1 - zero):.8f}")


def verify(work):
    names = hashes(HERE)
    assert set(ARCHIVES.values()) <= names
    for folder, name in ARCHIVES.items():
        dest = work / folder
        with zipfile.ZipFile(HERE / name) as archive:
            members = archive.namelist()
            assert len(set(members)) == len(members)
            assert all((dest / m).resolve().is_relative_to(dest) for m in members)
            archive.extractall(dest)
    code, human = work / "code/code-study", work / "human/next"
    apes, mammals = work / "apes", work / "mammals"
    for folder in (code, human, apes, mammals):
        hashes(folder)
    earlier = [HERE.parent / "paracelsus-c/Origins-09-Paracelsus-C-Data.zip",
               HERE.parent / "evidence.csv"]
    if not all(p.is_file() for p in earlier):
        print("Standalone mode. Checking archived tables only for previous releases.")
        earlier = []
    subprocess.run([sys.executable, "recheck.py", *earlier], cwd=work / "synthesis", check=True)
    subprocess.run([sys.executable, "qa.py"], cwd=code, check=True)
    subprocess.run(["sh", "reproduce.sh"], cwd=human, check=True)
    for folder in (apes, mammals):
        subprocess.run([sys.executable, "verify.py"], cwd=folder, check=True)
    cross_check(code, human, apes, mammals)
    print("Release checks passed.")


if __name__ == "__main__":
    if not __debug__ or sys.version_info < (3, 11):
        raise SystemExit("Use Python 3.11+ without -O")
    with tempfile.TemporaryDirectory() as temp:
        verify(Path(temp).resolve())
