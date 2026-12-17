"""Verify the published artifacts and recompute key results without network access."""
from collections import defaultdict
import csv
import hashlib
import io
import json
import math
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
PAPER = ROOT / "manuscript"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def rows(archive, name):
    with archive.open(name) as raw:
        with io.TextIOWrapper(raw, encoding="utf-8-sig", newline="") as stream:
            return list(csv.DictReader(stream))


def check_artifacts():
    manifest = (ROOT / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    expected = set()
    for line in manifest:
        digest, name = line.split("  ", 1)
        p = ROOT / name
        require(p.parent == PAPER and sha(p.read_bytes()) == digest, name)
        expected.add(p.name)
    require(expected == {p.name for p in PAPER.iterdir() if p.is_file()},
            "Unexpected or missing manuscript file")
    with ZipFile(PAPER / "Mobile_DNA.docx") as doc:
        require(doc.testzip() is None, "DOCX integrity")
        xml = doc.read("word/document.xml")
        require(xml.count(b"<w:tbl>") == 2 and b"w:lnNumType" in xml, "Tables or lines")
    with ZipFile(PAPER / "Additional_file_3.zip") as code:
        require(code.testzip() is None, "Code archive integrity")
        for path in code.namelist():
            data = code.read(path)
            require(data == (ROOT / "study" / path).read_bytes(), path)
            if path.endswith(".py"):
                compile(data, path, "exec")
        frozen = json.loads(code.read("freeze.json"))
        for name, key in [("run_exp2.py", "engine_sha256"),
                          ("validation.py", "validation_sha256")]:
            require(sha(code.read(name)) == frozen[key], name + " frozen digest")
        plan = sha(code.read("revision/PLAN.md"))
        require(plan in code.read("revision/plan_hash.txt").decode().lower(), "Plan digest")
        print(f"{len(expected)} manuscript files and {len(code.namelist())} study files verified")


def check_data():
    with ZipFile(PAPER / "Additional_file_2.zip") as data:
        require(data.testzip() is None, "Data archive integrity")
        entries = rows(data, "files.csv")
        names = {r["file"] for r in entries}
        require(len(names) == len(entries) == 92, "Expected 92 distinct tables")
        require(names == set(data.namelist()) - {"INDEX.txt", "files.csv"}, "Data index")
        for entry in entries:
            buf = data.read(entry["file"])
            require(len(buf) == int(entry["bytes"]) and sha(buf) == entry["sha256"],
                    entry["file"])
        primary = rows(data, "source/primary_replay.csv")
        revised = rows(data, "source/revision_replay.csv")
        require(len(primary) == 26 and all(r["first"] == r["second"] for r in primary),
                "Original replay ledger")
        require(len(revised) == 35 and all(r["identical"] == "True" for r in revised),
                "Revision replay ledger")
        print("92 tables verified. Replay ledgers match for 26 original and 35 revised outputs.")

        pairs = rows(data, "core/opportunities.csv")
        strata = defaultdict(lambda: [0, 0, 0])
        joint = 0
        for row in pairs:
            h, m = int(row["hpos"]), int(row["mpos"])
            totals = strata[row["stratum"]]
            totals[0] += 1
            totals[1] += h
            totals[2] += m
            joint += h * m
        expected = math.fsum(h * m / n for n, h, m in strata.values())
        require((len(pairs), joint, round(expected, 2)) == (9678, 254, 216.67),
                "Regional overlap")
        print(f"Regional overlap {joint} of {len(pairs)}, expected {expected:.2f}")

        components = {r["term"]: float(r["per1000"])
                      for r in rows(data, "revision/partition/estimates.csv")
                      if r["readout"] == "broad"}
        total = sum(components[k] for k in ("both_informative", "human_only", "mouse_only"))
        direct = components["ERV"] - components["control"]
        require(math.isclose(total, direct, abs_tol=1e-9)
                and math.isclose(total, components["D"], abs_tol=1e-9)
                and round(total, 2) == 1.72, "Paired contrast decomposition")
        print(f"Matched excess difference {total:.2f} per 1000 pairs")


if __name__ == "__main__":
    check_artifacts()
    check_data()
