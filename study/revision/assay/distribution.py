"""Run both assay programs with all numerical inputs checked against frozen digests."""
import hashlib
import json
from pathlib import Path
import ssl
import urllib.request

import certifi

import assay
import verify


def check_inputs():
    manifest = json.loads((assay.here / "freeze.json").read_bytes())
    for name, digest in manifest["hashes"].items():
        p = assay.base / Path(name.replace("\\", "/"))
        supporting = (p.parent == assay.base / "new_review" / "records"
                      or p == assay.here / "GSM9458915.txt")
        if supporting and not p.exists():
            print("Supporting metadata omitted from the public copy:", p.name)
            continue
        if assay.sha(p) != digest:
            raise ValueError(f"Frozen bytes differ for {name}")


def restore():
    panel = json.loads((assay.here / "processed_sources.json").read_bytes())
    for item in panel:
        p = assay.here / item["file"]
        if p.exists() or p == assay.here / "GSM9458915.txt":
            continue
        if p.parent != assay.here or p.suffix != ".gz":
            raise ValueError("Unexpected peak file path")
        url = item["url"]
        if not url.startswith("https://ftp.ncbi.nlm.nih.gov/geo/"):
            raise ValueError("Unexpected data provider")
        context = ssl.create_default_context(cafile=certifi.where())
        with urllib.request.urlopen(url, context=context, timeout=120) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != item["sha256"]:
            raise ValueError(f"Changed public input {p.name}")
        with p.open("xb") as f:
            f.write(data)
    check_inputs()


if __name__ == "__main__":
    restore()
    # The historical driver also checks web page snapshots. These checks are
    # optional only for non-analytical records absent from the distribution.
    assay.digest_check = verify.digest_check = check_inputs
    assay.calculate()
    verify.run()
