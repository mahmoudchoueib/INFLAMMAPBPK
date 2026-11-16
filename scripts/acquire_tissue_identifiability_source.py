"""Retrieve the explicitly linked 2026 vedolizumab supplement; retain failure status."""

import hashlib
import json
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

import requests

ROOT = Path(__file__).resolve().parents[1]
URL = (
    "https://static-content.springer.com/esm/art%3A10.1007%2Fs40262-026-01682-w/"
    "MediaObjects/40262_2026_1682_MOESM1_ESM.docx"
)


def main():
    out = ROOT / "data/raw/tissue_identifiability"
    out.mkdir(parents=True, exist_ok=True)
    row = {"source": "Parikh2026 supplementary material", "url": URL, "reviewed_date": "2026-11-12"}
    try:
        response = requests.get(URL, timeout=40)
        response.raise_for_status()
        if not response.content.startswith(b"PK"):
            raise ValueError("Response is not a DOCX archive")
        path = out / "Parikh2026_supplement.docx"
        path.write_bytes(response.content)
        with zipfile.ZipFile(path) as archive:
            root = ET.fromstring(archive.read("word/document.xml"))
        ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
        paragraphs = [
            "".join(t.text or "" for t in p.findall(".//w:t", ns))
            for p in root.findall(".//w:p", ns)
        ]
        (out / "Parikh2026_supplement_extracted.txt").write_text(
            "\n".join(paragraphs), encoding="utf-8"
        )
        row.update(
            status="retrieved",
            local_path=str(path.relative_to(ROOT)),
            sha256=hashlib.sha256(response.content).hexdigest(),
            bytes=len(response.content),
        )
    except (requests.RequestException, ValueError, zipfile.BadZipFile, KeyError) as exc:
        row.update(status="not_retrieved", reason=str(exc))
    (ROOT / "data/metadata/tissue_identifiability_sources.json").write_text(
        json.dumps([row], indent=2), encoding="utf-8"
    )
    print(json.dumps(row, indent=2))


if __name__ == "__main__":
    main()
