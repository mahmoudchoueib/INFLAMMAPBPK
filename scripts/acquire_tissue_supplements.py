"""Acquire explicitly identified public supporting files; record failures honestly."""

import hashlib
import json
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
SOURCES = {
    "jjab208_supplement.docx": "https://oup.silverchair-cdn.com/oup/backfile/Content_public/"
    "Journal/ecco-jcc/16/6/10.1093_ecco-jcc_jjab208/1/jjab208_suppl_supplementary_material.docx",
    "taurus_supplement.pdf": "https://rcastoragev2.blob.core.windows.net/"
    "a4f3643cddb3832e2409a3208ea2cb97/41590_2024_1994_MOESM1_ESM.pdf",
}


def main():
    folder = ROOT / "data/raw/tissue_supplements"
    folder.mkdir(parents=True, exist_ok=True)
    records = []
    for name, url in SOURCES.items():
        item = {
            "file": str(folder.relative_to(ROOT) / name),
            "url": url,
            "retrieved_date": "2026-11-11",
        }
        try:
            response = requests.get(url, timeout=40)
            response.raise_for_status()
            magic = b"PK" if name.endswith("docx") else b"%PDF"
            if not response.content.startswith(magic):
                raise ValueError("Response is not the expected document type")
            (folder / name).write_bytes(response.content)
            item.update(
                status="retrieved",
                bytes=len(response.content),
                sha256=hashlib.sha256(response.content).hexdigest(),
            )
        except (requests.RequestException, ValueError) as exc:
            item.update(status="not_retrieved", reason=str(exc))
        records.append(item)
    target = ROOT / "data/metadata/tissue_supplement_manifest.json"
    target.write_text(json.dumps(records, indent=2), encoding="utf-8")
    print(json.dumps(records, indent=2))


if __name__ == "__main__":
    main()
