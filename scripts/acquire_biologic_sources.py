"""Cache attributed public label pages and a vedolizumab supplement with provenance."""

import hashlib
import json
from pathlib import Path

import requests

from inflammappbpk.molecules.catalogue import biologic_catalogue

ROOT = Path(__file__).resolve().parents[1]


def main():
    folder = ROOT / "data/raw/biologics"
    folder.mkdir(parents=True, exist_ok=True)
    sources = [
        (row.biologic.replace(" ", "_"), row.pk_source) for row in biologic_catalogue().itertuples()
    ]
    sources.append(
        (
            "vedolizumab_supplement",
            "https://pmc.ncbi.nlm.nih.gov/articles/"
            "instance/8528144/bin/izab053_suppl_supplementary-table-s1-s2.docx",
        )
    )
    records = []
    for name, url in sources:
        suffix = ".pdf" if url.endswith(".pdf") else ".docx" if url.endswith(".docx") else ".html"
        record = {
            "source": name,
            "url": url,
            "reviewed_date": "2026-11-11",
            "local_path": (folder / (name + suffix)).relative_to(ROOT).as_posix(),
        }
        try:
            response = requests.get(url, timeout=25)
            response.raise_for_status()
            if suffix == ".pdf" and not response.content.startswith(b"%PDF"):
                raise ValueError("Expected PDF, received a different response")
            if suffix == ".docx" and not response.content.startswith(b"PK"):
                raise ValueError("Expected DOCX, received a different response")
            if suffix == ".html" and any(
                s in response.text.lower()
                for s in ["checking your browser", "verify you are human"]
            ):
                raise ValueError("Browser challenge; source contents not acquired")
            path = folder / (name + suffix)
            path.write_bytes(response.content)
            record.update(
                status="retrieved",
                local_path=path.relative_to(ROOT).as_posix(),
                bytes=len(response.content),
                sha256=hashlib.sha256(response.content).hexdigest(),
            )
        except (requests.RequestException, ValueError) as exc:
            record.update(status="not_retrieved", reason=str(exc))
        records.append(record)
        print(name, record["status"], flush=True)
    (ROOT / "data/metadata/biologic_source_manifest.json").write_text(
        json.dumps(records, indent=2), encoding="utf-8"
    )


if __name__ == "__main__":
    main()
