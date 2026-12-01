"""Bundle the cross-study table and whole-library profiles, with each original run identity."""

import argparse
import json
from pathlib import Path

from export_workbench import archive_files
from library_composition import run
from study_comparison import compare
from pair_matching import measure


def build(airway, parathyroid, fixture, packs, dest):
    atlas = compare(packs / "airway-tables.zip", packs / "parathyroid-tables.zip")
    composition = {
        label: run(folder)
        for label, folder in (("airway", airway), ("parathyroid", parathyroid), ("fixture", fixture))
    }
    if [composition[key]["scientific_fingerprint"] for key in ("airway", "parathyroid")] != [
        x["fingerprint"] for x in atlas["studies"]
    ]:
        raise ValueError("Primary fits and comparative tables differ.")
    dest.mkdir(parents=True, exist_ok=False)

    def encode(data):
        return json.dumps(data, ensure_ascii=True, allow_nan=False, separators=(",", ":")).replace(
            "<", "\\u003c"
        )

    matchings = {
        label: measure(folder)
        for label, folder in (("airway", airway), ("parathyroid", parathyroid), ("fixture", fixture))
    }
    data = {"atlas": atlas, "composition": composition, "matchings": matchings}
    (dest / "studies.js").write_text(
        "globalThis.CL_STUDIES=" + encode(data) + ";\n", encoding="utf-8", newline="\n"
    )
    exports = {"cross-study.json": (encode(atlas) + "\n").encode()}
    exports.update(
        {
            label + "-library-profile.json": (encode(record) + "\n").encode()
            for label, record in composition.items()
        }
    )
    exports.update(
        {
            label + "-pair-matching.json": (encode(record) + "\n").encode()
            for label, record in matchings.items()
        }
    )
    archive_files(dest / "study-tools.zip", exports)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("airway", "parathyroid", "fixture", "packs", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    a = parser.parse_args()
    build(a.airway, a.parathyroid, a.fixture, a.packs, a.out)
