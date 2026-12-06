"""Transfer the installed occupied Fe baseline to the frozen Fe–C MQM XML."""

import argparse
from copy import deepcopy
from pathlib import Path
import xml.etree.ElementTree as ET

from review_bcc_curvature import digest, snapshot, write_json


SHIFT_H = -727.3741062036597
SHIFT_S = -0.6482366369785901
SOLIDS = ("BCC_A2", "FCC_A1")


def sites(record):
    return tuple(tuple(c.get("refid") for c in s) for s in record.findall("ConstituentArray/Site"))


def write_xml(root, path):
    with path.open("xb") as dest:
        ET.ElementTree(root).write(dest, encoding="utf-8", xml_declaration=True)


def build(control, donor):
    root = ET.parse(control).getroot()
    for name in ("GBCCFE", "GFCCFE", "GHSERFE", "GLIQFE"):
        old = root.find(f"Expr[@id='{name}']")
        replacement = donor.find(f"Expr[@id='{name}']")
        root[list(root).index(old)] = deepcopy(replacement)
    for phase in SOLIDS:
        target = root.find(f"Phase[@id='{phase}']")
        source = donor.find(f"Phase[@id='{phase}']")
        assert all(p.get("type") == "G" for p in source.findall("Parameter"))
        for record in target.findall("Parameter"):
            if record.get("type") in {"BMAGN", "TC", "NT", "THETA", "GD"}:
                assert sites(record) in ((('FE',), ('VA',)), (('FE',), ('C',)))
                target.remove(record)
            else:
                assert record.get("type") in {"G", "L"}
    fe, = [r for r in root.findall("Phase[@id='LIQUID']/Parameter[@type='MQMG']")
           if sites(r) == (("FE",), ("VA",))]
    intervals = fe.findall("Interval")
    assert len(intervals) == 2 and not fe.text.strip()
    for interval in intervals:
        interval.text = f"({interval.text}) + ({SHIFT_H}) - ({SHIFT_S})*T"
    return root


def run(parent, donor_path, output):
    from verify_pinned_fe_xml import verify

    output.mkdir()
    marker = output / ".incomplete"
    marker.touch()
    # Verify the whole frozen control without retaining another full copy.
    from tempfile import TemporaryDirectory

    with TemporaryDirectory() as tmp:
        frozen = Path(tmp)
        snapshot(parent, frozen)
        control = frozen / "Fe-C-zero.xml"
        donor_hash = digest(donor_path)
        export = output / "Fe-C.xml"
        write_xml(build(control, ET.parse(donor_path).getroot()), export)
        evidence = verify(control, donor_path, export, SHIFT_H, SHIFT_S)
        assert digest(donor_path) == donor_hash
    write_json(output / "transfer.json", {"donor_sha256": donor_hash, "delta_H_J_mol": SHIFT_H,
                                          "delta_S_J_mol_K": SHIFT_S, "parity": evidence})
    write_json(output / "manifest.json", {"completion_status": "complete", "installed": False,
        "parent_manifest_sha256": digest(parent / "manifest.json"),
        "files": {name: {"sha256": digest(output / name)} for name in ("Fe-C.xml", "transfer.json")}})
    marker.unlink()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("parent", "donor", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    run(args.parent.resolve(), args.donor.resolve(), args.output.resolve())
