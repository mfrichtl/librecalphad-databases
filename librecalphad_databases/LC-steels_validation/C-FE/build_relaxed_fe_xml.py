"""Export a provisional separable Fe-site vacancy sensitivity arm."""

import argparse
from copy import deepcopy
from pathlib import Path
import xml.etree.ElementTree as ET

from build_pinned_fe_xml import sites, write_xml


def record(phase, kind, layout):
    match, = [p for p in phase.findall(f"Parameter[@type='{kind}']") if sites(p) == layout]
    return deepcopy(match)


def build(pinned, donor):
    tree = ET.parse(pinned).getroot()
    source = ET.parse(donor).getroot()
    for name, host, empty_id, interaction_id in (
        ("BCC_A2", "GBCCFE", "JVBCVAC", "JVBCINT"),
        ("FCC_A1", "GFCCFE", "JVFCVAC", "JVFCINT"),
    ):
        for symbol in (empty_id, interaction_id):
            assert tree.find(f"Expr[@id='{symbol}']") is None
            tree.append(deepcopy(source.find(f"Expr[@id='{symbol}']")))
        phase = tree.find(f"Phase[@id='{name}']")
        unary = source.find(f"Phase[@id='{name}']")
        site = phase.find("Model/ConstituentArray/Site[@id='0']")
        assert [c.get("refid") for c in site] == ["FE"]
        ET.SubElement(site, "Constituent", refid="VA")
        empty = record(unary, "G", (("VA",), ("VA",)))
        interaction = record(unary, "G", (("FE", "VA"), ("VA",)))
        assert empty.text.strip() == empty_id and interaction.text.strip() == interaction_id
        carbon = record(phase, "G", (("FE",), ("C",)))
        assert carbon.text.count(host) == 1
        carbon.text = carbon.text.replace(host, empty_id)
        carbon.find("ConstituentArray/Site[@refid='0']/Constituent").set("refid", "VA")
        carbon_interaction = deepcopy(interaction)
        carbon_interaction.find("ConstituentArray/Site[@refid='1']/Constituent").set("refid", "C")
        phase.extend([empty, interaction, carbon, carbon_interaction])
        if name == "FCC_A1":
            mixing = record(phase, "L", (("FE",), ("C", "VA")))
            mixing.find("ConstituentArray/Site[@refid='0']/Constituent").set("refid", "VA")
            phase.append(mixing)
    return tree


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("pinned", "donor", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    write_xml(build(args.pinned, args.donor), args.output)
