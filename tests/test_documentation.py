"""Check maintained workflow links without freezing their prose or migration history."""

from pathlib import Path
import re

import pytest


@pytest.mark.parametrize("relative", [
    "README.md", "AGENTS.md", "docs/fe-candidate-driver.md",
    "docs/database-testing.md",
    "docs/thermochemical-trials.md", "docs/endmember-implementation.md",
    "docs/nonstable-unary-baselines.md",
    "docs/endmember-integration.md", "docs/endmember-export-audit.md",
    "docs/unary-reference-state-export.md",
    "examples/endmember_export_audit/README.md",
    "librecalphad_databases/LC-steels_validation/FE/README.md",
    "librecalphad_databases/LC-steels_validation/C/README.md",
    "examples/historical/README.md",
])
def test_workflow_documentation_local_links_exist(relative):
    repository = Path(__file__).resolve().parents[1]
    path = repository / relative
    text = path.read_text()
    assert len(re.findall(r"^```", text, flags=re.MULTILINE)) % 2 == 0
    prose = re.sub(r"```.*?```", "", text, flags=re.DOTALL)
    for target in re.findall(r"\]\(([^)]+)\)", prose):
        if target.startswith(("http://", "https://", "#")):
            continue
        assert (path.parent / target.split("#", 1)[0]).is_file(), (relative, target)
