"""Fit an unapproved BCC Fe Cp candidate and save a separate review bundle.

No registry, SER metadata, database, shared fit artifact, or input configuration
is updated. All paths are explicit and relative paths use the working directory.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

from librecalphad_databases import fe_cp_fit

if TYPE_CHECKING:
    from libreCalphad.fitting import CandidateFit

NORMALIZATION_BASIS = fe_cp_fit.NORMALIZATION_BASIS
PHASE = "BCC_A2"


def run_bcc_candidate_fit(
    datasets_directory: str | Path,
    models_file: str | Path,
    output_directory: str | Path,
    *,
    normalization_basis: str = NORMALIZATION_BASIS,
) -> CandidateFit:
    """Select BCC Fe data, fit, save, and return the unapproved candidate."""
    return fe_cp_fit.run_candidate_fit(
        datasets_directory, models_file, output_directory, phase=PHASE,
        magnetic_p=0.37, normalization_basis=normalization_basis,
    )


def main(argv: list[str] | None = None) -> int:
    return fe_cp_fit.main(argv, phase=PHASE, run=run_bcc_candidate_fit, description=__doc__)


if __name__ == "__main__":
    raise SystemExit(main())
