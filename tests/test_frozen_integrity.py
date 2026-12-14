"""The vendored frozen algorithms must not change (see docs/provenance.md)."""
import hashlib
from pathlib import Path

import boundcell._frozen as frozen

# SHA256 of the vendored files (original files changed in import lines only).
EXPECTED = {
    "bounds.py": "49100fc5c364cf79dddd5de33c0dc35bf07f77a15a7357844fabf3aeae1e0392",
    "confidence.py": "b03ba753e02c268d191449aa8f16fe96cdf2d0ffa76512b04f858c35661db984",
    "paired_v1.py": "711de713981eb55bc96bb9d18ab8c8514c35ca5b82fb48ee782404c49d4aceb1",
    "paired_v2.py": "f1b9e0915e097bbc4c6368cc053fdac92d6ff48f656560904d3ee047150c449c",
    "paired_v3.py": "82eb6df5e306fd6c7d6a0a878a68c5300439b2888ecff23ab1a7fc969960a120",
    "strict_boundary.py": "8411dde5fbd8a5c2854a05e2a01330bc40806fc0b9b392f61bc1ee56e245383d",
}


def test_vendored_files_unchanged():
    folder = Path(frozen.__file__).parent
    for name, digest in EXPECTED.items():
        assert hashlib.sha256((folder / name).read_bytes()).hexdigest() == digest, name


def test_strict_boundary_is_byte_identical_to_original():
    # This one file needed no import change at all.
    assert EXPECTED["strict_boundary.py"] == frozen.PROVENANCE["strict_boundary.py"][1]


def test_frozen_constants():
    from boundcell._frozen import paired_v3 as v3
    from fractions import Fraction
    assert v3.ALPHA == Fraction(1, 20) and v3.Q == Fraction(1, 5) and v3.C_MAX == Fraction(99, 100)
    assert v3.VERSION == "paired_donor_inference_v3"


def test_imported_package_is_the_public_package():
    import boundcell
    folder = Path(boundcell.__file__).parent
    # The research repository's internal package has no population.py and no _frozen/.
    assert (folder / "population.py").exists() and (folder / "_frozen" / "paired_v3.py").exists()
