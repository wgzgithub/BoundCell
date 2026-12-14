from pathlib import Path

import pytest

EXAMPLES = Path(__file__).resolve().parents[1] / "examples" / "data"


@pytest.fixture
def examples():
    if not EXAMPLES.exists():
        pytest.skip("example data not available (run the tests from a source checkout)")
    return EXAMPLES


def perfect(n, m=100):
    return [dict(donor_id=f"p{i}", control=[0.0] * m, treated=[1.0] * m) for i in range(n)]
