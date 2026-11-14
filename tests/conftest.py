import os
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "workflow" / "scripts"))
sys.path.insert(0, str(REPO / "figures" / "_shared"))


def pytest_configure(config):
    config.addinivalue_line(
        "markers", "requires_data: needs staged release artifacts (skipped when absent)"
    )


def data_dir():
    from common import config

    return Path(config.load()["data_dir"])


@pytest.fixture
def release_dir():
    path = data_dir()
    if not path.exists():
        pytest.skip(f"release data not available at {path}")
    return path


@pytest.fixture
def results_dir():
    """Configured output root; an absent root must not fall back or skip."""
    from common import config

    return Path(config.load()["results_dir"])


@pytest.fixture
def optional_result_dir(results_dir):
    """Skip an unrequested audit, but reject a malformed or partial audit."""
    def resolve(relative):
        path = results_dir / relative
        if not path.exists():
            pytest.skip(f"optional preparation audit not requested at {path}")
        assert path.is_dir(), f"Configured audit output is not a directory: {path}"
        return path

    return resolve


def pytest_collection_modifyitems(config, items):
    if data_dir().exists():
        return
    skip = pytest.mark.skip(reason="staged release data absent")
    for item in items:
        if "requires_data" in item.keywords:
            item.add_marker(skip)
