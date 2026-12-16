"""Shared fixtures for TSOPPY tests."""

from urllib.request import urlopen

import msgspec
import pytest

from tsoppy.general.classes import InPredNomenclature


@pytest.fixture(scope="session")
def nomenclature_path(tmp_path_factory):
    """Download the InPreD nomenclature to a temporary file."""
    url = (
        "https://raw.githubusercontent.com/InPreD/reference/main/"
        "InPreD/sample_id_nomenclature/20261001/nomenclature.yaml"
    )

    file_path = tmp_path_factory.mktemp("reference") / "nomenclature.yaml"

    with urlopen(url, timeout=30) as response:
        file_path.write_bytes(response.read())

    return str(file_path)


@pytest.fixture(scope="session")
def nomenclature(nomenclature_path):
    """Load the InPreD nomenclature."""
    with open(nomenclature_path) as yaml_file:
        return msgspec.yaml.decode(
            yaml_file.read(),
            type=InPredNomenclature,
        )
