import pytest

from kidepolku.ensembles import NVT
from kidepolku.molecule import Molecule
from kidepolku.simulation import Simulation
from kidepolku.system import Box, System
from kidepolku.units import K, fs, nm


@pytest.fixture
def simulation() -> Simulation:
    return Simulation(
        System([Molecule.water()], Box.cubic(3.1 * nm)), NVT(300 * K), 1 * fs, 42
    )
