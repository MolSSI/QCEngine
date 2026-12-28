"""
Tests the MDI interface
"""

import pytest
import qcelemental as qcel
from qcelemental.testing import compare_values

import qcengine as qcng
from qcengine.testing import uusing


@uusing("psi4")
@uusing("mdi")
def test_mdi_water():
    json_data = {
        "molecule": qcng.get_molecule("water"),
        "driver": "energy",
        "model": {"method": "SCF", "basis": "sto-3g"},
        "keywords": {"scf_type": "df"},
    }

    engine = qcng.MDIServer(
        "-role DRIVER -name QCEngine -method TEST",
        "psi4",
        qcel.models.v2.Molecule(**qcng.get_molecule("water", return_dict=True)),
        {"method": "SCF", "basis": "sto-3g"},
        {"scf_type": "df"},
    )

    # Test the <@ command
    node = engine.send_node()
    assert node == "@DEFAULT"

    # Test the <NATOMS command
    natom = engine.send_natoms()
    assert natom == 3

    # Test the <COORDS command
    coords = engine.send_coords()
    expected = [0.0, 0.0, -0.12947694, 0.0, -1.49418734, 1.02744651, 0.0, 1.49418734, 1.02744651]
    assert compare_values(expected, coords, atol=1.0e-7)

    # Test the >COORDS command
    expected = [0.1, 0.0, -0.12947694, 0.0, -1.49418734, 1.02744651, 0.0, 1.49418734, 1.02744651]
    engine.recv_coords(expected)
    coords = engine.send_coords()
    assert compare_values(expected, coords, atol=1.0e-7)

    # Test the >ELEMENTS and <ELEMENTS commands
    expected = [8, 1, 1]
    engine.recv_elements(expected)
    elements = engine.send_elements()
    assert compare_values(expected, elements, atol=1.0e-7)

    # Test the <MASSES command
    masses = engine.send_masses()
    expected = [15.99491461957, 1.00782503223, 1.00782503223]
    assert compare_values(expected, masses, atol=1.0e-6)

    # Test the <ENERGY command
    energy = engine.send_energy()
    expected = -74.96475393
    assert compare_values(expected, energy, atol=1.0e-6)

    # Test the <FORCES command
    forces = engine.send_forces()
    expected = [
        -0.0000635769828,
        0.0,
        0.000735537025,
        0.0000317884914,
        0.0202085843,
        -0.000367768513,
        0.0000317884914,
        -0.0202085843,
        -0.000367768513,
    ]
    assert compare_values(expected, forces, atol=1.0e-6)

    # Test the >MASSES command
    expected = [15.99491461957, 1.00782503223, 1.00782503223]
    engine.recv_masses(expected)
    masses = engine.send_masses()
    assert compare_values(expected, masses, atol=1.0e-7)

    # Test the <TOTCHARGE command
    totcharge = engine.send_total_charge()
    expected = 0.0
    assert compare_values(expected, totcharge, atol=1.0e-7)

    # Test the <ELEC_MULT command
    multiplicity = engine.send_multiplicity()
    expected = 1
    assert compare_values(expected, multiplicity, atol=1.0e-7)

    # Test the >TOTCHARGE and >ELEC_MULT commands
    expected = 1.0
    multiplicity = 2
    engine.recv_total_charge(expected)
    engine.recv_multiplicity(multiplicity)
    totcharge = engine.send_total_charge()
    assert compare_values(expected, totcharge, atol=1.0e-7)

    # Test the final energy
    energy = engine.send_energy()
    expected = -74.66669841
    assert compare_values(expected, energy, atol=1.0e-6)

    # Test the EXIT command
    engine.stop()


def test_mdi_local_options_deprecation(monkeypatch):
    from types import SimpleNamespace

    from qcengine import mdi_server

    monkeypatch.setattr(mdi_server, "use_mdi", True)
    monkeypatch.setattr(mdi_server, "MDI_MAJOR_VERSION", 1, raising=False)
    monkeypatch.setattr(mdi_server, "MDI_Init", lambda options: None, raising=False)
    monkeypatch.setattr(mdi_server, "which_import", lambda *args, **kwargs: None)
    for name in ("MDI_Register_Node", "MDI_Register_Command", "MDI_Accept_Communicator"):
        monkeypatch.setattr(mdi_server, name, lambda *args: None, raising=False)
    molecule = SimpleNamespace(fragments=[None], molecular_charge=0.0, molecular_multiplicity=1)

    with pytest.warns(FutureWarning, match="local_options"):
        engine = mdi_server.MDIServer(
            "-role ENGINE",
            "psi4",
            molecule,
            {"method": "SCF", "basis": "sto-3g"},
            {},
            local_options={"ncores": 2, "memory": 1},
            task_config={"memory": 2},
        )

    assert engine.local_options == {"ncores": 2, "memory": 2}
