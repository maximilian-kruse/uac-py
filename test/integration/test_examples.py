"""Regression tests for the example notebooks.

All code cells of each notebook in `examples/` are executed in-process, so no Jupyter kernel is
required. Besides checking that the notebooks run without errors, key results are pinned against
the committed data.

The notebooks read and write `../data` relative to their own directory, so they run on a copy of
`data/` in a temporary directory: the committed data is never overwritten. Plots are skipped
(`Plotter.show` does nothing), since there is no display; the plotting calls themselves still
build their meshes and plotters.
"""

import functools
import json
import shutil
from pathlib import Path
from unittest import mock

import numpy as np
import pytest
import pyvista as pv
from numpy.testing import assert_allclose

from uacpy.common import mesh_utils
from uacpy.construction import check
from uacpy.output import serialization

pytestmark = pytest.mark.slow

REPOSITORY_DIR = Path(__file__).parents[2]
EXAMPLES_DIR = REPOSITORY_DIR / "examples"
DATA_DIR = REPOSITORY_DIR / "data"
MAPPING_SNAPSHOT_PATH = Path(__file__).parent / "snapshots" / "mapped_fibers_to_patient_01.npz"
NOTEBOOKS = sorted(path.stem for path in EXAMPLES_DIR.glob("*.ipynb"))
NUM_UAC_SUBMESHES = 20
BASIS_ATOL = 1e-5
FIBER_ATOL = 1e-5


# ==================================================================================================
@pytest.fixture(scope="module")
def working_directory(tmp_path_factory) -> Path:
    """A temporary directory with a copy of `data/`, and an `examples` directory to run in."""
    root = tmp_path_factory.mktemp("examples_run")
    shutil.copytree(DATA_DIR, root / "data")
    (root / "examples").mkdir()
    return root


# --------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def run_notebook(working_directory):
    """Function executing all code cells of an example notebook, returning its namespace.

    The notebooks run in `working_directory / "examples"`, in the order they are requested, on the
    data the earlier ones left behind; each notebook is run once.
    """

    @functools.cache
    def run(name: str) -> dict:
        notebook = json.loads((EXAMPLES_DIR / f"{name}.ipynb").read_text())
        namespace = {"__name__": name}
        # Notebooks load data relative to their own directory
        with (
            pytest.MonkeyPatch.context() as monkeypatch,
            mock.patch.object(pv.Plotter, "show", return_value=None),
        ):
            monkeypatch.chdir(working_directory / "examples")
            for index, cell in enumerate(notebook["cells"]):
                if cell["cell_type"] == "code":
                    source = "".join(cell["source"])
                    exec(compile(source, f"{name}.ipynb[cell {index}]", "exec"), namespace)  # noqa: S102
        return namespace

    return run


# ==================================================================================================
def test_all_notebooks_are_found():
    assert {"la_construction", "la_basis", "la_mapping"} <= set(NOTEBOOKS)


@pytest.mark.parametrize("name", NOTEBOOKS)
def test_notebook_runs(run_notebook, name):
    run_notebook(name)


def test_la_construction_results(run_notebook, working_directory):
    namespace = run_notebook("la_construction")
    data = namespace["uac_constructor"].data

    assert len(data.uac_submesh_data) == NUM_UAC_SUBMESHES
    assert check.check_uac_mesh_validity(data.uac_submesh_data)
    assert check.check_uac_tiling(data.submesh_boundary_data)

    saved = serialization.load_uac_submeshdata(
        working_directory / "data" / "patient_01" / "uac_submesh_data.npz"
    )
    assert set(saved) == set(data.uac_submesh_data)
    for key, submesh in data.uac_submesh_data.items():
        assert_allclose(saved[key].alpha, submesh.alpha, err_msg=str(key))
        assert_allclose(saved[key].beta, submesh.beta, err_msg=str(key))


def test_la_basis_results(run_notebook, working_directory):
    namespace = run_notebook("la_basis")
    basis_vectors = namespace["basis_vecs"]
    mesh = namespace["mesh"]

    assert basis_vectors.shape == (mesh.n_cells, 3, 2)
    # Orthonormal tangent frames
    assert_allclose(np.linalg.norm(basis_vectors, axis=1), 1.0, atol=1e-6)
    assert_allclose(
        np.einsum("ij,ij->i", basis_vectors[..., 0], basis_vectors[..., 1]), 0.0, atol=1e-6
    )
    # The committed basis is the output of this notebook
    committed = np.load(DATA_DIR / "patient_02" / "basis_vecs.npy")
    assert_allclose(basis_vectors, committed, atol=BASIS_ATOL)
    assert_allclose(
        np.load(working_directory / "data" / "patient_02" / "basis_vecs.npy"), basis_vectors
    )


def test_la_mapping_results(run_notebook, working_directory):
    namespace = run_notebook("la_mapping")
    mapped_fibers = namespace["mapped_fibers"]
    target_mesh = namespace["target_mesh_original"]

    assert mapped_fibers.shape == (target_mesh.n_cells, 3)
    assert_allclose(np.linalg.norm(mapped_fibers, axis=1), 1.0, atol=1e-9)
    # Tangent to the target cells
    target_surface = mesh_utils.convert_unstructured_to_polydata_mesh(target_mesh)
    normals = np.array(
        target_surface.compute_normals(cell_normals=True, point_normals=False).cell_data["Normals"]
    )
    assert_allclose(np.einsum("ij,ij->i", mapped_fibers, normals), 0.0, atol=1e-6)
    assert_allclose(mapped_fibers, np.load(MAPPING_SNAPSHOT_PATH)["patient_02"], atol=FIBER_ATOL)
    saved_path = working_directory / "data" / "patient_01" / "fiber_field_from_patient_02.npy"
    assert_allclose(np.load(saved_path), mapped_fibers)
