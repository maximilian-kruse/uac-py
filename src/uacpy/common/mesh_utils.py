"""Mesh conversion helpers.
"""

import pyvista as pv


# ==================================================================================================
def convert_unstructured_to_polydata_mesh(mesh: pv.UnstructuredGrid) -> pv.PolyData:
    """Convert an `UnstructuredGrid` of triangles into a `PolyData` surface mesh.

    Several pyvista filters used across this codebase (`extract_values`, `split_bodies`, ...)
    return an `UnstructuredGrid`, but the rest of the pipeline is written against `PolyData`'s API
    (`.faces`, `from_regular_faces`) -- this is the one place that converts back.

    Args:
        mesh: Grid whose cells are all triangles.

    Returns:
        A `PolyData` with the same points and cells, and all point and cell data carried over
        unchanged.
    """
    point_data = mesh.point_data
    cell_data = mesh.cell_data
    polydata_mesh = pv.PolyData(mesh.points, mesh.cells)
    for key in point_data:
        polydata_mesh.point_data[key] = point_data[key]
    for key in cell_data:
        polydata_mesh.cell_data[key] = cell_data[key]

    return polydata_mesh
