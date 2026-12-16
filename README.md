![Python Version](https://img.shields.io/python/required-version-toml?tomlFilePath=https%3A%2F%2Fraw.githubusercontent.com%2Fmaximilian-kruse%2Fuac-py%2Fmain%2Fpyproject.toml)
![License](https://img.shields.io/github/license/maximilian-kruse/uac-py)
![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)

# uac-py: A Framework for Universal Atrial Coordinates

uac-py is a framework for constructing universal atrial coordinates (UACs) on triangulated surface meshes of the atria. A UAC parameterization cuts the atrial surface into anatomically defined segments and flattens each of them into a two-dimensional $(\alpha, \beta)$ chart. The charts are a coordinate system shared between patients: a field defined on one patient's mesh, for example a fiber orientation, can be transferred to the mesh of another patient through it.

The anatomy is not hard-coded. It is described by a configuration of plain data objects (markers, paths, parameterizations, charts and segments), which a generic pipeline turns into the charts. A configuration for the left atrium with four pulmonary veins, a left atrial appendage and a mitral valve is included, and further anatomies are added as further configurations.

## Key Features
- **Mathematically rigorous**: the surface is subdivided into segments that are mapped onto convex charts, which guarantees a bijective mapping between each segment and its chart (no fold-overs).
- **Anatomy as configuration**: the construction pipeline is generic, and the anatomy is a declarative description of the landmarks, the cuts between them, the segments and their charts.
- **Left atrium configuration included**: pulmonary veins, roof, mitral valve and appendage, as a reference for new configurations.
- **Validity checks of the charts**: fold-overs, boundary multiplicity of the segments and overlaps in the chart are checked.
- **Global tangent basis**: a smooth, mesh-wide parameterization gives every cell a consistent local 2D frame, in which vector fields can be expressed.
- **Field transfer between patients**: scalar and vector fields are moved between a mesh, its UAC charts and the charts of another patient, with cell-wise Jacobians.

> [!NOTE]
> uac-py requires Python 3.14 or newer. The input meshes are clean, tagged triangular surface meshes of an atrium; the preparation of raw meshes (decimation, tag transfer, cleanup of tag defects) is not part of this package.

## Getting Started

uac-py uses the [pixi](https://pixi.sh) package manager, which provides a lock file for a reproducible environment:
```bash
git clone https://github.com/maximilian-kruse/uac-py.git
cd uac-py
pixi install
```
The example notebooks in [`examples`](https://github.com/maximilian-kruse/uac-py/tree/main/examples) are run in the `examples` environment:
```bash
pixi run -e examples jupyter lab
```
They build on each other, in this order:
1. [UAC construction](https://github.com/maximilian-kruse/uac-py/blob/main/examples/la_construction.ipynb): from a tagged mesh to the UAC charts.
2. [Per-cell tangent basis](https://github.com/maximilian-kruse/uac-py/blob/main/examples/la_basis.ipynb): a global basis of the mesh for vector fields.
3. [Mapping fibers between patients](https://github.com/maximilian-kruse/uac-py/blob/main/examples/la_mapping.ipynb): transfer of a fiber field from one patient to another.

The examples use the left atrium configuration. The directory [`data`](https://github.com/maximilian-kruse/uac-py/tree/main/data) contains two example left atrium geometries, `patient_01` and `patient_02`. The fiber fields on them are artificial, drawn from a Gaussian random field prior, and do not stem from patient data.

## Documentation

A documentation with the background of the method, the description of the anatomy configuration and the API reference will follow.

## License

uac-py is released under the [MIT License](LICENSE).
