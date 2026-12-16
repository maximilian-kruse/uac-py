# uac-py

**A Framework for Universal Atrial Coordinates**

uac-py is a framework for constructing universal atrial coordinates (UACs) on triangulated surface meshes of the atria. A UAC parameterization cuts the atrial surface into anatomically defined segments and flattens each of them into a two-dimensional $(\alpha, \beta)$ chart. The charts are a coordinate system shared between patients: a field defined on one patient's mesh, for example a fiber orientation, can be transferred to the mesh of another patient through it.

The anatomy is not hard-coded. It is described by a configuration of plain data objects (markers, paths, parameterizations, charts and segments), which a generic pipeline turns into the charts. A configuration for the left atrium with four pulmonary veins, a left atrial appendage and a mitral valve is included, and further anatomies are added as further configurations.

## Key Features

- **Mathematically rigorous**: the surface is subdivided into segments that are mapped onto convex charts, which guarantees a bijective mapping between each segment and its chart (no fold-overs).
- **Anatomy as configuration**: the construction pipeline is generic, and the anatomy is a declarative description of the landmarks, the cuts between them, the segments and their charts.
- **Left atrium configuration included**: pulmonary veins, roof, mitral valve and appendage, as a reference for new configurations.
- **Validity checks of the charts**: fold-overs, boundary multiplicity of the segments and overlaps in the chart are checked.
- **Global tangent basis**: a smooth, mesh-wide parameterization gives every cell a consistent local 2D frame, in which vector fields can be expressed.
- **Field transfer between patients**: scalar and vector fields are moved between a mesh, its UAC charts and the charts of another patient, with cell-wise Jacobians.

:::{note}
**Input meshes.** The input meshes are clean, tagged triangular surface meshes of an atrium. The preparation of raw meshes (decimation, tag transfer, cleanup of tag defects) is not part of this package. uac-py requires Python 3.14 or newer.
:::

## Installation

uac-py is not distributed via pip. We use the [pixi](https://pixi.sh) package manager, which provides a lock file for a reproducible environment. Clone the repository and set up the default environment (tests and linting) in the project root directory:

```bash
git clone https://github.com/maximilian-kruse/uac-py.git
cd uac-py
pixi install
```

Further environments exist for the documentation (`docs`) and for the example notebooks (`examples`), e.g., `pixi install -e examples`.

## Documentation

::::{grid} 1 1 3 3
:gutter: 3

:::{grid-item-card} {octicon}`book;1.4em;card-icon` Concepts
:link: concepts
:link-type: doc
:class-card: uacpy-card

The idea of universal atrial coordinates, the construction pipeline and the anatomy configuration.
:::

:::{grid-item-card} {octicon}`rocket;1.4em;card-icon` UAC Construction
:link: tutorials/la_construction
:link-type: doc
:class-card: uacpy-card

Construct the charts of a left atrium from a tagged mesh.
:::

:::{grid-item-card} {octicon}`workflow;1.4em;card-icon` Tangent Basis
:link: tutorials/la_basis
:link-type: doc
:class-card: uacpy-card

Build a global basis of the mesh, in which vector fields are expressed.
:::

:::{grid-item-card} {octicon}`graph;1.4em;card-icon` Fiber Mapping
:link: tutorials/la_mapping
:link-type: doc
:class-card: uacpy-card

Transfer a fiber field from one patient to another through the charts.
:::

:::{grid-item-card} {octicon}`code-square;1.4em;card-icon` API Reference
:link: api/index
:link-type: doc
:class-card: uacpy-card

Detailed descriptions of all classes and functions in uac-py.
:::
::::

The tutorials are Jupyter notebooks, which are also available in the [examples folder](https://github.com/maximilian-kruse/uac-py/tree/main/examples) of the repository. They use two example left atrium geometries with artificial fiber fields, which are included in the [data folder](https://github.com/maximilian-kruse/uac-py/tree/main/data).

## Development

Tasks are run with `pixi run`:

| Task | Command |
| --- | --- |
| Tests | `pixi run test` |
| Lint | `pixi run lint` |
| Format | `pixi run format` |
| Build documentation | `pixi run -e docs docs` |
| Serve documentation locally | `pixi run -e docs docs-serve` |

Pre-commit hooks check formatting, linting and file hygiene. Install them once with

```bash
pixi run pre-commit install
```

and run them on all files with `pixi run pre-commit run --all-files`.

## License

uac-py is released under the [MIT License](https://github.com/maximilian-kruse/uac-py/blob/main/LICENSE).

```{toctree}
:hidden:
:caption: Background

concepts
```

```{toctree}
:hidden:
:caption: Tutorials

tutorials/la_construction
tutorials/la_basis
tutorials/la_mapping
```

```{toctree}
:hidden:
:caption: Reference

api/index
```
