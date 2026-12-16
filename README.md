![CI](https://img.shields.io/github/actions/workflow/status/maximilian-kruse/uac-py/ci.yaml?label=CI)
![Docs](https://img.shields.io/github/actions/workflow/status/maximilian-kruse/uac-py/docs.yaml?label=Docs)
![Python Version](https://img.shields.io/python/required-version-toml?tomlFilePath=https%3A%2F%2Fraw.githubusercontent.com%2Fmaximilian-kruse%2Fuac-py%2Fmain%2Fpyproject.toml)
![License](https://img.shields.io/github/license/maximilian-kruse/uac-py)
![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)

# uac-py: A Framework for Universal Atrial Coordinates

uac-py is a framework for constructing universal atrial coordinates (UACs) on triangulated surface meshes of the atria. A UAC parameterization cuts the atrial surface into anatomically defined segments and flattens each of them into a two-dimensional $(\alpha, \beta)$ chart. The charts are a coordinate system shared between patients, through which fields such as fiber orientations are transferred from one mesh to another. The anatomy is described by a configuration, and a configuration for the left atrium is included.

## Key Features
- **Mathematically rigorous**
- **Anatomy as configuration**
- **Left atrium configuration included**
- **Validity checks of the charts**
- **Global tangent basis**
- **Field transfer between patients**

> [!NOTE]
> uac-py requires Python 3.14 or newer. The input meshes are clean, tagged triangular surface meshes of an atrium; the preparation of raw meshes (decimation, tag transfer, cleanup of tag defects) is not part of this package.

## Getting Started

uac-py uses the [pixi](https://pixi.sh) package manager, which provides a lock file for a reproducible environment:
```bash
git clone https://github.com/maximilian-kruse/uac-py.git
cd uac-py
pixi install
```
For a first example, see the [UAC construction](https://github.com/maximilian-kruse/uac-py/blob/main/examples/la_construction.ipynb) tutorial notebook, which uses the example geometries in [`data`](https://github.com/maximilian-kruse/uac-py/tree/main/data). Further notebooks are available under [`examples`](https://github.com/maximilian-kruse/uac-py/tree/main/examples); they run in the `examples` environment (`pixi run -e examples jupyter lab`). The fiber fields of the example geometries are artificial and do not stem from patient data.

## Documentation

The [documentation](https://maximilian-kruse.github.io/uac-py/) covers the concepts of the method, the tutorials and the API reference.

## License

uac-py is released under the [MIT License](LICENSE).
