# COMPAS CGAL

![build](https://github.com/compas-dev/compas_cgal/workflows/build/badge.svg)
[![GitHub - License](https://img.shields.io/github/license/compas-dev/compas_cgal.svg)](https://github.com/compas-dev/compas_cgal)
[![PyPI - Latest Release](https://img.shields.io/pypi/v/compas-cgal)](https://pypi.org/project/compas-cgal/)

This package provides Python bindings for specific algorithms of CGAL.
The bindings are generated with Nanobind and data is exchanged using NumPy arrays.

More information of installation, api and other details please follow documentation:
<https://compas.dev/compas_cgal/>

## sindre_cgal development

This repository is a fork of [compas-dev/compas_cgal](https://github.com/compas-dev/compas_cgal), extending CGAL coverage while preserving upstream authorship and existing functionality.

- [Development and acceptance rules (AGENTS.md)](AGENTS.md)
- [Stable CGAL coverage roadmap](docs/stable-cgal-coverage.md)

The independent package-name migration is planned; until it is completed, imports and installation metadata still use the upstream name. New algorithms are not considered validated until their build and tests pass.

## Usage

The provided functionality can be used directly from the `compas_cgal` package
or from `compas.geometry` through the plugin mechanism in COMPAS.

For crash isolation and multiprocessing, see [isolated algorithm execution](docs/process-isolation.md).

For examples, see <https://compas.dev/compas_cgal/latest/examples.html>.

## License

`compas_cgal` is released under the LGPL 3.0 to be compatible with the license of CGAL.
