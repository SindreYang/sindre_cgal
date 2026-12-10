import os


__author__ = ["tom van mele", "petras vestartas"]
__copyright__ = "Block Research Group - ETH Zurich"
__license__ = "See LICENSE and bundled third-party notices"
__email__ = ["van.mele@arch.ethz.ch", "vestartas@arch.ethz.ch"]
__version__ = "1.0.0"

HERE = os.path.dirname(__file__)

HOME = os.path.abspath(os.path.join(HERE, "../../"))
DATA = os.path.abspath(os.path.join(HOME, "data"))
DOCS = os.path.abspath(os.path.join(HOME, "docs"))
TEMP = os.path.abspath(os.path.join(HOME, "temp"))


__all_plugins__ = [
    "sindre_cgal.booleans",
    "sindre_cgal.intersections",
    "sindre_cgal.isolines",
    "sindre_cgal.meshing",
    "sindre_cgal.measure",
    "sindre_cgal.reconstruction",
    "sindre_cgal.triangulation",
    "sindre_cgal.slicer",
    "sindre_cgal.subdivision",
    "sindre_cgal.polylines",
]

__all__ = ["HOME", "DATA", "DOCS", "TEMP"]
