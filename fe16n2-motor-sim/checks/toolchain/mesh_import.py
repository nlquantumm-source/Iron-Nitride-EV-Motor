import subprocess
import sys
import tempfile
from pathlib import Path

import gmsh


def write_rings(path, fault):
    middle = 0.0303 if fault == "magnet_1_percent_large" else 0.03
    names = ("air", "magnet") if fault == "regions_swapped" else ("magnet", "air")
    gmsh.initialize()
    gmsh.option.setNumber("General.Verbosity", 1)
    occ = gmsh.model.occ
    disks = [(2, occ.addDisk(0, 0, 0, r, r)) for r in (0.02, middle, 0.04)]
    occ.fragment(disks[2:], disks[:2])
    occ.synchronize()
    by_area = sorted(gmsh.model.getEntities(2), key=lambda s: occ.getMass(*s))
    shaft = min(by_area, key=lambda s: occ.getMass(*s) if contains_origin(s) else 1.0)
    rings = [s for s in by_area if s != shaft]
    inner, outer = sorted(rings, key=lambda s: gmsh.model.getBoundingBox(*s)[3])
    for (_, tag), name in zip((shaft, inner, outer), ("shaft", *names)):
        gmsh.model.addPhysicalGroup(2, [tag], name=name)
    edge = gmsh.model.getBoundary(gmsh.model.getEntities(2), combined=True, oriented=False)
    gmsh.model.addPhysicalGroup(1, [tag for _, tag in edge], name="outside")
    gmsh.option.setNumber("Mesh.MeshSizeMax", 0.003)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.model.mesh.generate(2)
    gmsh.model.mesh.setOrder(2)
    gmsh.write(str(path))
    gmsh.finalize()


def contains_origin(surface):
    return bool(gmsh.model.isInside(2, surface[1], [0.0, 0.0, 0.0]))


def main():
    checker = sys.argv[1]
    fault = sys.argv[2] if len(sys.argv) > 2 else ""
    print("TEXT gmsh_version", gmsh.__version__)
    with tempfile.TemporaryDirectory() as folder:
        mesh = Path(folder) / "rings.msh"
        write_rings(mesh, fault)
        return subprocess.run([checker, "mesh", mesh]).returncode


sys.exit(main())
