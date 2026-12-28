"""Meshes of solid sections, for stress and heat. Empty parts are cut away."""
import gmsh
import numpy as np

from sim import mesh


def solid_mesh(path, parts, empty, edges, small, large, boundaries=None):
    """A flat section for stress or heat. The parts named in empty are cut away. The mesh is small along the curves that edges() returns."""
    regions = mesh.assemble(parts)
    regions = {name: tags for name, tags in regions.items() if name not in empty}
    numbers = mesh.name_groups(regions, {number: mesh.curves_where(test) for number, test in (boundaries or {}).items()})
    mesh.set_sizes([mesh.grow(edges(regions), small, large, 14)])
    mesh.generate(path)
    return mesh.Mesh(str(path), numbers)


def pole_sides():
    return dict(zip(mesh.ROTOR_SIDES, (mesh.on_side(-1), mesh.on_side(1))))


def rotor_solid(motor, path, fineness=1.0):
    """Rotor iron and magnets of one pole, without the empty parts of the pockets. Fine along the pockets, where the stress peaks."""
    def pocket_edges(regions):
        rim = set(mesh.curves_where(mesh.on_circle(motor["geometry"]["rotor_radius"])))
        magnets = {c for name, tags in regions.items() if name.startswith("magnet") for t in tags for c in gmsh.model.getAdjacencies(2, t)[1]}
        iron = {c for t in regions["rotor_iron"] for c in gmsh.model.getAdjacencies(2, t)[1]}
        others = set(mesh.curves_where(mesh.on_circle(motor["geometry"]["shaft_radius"]))) | set(mesh.curves_where(mesh.on_side(-1))) | set(mesh.curves_where(mesh.on_side(1)))
        return sorted((iron | magnets) - rim - others)

    with mesh.session() as occ:
        (_, gap), *parts = mesh.rotor_parts(motor, False)
        occ.remove([(2, gap)], recursive=True)
        pockets = {name for name, _ in parts if name.startswith("pocket")}
        return solid_mesh(path, parts, pockets, pocket_edges, 0.2 / fineness, 3 / fineness, pole_sides())


def disc_solid(hole, rim, path, pole=False):
    """A plain disc or ring, whole or one pole of it."""
    with mesh.session() as occ:
        if pole:
            parts = [("disc", mesh.sector(hole, rim))]
        else:
            parts = [("disc", occ.addDisk(0, 0, 0, rim * mesh.MM, rim * mesh.MM))] + ([("hole", occ.addDisk(0, 0, 0, hole * mesh.MM, hole * mesh.MM))] if hole else [])
        return solid_mesh(path, parts, {"hole"}, lambda _: mesh.curves_where(mesh.on_circle(hole or rim)), 0.6, 4, pole_sides() if pole else None)


def slab_solid(half, path):
    """Half of a slab, held cold on one face."""
    size = half * mesh.MM
    with mesh.session() as occ:
        return solid_mesh(path, [("slab", occ.addRectangle(0, 0, 0, size, size / 2))], set(), lambda _: [], size / 10, size / 10,
                          {mesh.OUTSIDE: lambda r, a: np.allclose(r * np.cos(a), size, atol=1e-6)})
