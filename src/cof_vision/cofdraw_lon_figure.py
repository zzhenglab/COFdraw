"""Connected molecular projections of the two puckered rims of a lon cage."""

import numpy as np

from .cofdraw_crystal_circuits import bridge_overlap_cost
from .cofdraw_crystal_figures import chemical_drawing


def lon_cage_patch(structure, ring):
    """Lift two basal six-rings and their three axial bridges through one net."""
    if structure.get('provenance', {}).get('net') != 'lon' or not (ring or {}).get('junction_arms'):
        return None
    cell = np.asarray(structure['cell'])
    axis = cell[2] / np.linalg.norm(cell[2])
    coordinates = ring['junction_fractional']
    axial = {}
    basal = {}
    paths = {}

    def lift(site, origin):
        return (site[0], *(a+b for a, b in zip(site[1:], origin[1:])))

    def position(site):
        return (np.asarray(coordinates[str(site[0])]) + site[1:]) @ cell

    for key, arms in ring['junction_arms'].items():
        site = (int(key), 0, 0, 0)
        inclined, vertical = [], []
        for end, arm in arms:
            end = tuple(end)
            vector = position(end) - position(site)
            group = vertical if abs(vector @ axis) > .9 * np.linalg.norm(vector) else inclined
            group.append(end)
            paths[site[0], end] = arm
        if len(vertical) != 1 or len(inclined) != 3:
            return None
        axial[site[0]] = vertical[0]
        basal[site[0]] = sorted(inclined)

    def hexagons(start):
        pending = [[start]]
        while pending:
            walk = pending.pop()
            tip = walk[-1]
            near = [lift(n, tip) for n in basal[tip[0]]]
            if len(walk) == 6:
                if start in near and walk[1] < tip:
                    yield walk
            else:
                pending.extend(walk + [n] for n in near if n not in walk)

    start = tuple(ring['backbone'][0])
    lower = next(hexagons(start), None)
    if lower is None:
        return None
    bridges = [(n, lift(axial[n[0]], n)) for n in lower]
    bridges = [(a, b) for a, b in bridges if (position(b)-position(a)) @ axis > 0]
    if len(bridges) != 3:
        return None
    upper_ends = {b for _, b in bridges}
    upper = next((loop for loop in hexagons(bridges[0][1]) if upper_ends.issubset(loop)), None)
    if upper is None:
        return None

    hubs = lower + upper
    links = list(bridges)
    for rim in (lower, upper):
        links.extend(zip(rim, rim[1:] + rim[:1]))
    sites = set(hubs)
    for a, b in links:
        relative = (b[0], *(v-u for u, v in zip(a[1:], b[1:])))
        sites.update(lift(atom, a) for atom in paths[a[0], relative])
    # Carry full aryl attachment rings at cut arms, including those whose atoms
    # lie across a cell face. Only the next outward bond gets a continuation.
    for hub in hubs:
        sites.update(lift(atom, hub) for atom in ring['junction_caps'][str(hub[0])])

    # Keep the axial bridges vertical and view both rings obliquely. Prefer
    # directions where nonincident bridges project clear of one another.
    ex = cell[0] / np.linalg.norm(cell[0])
    ey = np.cross(axis, ex)
    azimuth, elevation = np.meshgrid(np.radians(np.arange(0, 360, 5)), np.radians([16, 22, 28, 34, 40]))
    face = np.cos(azimuth.ravel())[:, None]*ex + np.sin(azimuth.ravel())[:, None]*ey
    cameras = np.cos(elevation.ravel())[:, None]*face + np.sin(elevation.ravel())[:, None]*axis
    points = np.array([position(site) for site in hubs])
    indices = {site: i for i, site in enumerate(hubs)}
    pairs = np.triu_indices(len(hubs), 1)
    offsets = points[pairs[0]] - points[pairs[1]]
    gap2 = (offsets*offsets).sum(1)[:, None] - (offsets @ cameras.T)**2
    # Each centre carries four aryl groups. Reserve a third of a bridge
    # length between centres before scoring the more distant branches.
    clear = gap2.min(0) > (np.linalg.norm(points[0]-points[1])/3)**2
    if clear.any():
        cameras = cameras[clear]
    costs = .1 * bridge_overlap_cost(points, [(indices[a], indices[b]) for a, b in links], cameras)
    # Edge crossings alone favour a face-on alignment of two hubs. Penalize
    # the atoms of distant branches that land on top of each other in 2D.
    ordered = sorted(sites)
    sample = ordered[::max(1, (len(ordered)+399)//400)]
    atoms = structure['atoms']
    xyz = np.array([(np.asarray(atoms[i]['fractional'])+[x,y,z]) @ cell for i,x,y,z in sample])
    i, j = np.triu_indices(len(xyz), 1)
    deltas = xyz[i] - xyz[j]
    deltas = deltas[(deltas*deltas).sum(1) > 25]
    for batch in np.array_split(deltas, 1 + len(deltas)//512):
        gap = np.sqrt(np.maximum(0., (batch*batch).sum(1)[:, None] - (batch @ cameras.T)**2))
        costs += (np.maximum(2.5 - gap, 0.)**2).sum(axis=0) / len(sample)
    normal = cameras[np.argmin(costs)]
    horizontal = np.cross(axis, normal)
    horizontal /= np.linalg.norm(horizontal)
    return dict(site_images=[[i, [x,y,z]] for i,x,y,z in sorted(sites)],
                junctions=hubs, links=links, direction=normal.tolist(), horizontal=horizontal.tolist())


def lon_framework_segment(structure, edges, ring):
    patch = lon_cage_patch(structure, ring)
    if patch is None:
        return None
    return dict(svg=chemical_drawing(structure, edges, circuit=patch),
                caption='One lon cage · two puckered six-junction rings joined by three axial bridges in one net')
