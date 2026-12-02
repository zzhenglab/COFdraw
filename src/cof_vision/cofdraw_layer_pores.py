"""Crop neighboring pores and stacked sheets from their original periodic atom images."""
from itertools import islice, product

import numpy as np

from .cofdraw_crystal_circuits import reference_framework
from .cofdraw_network import _components, inspect_periodic_network


PORE_COUNTS = range(1, 17)


def _face_directions(loop):
    """Two primitive translations to edge-sharing faces of this actual pore."""
    points = np.asarray(loop)

    def edges(vertices):
        corners = [tuple(p) for p in np.round(vertices, 6)]
        return {frozenset((p, q)) for p, q in zip(corners, corners[1:] + corners[:1])}

    rim = edges(points)
    neighbors = set()
    for a, b in product(range(-1, 2), repeat=2):
        if len(rim & edges(points + [a, b, 0])) == 1:
            neighbors.add((a, b))
    if len(neighbors) != len(loop):
        return None
    # In hcb the three pores at a junction all share an edge. Prefer directions
    # in positive lattice coordinates when equivalent settings are available.
    pairs = [(u, v) for u in neighbors for v in neighbors
             if u[0]*v[1] - u[1]*v[0] == 1 and
             (len(loop) == 4 or (v[0]-u[0], v[1]-u[1]) in neighbors)]
    return max(pairs, key=lambda pair: (pair[0][0], pair[1][1], pair)) if pairs else None


def _layer_seed(structure, edges, indices, face_size):
    index = {site: i for i, site in enumerate(indices)}
    layer = {**structure, 'atoms': [structure['atoms'][site] for site in indices]}
    layer_edges = [dict(e, a=index[e['a']], b=index[e['b']]) for e in edges if e['a'] in index]
    faces, _ = reference_framework(layer, layer_edges, limit=1, periodic_rank=2)
    if not faces:
        return None
    seed = faces[1]
    loop = seed['junction_loops'][0]
    directions = _face_directions(loop) if len(loop) == face_size else None
    if not directions:
        return None
    return {'center': np.mean(loop, axis=0).tolist(), 'directions': directions,
            'sites': [[indices[i], shift] for i, shift in seed['site_images']]}


def add_layer_pore_options(report):
    structure = report.get('structure')
    if not structure or not report.get('viewer', {}).get('periodic'):
        return
    provenance = structure.get('provenance', {})
    while provenance.get('kind') == 'explicit_periodic_stacking_hypothesis':
        provenance = provenance.get('parent')
        if not isinstance(provenance, dict):
            return
    template = provenance.get('template') if provenance.get('kind') == 'cofdraw_periodic_starting_model' else None
    if template in ('hcb_3_2', 'hcb_3_3') or provenance.get('template_net') == 'hcb':
        face_size = 6
    elif template == 'sql_4_2':
        face_size = 4
    else:
        return
    edges = report.get('display_edges') or report.get('cell_validation', {}).get('periodic_bonds')
    if not edges:
        network = inspect_periodic_network(structure)
        if network['threshold_sensitivity']['classification_changed']:
            return
        edges = network['edges']
    cell = np.asarray(structure['cell'])
    components, _ = _components(len(structure['atoms']), edges, cell)
    if any(c['periodic_rank'] != 2 or any(v[2] for v in c['independent_cycle_translations'])
           for c in components):
        return
    seeds = [_layer_seed(structure, edges, c['atom_indices'], face_size) for c in components]
    if not seeds or not all(seeds) or any(s['directions'] != seeds[0]['directions'] for s in seeds):
        return
    # Bring each independently traced rim to its actual layer in the unit cell,
    # then choose its nearest in-plane image to the first rim. This preserves
    # the lateral registries of AB/ABC; each shift below is a whole translation.
    for seed in seeds:
        seed['origin'] = (-np.floor(np.asarray(seed['center']) + 1e-8)).astype(int).tolist()
    seeds.sort(key=lambda s: round(s['center'][2] + s['origin'][2], 8))
    first = np.asarray(seeds[0]['center']) + seeds[0]['origin']
    for seed in seeds[1:]:
        delta = np.asarray(seed['center']) + seed['origin'] - first
        shift = min(product(range(-1, 2), repeat=2),
                    key=lambda p: (round(float(np.linalg.norm((delta + [*p, 0]) @ cell)), 7), p))
        seed['origin'][0] += shift[0]
        seed['origin'][1] += shift[1]
    report['display_edges'] = edges
    report['layer_pore_seeds'] = seeds
    report['layer_pore_extents'] = list(PORE_COUNTS)


def layer_pore_view(report, count, layers):
    from .cofdraw_crystal_figures import circuit_viewer
    from .cofdraw_science import _bounds

    if count not in report['layer_pore_extents'] or not 1 <= layers <= 6:
        raise ValueError('Choose an offered pore count and between one and six layers')
    seeds = report['layer_pore_seeds']
    # Expand along two edge-neighbor translations. Each step adds one face
    # while retaining every face already displayed.
    def neighboring_tiles():
        side = 0
        while True:
            for k in range(side):
                yield side, k
            for k in range(side):
                yield k, side
            yield side, side
            side += 1

    tiles = list(islice(neighboring_tiles(), count))
    atoms, bonds = [], []
    for layer in range(layers):
        periods, registry = divmod(layer, len(seeds))
        seed = seeds[registry]
        u, v = np.asarray(seed['directions'])
        origin = np.asarray(seed['origin']) + [0, 0, periods]
        sites = set()
        for i, j in tiles:
            offset = origin + np.r_[i*u + j*v, 0]
            sites.update((site, *(offset + shift).tolist()) for site, shift in seed['sites'])
        view = circuit_viewer(report['structure'], report['display_edges'],
                              [[site, [a, b, c]] for site, a, b, c in sorted(sites)])
        if len(atoms) + len(view['atoms']) > 12000:
            raise ValueError('This view exceeds 12,000 atoms. Choose fewer pores or layers.')
        start = len(atoms)
        bonds.extend([[start + a, start + b] for a, b in view['bonds']])
        atoms.extend(dict(atom, layer=layer) for atom in view['atoms'])
    scope = 'Connected pore rims from the periodic model, with each sheet in its modeled stacking position.'
    return {'count': count, 'layers': layers, 'scope': scope,
            'viewer': {'atoms': atoms, 'bonds': bonds, 'periodic': False, 'units': 'angstrom',
                       'bounds': _bounds([[a['x'], a['y'], a['z']] for a in atoms])}}
