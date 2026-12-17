"""Construct bounded molecular drawings on diamond, platinum sulfide and kagome net fragments."""
from itertools import combinations, permutations

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from .cofdraw_depiction import compute_2d_coords, port_symmetry_ranks
from .framework_drawing import _ports


def _skeleton(diamond):
    if diamond:
        # The ten vertices of one adamantane cage in the diamond lattice.
        tetra = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / np.sqrt(3)
        centers = list(tetra)
        edges = []
        for a, b in combinations(range(4), 2):
            middle = len(centers)
            centers.append(tetra[a] + tetra[b])
            edges.extend([(a, middle), (middle, b)])
        return np.array(centers), edges
    # One kagome star: every hexagon edge is shared with an exterior triangle.
    angles = np.arange(6) * np.pi / 3
    ring = np.column_stack((np.cos(angles), np.sin(angles), np.zeros(6)))
    centers = list(ring)
    ring_edges = [(i, (i + 1) % 6) for i in range(6)]
    edges = list(ring_edges)
    for i, j in ring_edges:
        tip = len(centers)
        centers.append(ring[i] + ring[j])
        edges.extend([(i, tip), (tip, j)])
    return np.array(centers), edges


def _diamond_cages(count):
    """Grow one cage across up to four hexagonal faces of the same diamond net."""
    base, base_edges = _skeleton(True)
    lattice = np.rint(base * np.sqrt(3)).astype(int)
    # Each neighboring cage is inverted about the center of a six-junction face.
    # Index by lattice position so the shared nodes and linkers appear only once.
    sites, edges, seen_edges, first_degrees = {}, [], set(), []
    offsets = [np.zeros(3, dtype=int), *(-lattice[:count - 1])]
    for cage, offset in enumerate(offsets):
        indexes = []
        for i, point in enumerate(lattice if cage == 0 else -lattice):
            site = tuple(point + offset)
            if site not in sites:
                sites[site] = len(sites)
                first_degrees.append(3 if i < 4 else 2)
            indexes.append(sites[site])
        for a, b in base_edges:
            edge = (indexes[a], indexes[b])
            key = tuple(sorted(edge))
            if key not in seen_edges:
                seen_edges.add(key)
                edges.append(edge)
    return np.array(list(sites)) / np.sqrt(3), edges, first_degrees


def _coordinates(component, spatial):
    mol = Chem.MolFromSmiles(component["fragment_smiles"])
    ports = _ports(mol)
    if spatial:
        # Neutral carbon caps preserve port atom indices during embedding.
        capped = Chem.RWMol(mol)
        for dummy, _ in ports.values():
            capped.ReplaceAtom(dummy, Chem.Atom(6))
        Chem.SanitizeMol(capped)
        capped = Chem.AddHs(capped)
        params = AllChem.ETKDGv3()
        params.randomSeed = 300
        if AllChem.EmbedMolecule(capped, params) != 0:
            raise ValueError("Could not embed the selected tetrahedral building block")
        xyz = capped.GetConformer().GetPositions()[:mol.GetNumAtoms()].copy()
    else:
        compute_2d_coords(mol)
        xyz = mol.GetConformer().GetPositions()
    ends = [neighbor for _, neighbor in ports.values()]
    xyz -= xyz[ends].mean(axis=0)
    return xyz, ports


def _unit(vectors):
    return vectors / np.linalg.norm(vectors, axis=-1, keepdims=True)


def _orient_node(xyz, ports, directions):
    # Fit actual molecular arms to incident edges without reflecting stereocenters.
    best = None
    for keys in permutations(ports, len(directions)):
        arms = _unit(xyz[[ports[key][1] for key in keys]])
        u, _, vt = np.linalg.svd(arms.T @ directions)
        rotation = u @ np.diag([1, 1, np.linalg.det(u @ vt)]) @ vt
        error = np.linalg.norm(arms @ rotation - directions)
        if best is None or error < best[0] - 1e-9:
            best = error, keys, rotation
    return best[1], xyz @ best[2]


def _view(spatial):
    # Oblique, orthographic view. Store XYZ for other projections of the same graph.
    azimuth, elevation = np.radians([24, 27])
    ca, sa = np.cos(azimuth), np.sin(azimuth)
    ce, se = np.cos(elevation), np.sin(elevation)
    return np.array([[ca, -sa * se], [sa, ca * se], [0, ce]]) if spatial else np.eye(3)[:, :2]


def _add_block(items, atoms, view, spatial, kind, index, xyz, ports):
    name = f"{kind}{index + 1}"
    keys = sorted(ports)
    items.append(dict(id=name, component=kind, incoming_port=keys[0], outgoing_port=keys[1],
                      layout_position=(xyz.mean(axis=0) @ view).round(5).tolist()))
    for atom, pos in enumerate(xyz):
        row = dict(instance=name, fragment_atom_index=atom, xy=(pos @ view).round(5).tolist())
        if spatial:
            row["xyz"] = pos.round(5).tolist()
            row["depth"] = round(float(pos @ np.cross(view[:, 0], view[:, 1])), 5)
        atoms[name, atom] = row
    return name


def _cn_junctions(components, items, connections, atoms, view, spatial, *, reduced=False, bond_view=None):
    """Place the C–N or C=N zigzag between the two fixed scaffold anchors."""
    ends = {}
    for kind, component in components.items():
        mol = Chem.MolFromSmiles(component["fragment_smiles"])
        for port, (dummy, joined) in _ports(mol).items():
            atom = mol.GetAtomWithIdx(joined)
            neighbors = [a.GetIdx() for a in atom.GetNeighbors() if a.GetIdx() != dummy]
            if len(neighbors) == 1:
                ends[kind, port] = (atom.GetSymbol(), joined, neighbors[0])
    kinds = {i["id"]: i["component"] for i in items}
    normal = np.cross(view[:, 0], view[:, 1])
    # A different projection of a spatial patch should preserve its atomic coordinates.
    bond_view = view if bond_view is None else bond_view
    bond_normal = np.cross(bond_view[:, 0], bond_view[:, 1])
    # Parallel scaffold bonds and a 60° turn give a conventional skeletal
    # zigzag. Scale nominal length ratios to the available anchor span.
    scaffold_c, junction, scaffold_n = (1.51, 1.47, 1.42) if reduced else (1.47, 1.28, 1.42)
    axial = scaffold_c + scaffold_n + junction * 0.5
    lateral = junction * np.sqrt(3.) / 2
    span_squared = axial**2 + lateral**2
    for edge in connections:
        groups = {}
        for end in (edge["a"], edge["b"]):
            name = end["instance"]
            info = ends.get((kinds[name], end["port"]))
            if info:
                symbol, joined, anchor = info
                pos = atoms[name, anchor]
                groups[symbol] = (atoms[name, joined], np.array(pos["xyz"] if spatial else [*pos["xy"], 0.]))
        if set(groups) != {"C", "N"}:
            continue
        carbon, left = groups["C"]
        nitrogen, right = groups["N"]
        delta = right - left
        distance = np.linalg.norm(delta)
        if distance < 1e-8:
            raise ValueError("The two C–N attachment sites coincide in this net drawing.")
        along = delta / distance
        # The azimuth around the attachment axis is free in this unrelaxed
        # schematic. Choose a transverse direction visible in the initial view.
        transverse = np.cross(bond_normal, along)
        if np.linalg.norm(transverse) < 1e-8:
            transverse = bond_view[:, 0]
        arm = (axial * along - lateral * _unit(transverse)) * distance / span_squared
        for row, xyz in ((carbon, left + scaffold_c * arm), (nitrogen, right - scaffold_n * arm)):
            row["xy"] = (xyz @ view).round(5).tolist()
            if spatial:
                row.update(xyz=xyz.round(5).tolist(), depth=round(float(xyz @ normal), 5))


def _complete_kagome_arms(component, kind, items, atoms, connections, linker_ports):
    """Continue a symmetry-equivalent opposite arm at the edge of the finite star."""
    mol = Chem.MolFromSmiles(component["fragment_smiles"])
    ports = _ports(mol)
    ranks = port_symmetry_ranks(mol)
    anchors = {}
    for port, (dummy, terminal) in ports.items():
        neighbors = [a.GetIdx() for a in mol.GetAtomWithIdx(terminal).GetNeighbors() if a.GetIdx() != dummy]
        if len(neighbors) != 1:
            return
        anchors[port] = neighbors[0]
    # net_patch stores each edge with its node first and its spacer second.
    partners = {}
    for edge in connections:
        node, spacer = edge["a"], edge["b"]
        other = linker_ports[spacer["port"]][1]
        partners[node["instance"], node["port"]] = atoms[spacer["instance"], other]["xy"]
    for item in items:
        if item["component"] != kind:
            continue
        name = item["id"]
        open_ports = [p for p, (dummy, _) in ports.items() if (name, dummy) in atoms]
        if not open_ports:
            continue
        xy = {p: np.array(atoms[name, anchor]["xy"]) for p, anchor in anchors.items()}
        center = np.mean(list(xy.values()), axis=0)
        for p in open_ports:
            dummy, terminal = ports[p]
            for q, (other_dummy, other_terminal) in ports.items():
                if q in open_ports or ranks[other_dummy] != ranks[dummy]:
                    continue
                if not np.allclose(xy[p] + xy[q], 2 * center, rtol=0, atol=0.02):
                    continue
                # Rotate the occupied arm by half a turn about the node, including
                # its first scaffold bond. The molecular backbone stays fixed.
                anchor_sum = xy[p] + xy[q]
                atoms[name, terminal]["xy"] = (anchor_sum - atoms[name, other_terminal]["xy"]).round(5).tolist()
                atoms[name, dummy]["xy"] = (anchor_sum - partners[name, q]).round(5).tolist()
                break


def net_patch(components, node, diamond, bond_order, *, cages=1):
    linker = "B" if node == "A" else "A"
    first_degrees = None
    if diamond and cages > 1:
        centers, edges, first_degrees = _diamond_cages(cages)
    else:
        centers, edges = _skeleton(diamond)
    node_xyz, node_ports = _coordinates(components[node], diamond)
    link_xyz, link_ports = _coordinates(components[linker], False)
    p, q = sorted(link_ports)
    left, right = (link_ports[k][1] for k in (p, q))
    axis = _unit(link_xyz[right] - link_xyz[left])
    across = np.array([-axis[1], axis[0], 0])
    radius = np.mean([np.linalg.norm(node_xyz[n]) for _, n in node_ports.values()])
    linkage = components[node]["linkage"]
    imine = linkage in ("imine", "alkyl_imine")
    reduced = not diamond and linkage in ("secondary_amine", "reduced_alkyl_imine")
    gap = 0.8 if imine or reduced else 1.4
    centers *= 2 * radius + np.linalg.norm(link_xyz[right] - link_xyz[left]) + 2 * gap
    view = _view(diamond)
    linker_plane_normal = np.cross(view[:, 0], view[:, 1])
    if diamond:
        # Orthographic sightline fitted to the ten COF-300 junctions in Ma et al.,
        # Science 361, Fig. 2A (doi:10.1126/science.aat7679). Roll the view so the
        # long [111] cage edges stand upright. Only the 2D projection changes.
        sightline = _unit(np.array([-.4312, .8936, -.1249]))
        horizontal = _unit(np.cross([1., 1., 1.], sightline))
        view = np.column_stack((horizontal, np.cross(sightline, horizontal)))
    items, atoms, connections, ends = [], {}, [], {}

    for i, center in enumerate(centers):
        neighbors = [b if a == i else a for a, b in edges if i in (a, b)]
        directions = _unit(centers[neighbors] - center)
        # Keep the pose and port assignments established when this node first
        # appeared. Only free arms can make bonds to the new neighboring cage.
        seed = first_degrees[i] if first_degrees is not None else len(directions)
        keys, oriented = _orient_node(node_xyz, node_ports, directions[:seed])
        if seed < len(directions):
            free = [key for key in node_ports if key not in keys]
            def arm_error(assignment):
                arms = _unit(oriented[[node_ports[k][1] for k in assignment]])
                return np.linalg.norm(arms - directions[seed:])
            keys += min(permutations(free, len(directions) - seed), key=arm_error)
        coords = oriented + center
        name = _add_block(items, atoms, view, diamond, node, i, coords, node_ports)
        for j, key in zip(neighbors, keys):
            dummy, atom = node_ports[key]
            ends[i, j] = (dict(instance=name, port=key), coords[atom], dummy)

    for i, (a, b) in enumerate(edges):
        end_a, point_a, dummy_a = ends[a, b]
        end_b, point_b, dummy_b = ends[b, a]
        along = _unit(point_b - point_a)
        start, finish = point_a + gap * along, point_b - gap * along
        # Draw the linker in a plane containing its two real attachment atoms.
        # Its transverse basis stays in the picture plane for legible rings.
        sideways = _unit(np.cross(linker_plane_normal, along))
        offset = link_xyz - link_xyz[left]
        fraction = (offset @ axis) / np.linalg.norm(link_xyz[right] - link_xyz[left])
        xyz = start + fraction[:, None] * (finish - start) + np.outer(offset @ across, sideways)
        name = _add_block(items, atoms, view, diamond, linker, i, xyz, link_ports)
        for end, dummy, key in ((end_a, dummy_a, p), (end_b, dummy_b, q)):
            connections.append(dict(a=end, b=dict(instance=name, port=key), bond_order=bond_order))
            del atoms[end["instance"], dummy], atoms[name, link_ports[key][0]]
    if imine or reduced:
        _cn_junctions(components, items, connections, atoms, view, diamond, reduced=reduced)
        if not diamond:
            _complete_kagome_arms(components[node], node, items, atoms, connections, link_ports)
    return items, connections, list(atoms.values())


def _pts_neighbors(site):
    # PtS basis (AFLOW AB_tP4_131_c_e-001), in units of (a/2, a/2, c/4).
    # Pt sites have one horizontal axis; the S site's axis alternates above/below.
    x, y, z = site
    neighbors = []
    for dz in (-1, 1):
        planar_level = z if z % 2 == 0 else z + dz
        for side in (-1, 1):
            dx, dy = (0, side) if planar_level % 4 == 0 else (side, 0)
            neighbors.append((x + dx, y + dy, z + dz))
    return neighbors


def pts_patch(components, tetra, bond_order, *, shells=2):
    """Complete coordination shells about one Pt–S edge, with open boundary arms."""
    planar = "A" if tetra == "B" else "B"
    sites = {(0, 1, 0), (0, 0, 1)}
    for _ in range(shells):
        sites |= {n for site in sites for n in _pts_neighbors(site)}
    sites = sorted(sites)
    index = {site: i for i, site in enumerate(sites)}
    fragments = {kind: _coordinates(component, spatial=kind == tetra)
                 for kind, component in components.items()}
    # Idealized c/a = sqrt(2) yields tetrahedral S and coplanar rectangular Pt.
    metric = np.array([1., 1., 1. / np.sqrt(2.)])
    imine = components[tetra]["linkage"] in ("imine", "alkyl_imine")
    gap = 0.8 if imine else 1.4
    blocks, edges, target_deltas = [], [], []
    for site in sites:
        kind = tetra if site[2] % 2 else planar
        xyz, ports = fragments[kind]
        neighbors = _pts_neighbors(site)
        directions = _unit((np.array(neighbors) - site) * metric)
        keys, oriented = _orient_node(xyz, ports, directions)
        blocks.append((kind, oriented, dict(zip(neighbors, keys))))

    for i, site in enumerate(sites):
        ka, xa, pa = blocks[i]
        for neighbor, key in pa.items():
            j = index.get(neighbor)
            if j is None or j <= i:
                continue
            kb, xb, pb = blocks[j]
            other_key = pb[site]
            end_a = fragments[ka][1][key][1]
            end_b = fragments[kb][1][other_key][1]
            direction = _unit((np.array(neighbor) - site) * metric)
            edges.append((i, key, j, other_key))
            target_deltas.append(xa[end_a] - xb[end_b] + gap * direction)

    # Fit translations jointly around all closed rings; keep each monomer rigid.
    incidence = np.zeros((len(edges), len(sites)))
    for k, (i, _, j, _) in enumerate(edges):
        incidence[k, i], incidence[k, j] = -1, 1
    centers = np.linalg.lstsq(incidence, target_deltas, rcond=None)[0]
    items, atoms, connections, names = [], {}, [], []
    # Look along the basal (2, 1, 0) direction, with c vertical. Both sets of
    # quadrangular faces stay open and their rows of tetrahedral nodes separate.
    view = np.column_stack((_unit(np.array([1., -2., 0.])), [0., 0., 1.]))
    for i, (kind, xyz, _) in enumerate(blocks):
        names.append(_add_block(items, atoms, view, True, kind, i, xyz + centers[i], fragments[kind][1]))
    for i, a, j, b in edges:
        connections.append(dict(a=dict(instance=names[i], port=a), b=dict(instance=names[j], port=b),
                                bond_order=bond_order))
        del atoms[names[i], fragments[blocks[i][0]][1][a][0]]
        del atoms[names[j], fragments[blocks[j][0]][1][b][0]]
    if imine:
        _cn_junctions(components, items, connections, atoms, view, True, bond_view=_view(True))
    return items, connections, list(atoms.values())


def junction_options(recipe):
    """Return each distinct, branching building block in the chosen spatial net."""
    from .cofdraw_chemistry import inspect_monomer
    from .cofdraw_spatial import SPATIAL, component_shapes
    from .cofdraw_planar import LOCAL_FACES

    key = (recipe.get('selected_template') or {}).get('id')
    if key == 'branched_4_3':
        degrees, shapes = (4, 3), ('tetrahedral', 'triangular')
        if set(component_shapes(recipe['components'])) != set(shapes):
            return []
    elif key in (*LOCAL_FACES, 'alternating_hexagon'):
        degrees, shapes = (4, 3), ('tetrahedral', 't_shaped')
        if set(component_shapes(recipe['components'])) != set(shapes):
            return []
    elif key in SPATIAL:
        degrees, shapes = SPATIAL[key]['degrees'], SPATIAL[key]['shapes']
    else:
        return []
    components = recipe['components']
    first = components['A']
    primary = 'A' if first['connectivity'] == degrees[0] else 'B'
    if key == 'pts_4_4':
        # Both have four sites. Both geometry classifiers are accepted at preparation.
        inspected = inspect_monomer(first['monomer_smiles'])
        tetra = any(inspected[field].get(first['role']) == 'tetrahedral'
                    for field in ('attachment_directions', 'site_shapes'))
        primary = 'A' if tetra else 'B'
    other = 'B' if primary == 'A' else 'A'
    sites = [(role, shape) for role, shape in zip((primary, other), shapes)
             if components[role]['connectivity'] >= 3]
    # Existing projects use "junction" for the tetrahedral view whenever present.
    sites.sort(key=lambda pair: pair[1] != 'tetrahedral')
    sizes = {k: Chem.MolFromSmiles(c['fragment_smiles']).GetNumAtoms() for k, c in components.items()}
    titles = {'prismatic': 'Trigonal-prismatic', 'quadrangular': 'Quadrangular',
              'tetrahedral': 'Tetrahedral', 'triangular': 'Triangular', 't_shaped': 'T-shaped'}
    options = []
    for (hub, shape), mode in zip(sites, ('junction', 'junction_partner')):
        partner = 'B' if hub == 'A' else 'A'
        degree = components[hub]['connectivity']
        label = titles[shape] + ' junction'
        if shapes[0] == shapes[1]:
            name = components[hub].get('label') or hub
            if name == components[partner].get('label'):
                name = hub
            label += ' · ' + name
        options.append(dict(value=mode, extent_mode=mode, repeats=1, label=label, pores=0,
                            center_component=hub, geometry=shape, coordination=degree,
                            atoms=sizes[hub] + degree * (sizes[partner] - 2)))
    return options


def _tetraaryl_center(mol):
    """Find the central atom only when its four aryl arms are independent."""
    ports = {i for i, _ in _ports(mol).values()}
    for center in mol.GetAtoms():
        if center.GetSymbol() not in ('C', 'Si') or center.GetDegree() != 4:
            continue
        arms = center.GetNeighbors()
        if not all(a.GetIsAromatic() and a.GetAtomicNum() == 6 for a in arms):
            continue
        cut = Chem.RWMol(mol)
        for atom in arms:
            cut.RemoveBond(center.GetIdx(), atom.GetIdx())
        fragments = Chem.GetMolFrags(cut)
        if len(fragments) == 5 and all(len(ports.intersection(f)) == 1 for f in fragments if center.GetIdx() not in f):
            return center.GetIdx()
    return None


def molecular_junction(recipe, option):
    """Use every hub port once and keep the full reacted partner at each arm."""
    from .cofdraw_mixed import _block, _turn, join_fragments
    from .cofdraw_reticular_scheme import junction_layout
    from .cofdraw_spatial import ProjectionConflict, check_projection, clear_junctions

    hub = option['center_component']
    partner = 'B' if hub == 'A' else 'A'
    components = recipe['components']
    geometry = {k: _block(c, planar_pore=True) for k, c in components.items()}
    core, ports, xy, rays = geometry[hub]
    leaf, leaf_ports, local, leaf_rays = geometry[partner]
    # Where a drawn arm specifies a partner site, choose only chemically
    # equivalent sites on its neighboring block. Prefer the most complete hub.
    owners = {i['id']: i['component'] for i in recipe['instances']}
    assigned = {}
    for edge in recipe['connections']:
        left, right = edge['a'], edge['b']
        if owners[left['instance']] != hub:
            left, right = right, left
        assigned.setdefault(left['instance'], {})[left['port']] = right['port']
    by_arm = {}
    for mapping in sorted(assigned.values(), key=len):
        by_arm.update(mapping)
    representative = next(iter(by_arm.values()))
    leaf_tags = _ports(leaf)
    ranks = port_symmetry_ranks(leaf)
    heavy = [a.GetIdx() for a in leaf.GetAtoms() if a.GetAtomicNum() > 1]
    occupied = xy[[a.GetIdx() for a in core.GetAtoms() if a.GetAtomicNum() > 1]]
    slots, shifts, angles = [], [np.zeros(2)], [0.]
    for j, (dummy, _) in enumerate(ports):
        tag = core.GetAtomWithIdx(dummy).GetAtomMapNum()
        equivalent = ranks[leaf_tags[by_arm.get(tag, representative)][0]]
        # Direct the incoming chemical bond at the hub's outgoing bond. Pick
        # among equivalent partner poses to keep the complete branches apart.
        target = -rays[j]
        best = None
        for k, (tip, end) in enumerate(leaf_ports):
            if ranks[tip] != equivalent:
                continue
            axis = leaf_rays[k]
            angle = np.arctan2(target[1], target[0]) - np.arctan2(axis[1], axis[0])
            shift = xy[dummy] - _turn(local[end], angle)
            points = _turn(local[heavy], angle) + shift
            distance2 = np.sum((points[:, None] - occupied) ** 2, axis=2)
            score = (round(float(np.maximum(4. - distance2, 0.).sum()), 5),
                     -round(float(np.linalg.norm(points.mean(axis=0))), 5))
            if best is None or score < best[0]:
                best = score, k, shift, angle, points
        _, k, shift, angle, points = best
        slots.append((j, k))
        shifts.append(shift)
        angles.append(angle)
        occupied = np.concatenate((occupied, points))
    kinds = [hub] + [partner] * len(ports)
    joins = [(0, i) for i in range(1, len(kinds))]
    order = recipe['connections'][0]['bond_order']
    mol, origins = join_fragments(components, kinds, shifts, joins, slots, order,
                                  geometry=geometry, placement=(shifts, angles, slots))
    center = _tetraaryl_center(core) if option['geometry'] == 'tetrahedral' else None
    if center is not None:
        # Preserve the established near/far wedge view for tetraaryl junctions.
        wedge = Chem.Mol(mol)
        root = next(i for i, origin in enumerate(origins)
                    if origin['component'] == hub and origin['fragment_atom_index'] == center)
        points, _ = junction_layout(wedge, root)
        for i, point in points.items():
            wedge.GetConformer().SetAtomPosition(i, (float(point[0]), float(point[1]), 0.))
        try:
            check_projection(wedge)
            return wedge, origins
        except ProjectionConflict:
            pass
    try:
        check_projection(mol)
    except ProjectionConflict:
        # Short links to bulky partners can cover one another. Redepict the
        # same assembled graph before resorting to moving its rigid blocks.
        revised = Chem.Mol(mol)
        compute_2d_coords(revised, forceRDKit=True, useRingTemplates=True)
        try:
            check_projection(revised)
            return revised, origins
        except ProjectionConflict:
            relaxed = Chem.Mol(mol)
            try:
                clear_junctions(relaxed)
                return relaxed, origins
            except ProjectionConflict:
                mol.SetProp('junction_projection_note', 'Some branches overlap in this 2D projection.')
    return mol, origins
