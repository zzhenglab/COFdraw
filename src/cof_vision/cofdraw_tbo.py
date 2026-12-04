"""Assemble a single tbo net from planar three- and four-connected arylimine precursors."""
from itertools import permutations

import numpy as np
from rdkit import Chem

from .cofdraw_mixed import _block as drawing_block
from .cofdraw_net_graphs import quotient
from .cofdraw_network import inspect_periodic_network
from .cofdraw_periodic_build import _audit_trans_imines, _relaxed_imine_blocks, _wrap_blocks, edge_key
from .cofdraw_science import normalize_structure


def _unit(v):
    norm = np.linalg.norm(v, axis=-1, keepdims=True)
    if not np.all(np.isfinite(norm)) or np.any(norm < 1e-8):
        raise ValueError('The tbo precursor has an undefined attachment direction.')
    return v / norm


def _orient(geometry, directions):
    """Map scaffold arms to incident net edges by the best proper rotation."""
    molecule, handles, xy, _ = geometry
    ipso = [next(atom.GetIdx() for atom in molecule.GetAtomWithIdx(site).GetNeighbors()
                 if atom.GetIdx() != dummy) for dummy, site in handles]
    centered = (xy - xy[ipso].mean(axis=0)) * (1.4 / 1.5)
    xyz = np.column_stack((centered, np.zeros(len(xy))))
    rays = _unit(xyz[ipso])
    trials = []
    for slots in permutations(range(len(handles))):
        source = rays[list(slots)]
        left, _, right = np.linalg.svd(source.T @ directions)
        left[:, -1] *= np.linalg.det(left @ right)
        rotation = left @ right
        error = np.linalg.norm(source @ rotation - directions)
        trials.append((round(error, 7), slots, rotation))
    _, slots, rotation = min(trials, key=lambda item: item[:2])
    return xyz @ rotation, [(handles[s][0], handles[s][1], ipso[s]) for s in slots]


def build_tbo(design, *, include_network=False):
    """Fit all sites and periodic translations and verify the atom-resolved 3D net."""
    components = design['components']
    by_degree = {c['connectivity']: k for k, c in components.items()}
    if design['linkage'] != 'imine' or set(by_degree) != {3, 4}:
        raise ValueError('The tbo atomistic builder requires three- and four-connected arylimine nodes.')
    neighbors, fractional, basis = quotient('tbo')
    kinds = [by_degree[len(row)] for row in neighbors]
    geometry = {k: drawing_block(component) for k, component in components.items()}
    atoms = sum(Chem.AddHs(geometry[k][0]).GetNumAtoms() - len(row) for k, row in zip(kinds, neighbors))
    if atoms > 1200:
        raise ValueError('Automatic tbo cells are limited to 1,200 explicit sites.')
    fractional = np.asarray(fractional)
    local, oriented = [], []
    for i, (kind, row) in enumerate(zip(kinds, neighbors)):
        directions = _unit(np.array([(fractional[j] + t - fractional[i]) @ basis for j, t in row]))
        coordinates, handles = _orient(geometry[kind], directions)
        local.append(coordinates)
        oriented.append(handles)

    # Solve center translations and three lattice vectors together. The shortest
    # trans aryl–CH=N–aryl chord at 120° uses two parallel flanking single bonds.
    turn = np.pi / 3
    axial = 1.47 + 1.42 + 1.29*np.cos(turn)
    normal = 1.29*np.sin(turn)
    chord = np.hypot(axial, normal)
    count = len(neighbors)
    edges, ports, anchors, rows, targets = [], [], [], [], []
    for i, neighbors_i in enumerate(neighbors):
        for direction, (j, shift) in enumerate(neighbors_i):
            if i >= j:
                continue
            reverse = neighbors[j].index((i, tuple(-np.asarray(shift))))
            ends = (oriented[i][direction], oriented[j][reverse])
            edges.append((i, j, shift))
            anchors.append(ends)
            ports.append([geometry[kinds[k]][1].index(end[:2]) for k, end in zip((i, j), ends)])
            row = np.zeros(count + 2)
            if i:
                row[i-1] -= 1
            row[j-1] += 1
            row[-3:] = shift
            rows.append(row)
            axis = _unit((fractional[j] + shift - fractional[i]) @ basis)
            targets.append(local[i][ends[0][2]] - local[j][ends[1][2]] + chord*axis)
    translations, _, rank, _ = np.linalg.lstsq(rows, targets, rcond=None)
    cell = translations[-3:]
    if rank != count + 2 or np.linalg.det(cell) <= 0 or np.linalg.cond(cell) > 5:
        raise ValueError('The tbo translation fit did not give a well-conditioned right-handed cell.')
    centers = np.vstack([np.zeros(3), translations[:-3]])
    for (i, j, shift), ((di, si, ci), (dj, sj, cj)) in zip(edges, anchors):
        offset = centers[j] + shift @ cell - centers[i]
        left, right = local[i][ci], local[j][cj] + offset
        line = right - left
        if abs(np.linalg.norm(line) - chord) > .25:
            raise ValueError('The chosen precursors cannot span the tbo repeat at consistent imine lengths.')
        axis = _unit(line)
        arms = _unit(local[i][si] - left) - _unit(local[j][sj] - local[j][cj])
        normal_vector = arms - (arms @ axis)*axis
        if np.linalg.norm(normal_vector) < 1e-5:
            normal_vector = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
        tangent = (axial*axis + normal*_unit(normal_vector)) / chord
        la, lb = (1.47, 1.42) if components[kinds[i]]['role'] == 'aryl_aldehyde' else (1.42, 1.47)
        first, second = left + la*tangent, right - lb*tangent
        mid = (first + second)/2
        half = .645*_unit(second - first)
        local[i][si], local[i][di] = mid - half, mid + half
        local[j][sj], local[j][dj] = mid + half - offset, mid - half - offset

    blocks = _relaxed_imine_blocks(components, kinds, local)
    lengths, angle_error = _audit_trans_imines(blocks, edges, ports, centers, cell)
    positions = [block['xyz'] + center for block, center in zip(blocks, centers)]
    structure, bonds, charges = _wrap_blocks(blocks, edges, positions, cell, ports, 2)
    structure = normalize_structure(structure)
    network = inspect_periodic_network(structure)
    expected = {edge_key(a, b, t) for a, b, t, _ in bonds}
    observed = {edge_key(e['a'], e['b'], e['translation']) for e in network['edges']}
    if (network['dimensions'] != [3] or network['quotient_component_count'] != 1
            or network['threshold_sensitivity']['classification_changed'] or network['short_contact_count']
            or observed != expected or len(expected) != len(bonds)):
        raise ValueError(f'The tbo model failed its periodic connectivity check '
                         f'({len(observed-expected)} extra bonds, {len(expected-observed)} missing bonds, '
                         f'{network["short_contact_count"]} short contacts, network ranks {network["dimensions"]}).')
    structure['provenance'] = {
        'kind': 'cofdraw_periodic_starting_model', 'template': 'tbo_4_3', 'net': 'tbo',
        'linkage': 'imine', 'network_dimension': 3, 'network_count': 1,
        'precursors': [c['monomer_smiles'] for c in components.values()],
        'preserves_drawing_coordinates': False, 'fragment_geometry': 'junction_constrained_mmff94',
        'geometry_method': 'Reacted precursor fragments fitted to every translated edge of the tbo reference net.',
        'qualification': 'Unrelaxed, single-network tbo design with explicit hydrogens and trans imine junctions.',
    }
    audit = {
        'periodic_bonds': [dict(a=int(a), b=int(b), translation=list(map(int, t)), order=order)
                           for a, b, t, order in bonds], 'formal_charges': charges,
        'periodic_rank': 3, 'network_count': 1, 'expected_atom_edges_verified': len(bonds),
        'short_contacts': 0, 'junction_length_range_angstrom': [float(lengths.min()), float(lengths.max())],
        'maximum_port_direction_error_degrees': angle_error,
        'specified_double_bonds_verified': sum(block['verified_double_bonds'] for block in blocks),
    }
    if include_network:
        return structure, audit, network
    return structure, audit
