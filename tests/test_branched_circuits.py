import numpy as np
import pytest
from rdkit import Chem

from cof_vision.cofdraw_chemistry import design_signature,prepare_template
from cof_vision.cofdraw_net_graphs import graph_preview,net_keys,quotient
from cof_vision.cofdraw_repeat import repeat_options,repeat_patch


T_NODE='O=Cc1ccc(-c2nc3c(-c4ccc(C=O)cc4)ccc(-c4ccc(C=O)cc4)c3[nH]2)cc1'
TRIANGLE='O=Cc1ccc(-c2cc(-c3ccc(C=O)cc3)cc(-c3ccc(C=O)cc3)c2)cc1'
TAPM='Nc1ccc(C(c2ccc(N)cc2)(c2ccc(N)cc2)c2ccc(N)cc2)cc1'


@pytest.mark.parametrize('aldehyde',[TRIANGLE,TRIANGLE.replace('O=Cc1ccc','O=Cc1c(F)cc')])
def test_substituted_circuits(aldehyde):
    r=prepare_template(aldehyde,TAPM,'imine','A','B',6,'branched_4_3')
    r['design_template_signature']=design_signature(r)
    assert r['design_topology'] is None
    choices=repeat_options(r)['extents']
    assert [c['value'] for c in choices]==[1,'junction','junction_partner',2,3]
    assert [c['center_component'] for c in choices[1:3]] == ['B', 'A']
    for choice in choices[1:3]:
        assert_junction(r, choice)
    for count in (2,3):
        mol,_,boundaries,s,_=repeat_patch(r,count)
        assert len(Chem.GetMolFrags(mol))==1
        assert s['atoms']==next(c['atoms'] for c in choices if c['value']==count)
        assert [len(face) for face in s['pore_faces']]==[6,8,6][:count]
        assert s['interblock_bonds']-s['blocks']+1==count
        assert len(boundaries)==sum(s['component_counts'][k]*r['components'][k]['connectivity']
                                    for k in 'AB')-2*s['interblock_bonds']
        xyz=mol.GetConformer().GetPositions()
        lengths=[np.linalg.norm(xyz[b.GetBeginAtomIdx()]-xyz[b.GetEndAtomIdx()]) for b in mol.GetBonds()]
        assert min(lengths)>1.42 and max(lengths)<1.58


def test_t_shaped_tritopic_monomer_can_form_a_local_junction_without_assigning_bor():
    from cof_vision.cofdraw_chemistry import refresh_design_identity
    from cof_vision.cofdraw_spatial import net_preview

    with pytest.raises(ValueError, match='triangular'):
        prepare_template(T_NODE, TAPM, 'imine', 'T-node', 'TAPM', 6, 'branched_4_3')
    recipe = prepare_template(T_NODE, TAPM, 'imine', 'T-node', 'TAPM', 6, 'alternating_hexagon')
    recipe['design_template_signature'] = design_signature(recipe)
    choices = repeat_options(recipe)['extents']
    assert [c['label'] for c in choices] == ['Local ring', 'Tetrahedral junction', 'T-shaped junction']
    assert recipe['design_topology'] is None and 'COFex.unk.' in recipe['design_cofex_notation']
    choice = choices[-1]
    assert_junction(recipe, choice)
    mol, origins, boundaries, summary, _ = repeat_patch(recipe, 1, extent_mode=choice['value'])
    assert len(boundaries) == 9 and summary['interblock_bonds'] == 3
    assert len(Chem.GetMolFrags(mol)) == 1
    xy = mol.GetConformer().GetPositions()[:, :2]
    centers = [xy[[i for i, atom in enumerate(origins) if atom['instance'] == name]].mean(axis=0)
               for name in dict.fromkeys(atom['instance'] for atom in origins if atom['component'] == 'B')]
    junction = xy[[i for i, atom in enumerate(origins) if atom['component'] == 'A']].mean(axis=0)
    directions = [v / np.linalg.norm(v) for v in centers - junction]
    from itertools import combinations
    angles = sorted(np.degrees(np.arccos(np.clip(a @ b, -1, 1))) for a,b in combinations(directions, 2))
    assert angles[0] > 75 and angles[1] < 110 and angles[2] > 155

    # A past version assigned bor on valence alone. Preserve its editable bonds when reopened.
    recipe['selected_template'] = {'id': 'branched_4_3', 'parent_net': 'bor'}
    assert not repeat_options(recipe)['available']
    with pytest.raises(ValueError, match='triangular'):
        net_preview(recipe)
    original = design_signature(recipe)
    refresh_design_identity(recipe)
    assert recipe['selected_template'] is None and 'COFex.unk.' in recipe['design_cofex_notation']
    assert design_signature(recipe) == original


def test_cof303_junction_extent_and_chemical_exports(tmp_path):
    from cof_vision.cofdraw_repeat import write_repeat
    from cof_vision.drawing_api import RepeatDrawing

    tfpm = 'O=Cc1ccc(C(c2ccc(C=O)cc2)(c2ccc(C=O)cc2)c2ccc(C=O)cc2)cc1'
    recipe = prepare_template(tfpm, 'Nc1ccc(N)cc1', 'imine', 'TFPM', 'Pa', 22, 'dia_4_2')
    recipe['design_template_signature'] = design_signature(recipe)
    choices = repeat_options(recipe)['extents']
    assert [c['label'] for c in choices[:2]] == ['Framework projection', 'Tetrahedral junction']
    assert [c['value'] for c in choices[2:]] == ['circuit', 2, 3]

    mol, origins, ports, summary, _ = repeat_patch(recipe, 1, extent_mode='junction')
    assert summary['component_counts'] == {'A': 1, 'B': 4}
    assert mol.GetNumAtoms() == 65 and len(ports) == 4 and summary['pore_count'] == 0
    assert len(Chem.GetMolFrags(mol)) == 1
    joins = [b for b in mol.GetBonds() if origins[b.GetBeginAtomIdx()]['instance']
             != origins[b.GetEndAtomIdx()]['instance']]
    assert len(joins) == 4
    assert all({b.GetBeginAtom().GetSymbol(), b.GetEndAtom().GetSymbol()} == {'C', 'N'}
               and b.GetBondTypeAsDouble() == 2 for b in joins)
    assert sorted(b.GetProp('junctionDepth') for b in mol.GetBonds() if b.HasProp('junctionDepth')) == ['front', 'rear']

    request = RepeatDrawing(recipe=recipe, repeats=1, extent_mode='junction', size=700)
    rendered = write_repeat(recipe, tmp_path, 'cof303-junction', request)
    assert {'svg', 'mol', 'sdf'} <= rendered['downloads'].keys()
    for suffix in ('mol', 'sdf'):
        saved = Chem.MolFromMolFile(str(tmp_path / f'cof303-junction.{suffix}'))
        assert Chem.MolToSmiles(saved) == Chem.MolToSmiles(mol)
        assert np.allclose(saved.GetConformer().GetPositions(), mol.GetConformer().GetPositions(), atol=.0001)
    assert '<svg' in (tmp_path / 'cof303-junction.svg').read_text()


def test_gallery_draws_lifted_edges_and_junctions():
    for code in net_keys():
        g=graph_preview(code)
        assert len(g['edges'])>=len(g['nodes'])
        assert all(0<=i<j<len(g['nodes']) for i,j in g['edges'])
        assert np.isfinite(g['nodes']).all()
    assert sorted(set(map(len,quotient('bor')[0])))==[3,4]


def test_biphenyl_chairs_keep_distinct_junctions_clear(monkeypatch):
    from itertools import combinations
    from cof_vision.cofdraw_dia import build_dia
    from cof_vision.cofdraw_crystal_figures import adjacent_circuits,chemical_drawing,crystal_details
    from cof_vision import cofdraw_reticular_scheme as scheme

    model,audit=build_dia(TAPM,'O=Cc1ccc(-c2ccc(C=O)cc2)cc1')
    edges=audit['periodic_bonds']
    ring=crystal_details(model,edges)['ring']
    def closest(mol,positions,*args):
        junctions=[positions[a.GetIdx()] for a in mol.GetAtoms() if a.GetDegree()==4 and a.GetAtomicNum()==6]
        return min(np.linalg.norm(a-b) for a,b in combinations(junctions,2))
    monkeypatch.setattr(scheme,'vector_art',closest)
    for n in (2,3,4,7):
        chairs=adjacent_circuits(ring,model['cell'],n)
        # Two distinct four-aryl junctions require room for both sets of rings.
        assert chemical_drawing(model,edges,circuit=chairs,scheme=True)>12.


def assert_junction(recipe, choice):
    from cof_vision.cofdraw_spatial import check_projection
    from cof_vision.drawing_api import RepeatDrawing

    req = RepeatDrawing(recipe=recipe, repeats=1, extent_mode=choice['value'])
    mol, origins, boundaries, summary, _ = repeat_patch(recipe, req.repeats, extent_mode=req.extent_mode)
    hub = choice['center_component']
    partner = 'A' if hub == 'B' else 'B'
    degree = recipe['components'][hub]['connectivity']
    assert summary['atoms'] == choice['atoms'] == len(origins)
    assert summary['center_component'] == hub and summary['coordination'] == degree
    assert summary['component_counts'] == {hub: 1, partner: degree}
    assert summary['pore_count'] == 0 and summary['interblock_bonds'] == degree
    assert len(boundaries) == degree * (recipe['components'][partner]['connectivity'] - 1)
    assert all(port['component'] == partner for port in boundaries)
    fragments = {k: Chem.MolFromSmiles(c['fragment_smiles']) for k, c in recipe['components'].items()}
    for atom, origin in zip(mol.GetAtoms(), origins):
        precursor = fragments[origin['component']].GetAtomWithIdx(origin['fragment_atom_index'])
        assert atom.GetSymbol() == precursor.GetSymbol()
    check_projection(mol)


@pytest.mark.parametrize('key,a,b',[
    ('acs_6_2','hfptp_f','bpy55'),('acs_6_6','hfptp_h','hapt'),
    ('stp_6_4','hfptp_h','pytta'),('hea_6_4','hfptp_f','tapm'),
    ('ceq_6_3','hfptp_h','tapt'),('pts_4_4','tfppy','tapm'),
    ('pto_4_3','tfppy','tapb'), ('fjh_4_3','tfppy','tapb'),
    ('nbo_4_2','ta','pytta'),('tbo_4_3','tfppy','tapb'),('dia_4_2','tfpa_adamantane','pa'),
    ('stp_6_4','recovered_tfbp','hapt'),('pts_4_4','tht_cho4','tapm'),('pts_4_4','tfs_cho4','tapp')])
def test_spatial_design_regenerates_with_selected_roles(key,a,b):
    import json
    from pathlib import Path
    rows={m['id']:m['smiles'] for m in json.loads((Path(__file__).resolve().parents[1]/
          'data/framework-drawing/catalog/current.json').read_bytes())['monomer_presets']}
    recipe=prepare_template(rows[a],rows[b],'imine',a,b,6,key)
    recipe['design_template_signature']=design_signature(recipe)
    assert recipe['design_topology'] is None
    options = repeat_options(recipe)
    assert options['available'] and options['extents'][0]['value'] == 1
    choices = [choice for choice in options['extents'] if 'center_component' in choice]
    assert {choice['center_component'] for choice in choices} == {
        k for k, c in recipe['components'].items() if c['connectivity'] >= 3}
    assert len({choice['label'] for choice in choices}) == len(choices)
    for choice in choices:
        assert_junction(recipe, choice)
    mol,orig,ports,summary,_=repeat_patch(recipe,3)
    assert len(Chem.GetMolFrags(mol))==1 and summary['pore_count']==3
    assert len(ports)==sum(recipe['components'][k]['connectivity']*n for k,n in
                           summary['component_counts'].items())-2*summary['interblock_bonds']
    assert len(orig)==mol.GetNumAtoms()
    assert all(k in orig[0] for k in ('component','instance','fragment_atom_index'))
    from cof_vision.cofdraw_science import patch_3d
    graph=patch_3d(recipe)
    assert graph['kind']=='spatial_building_block_net' and 'structure' not in graph
    vertices=graph['viewer']['atoms']
    edges=graph['viewer']['bonds']
    xy=np.array([[v[k] for k in ('x','y','z')] for v in vertices])
    assert np.linalg.matrix_rank(xy-xy.mean(0))==3
    assert {v['label'] for v in vertices}=={a,b}
    assert all(vertices[i]['label']!=vertices[j]['label'] for i,j in edges)
    for role in ('A','B'):
        assert max(sum(i in e for e in edges) for i,v in enumerate(vertices) if v['component']==role)==recipe['components'][role]['connectivity']


def test_opposed_imine_linkers_across_diamond_circuits():
    from collections import defaultdict
    from cof_vision.cofdraw_branched import branch_patch
    recipe = prepare_template('O=Cc1ccc(C=O)cc1', TAPM, 'imine', 'TA', 'TAPM', 12, 'dia_4_2')
    for size, count in ((1, 6), (3, 16)):
        mol, summary = branch_patch(recipe['components'], size, 'dia_4_2')
        owners = summary['atom_origin']
        ends = defaultdict(list)
        for bond in mol.GetBonds():
            a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            if owners[a]['instance'] == owners[b]['instance']:
                continue
            site, neighbor = (a, b) if owners[a]['component'] == 'A' else (b, a)
            ends[owners[site]['instance']].append((site, neighbor))
        assert len(ends) == count
        xy = mol.GetConformer().GetPositions()[:, :2]
        for (a, left), (b, right) in ends.values():
            axis = xy[b] - xy[a]
            normal = np.array([-axis[1], axis[0]]) / np.linalg.norm(axis)
            assert ((xy[left] - xy[a]) @ normal) * ((xy[right] - xy[b]) @ normal) < -.1
