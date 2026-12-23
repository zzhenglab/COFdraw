"""Regression checks for composition evidence identity and bonded repeat boundaries."""
import json
from pathlib import Path

from cof_vision.cofdraw_chemistry import design_signature, prepare_template
from cof_vision.cofdraw_repeat import repeated_drawing
from cof_vision.framework_drawing import VERSION


def test_space_snapshot_resolves_every_cell_and_model():
    root = Path(__file__).resolve().parents[1]
    snapshot = json.loads((root/'src/cof_vision/web/chemical-space.json').read_text('utf8'))
    ids = set(map(int, snapshot['blocks']))
    stride = snapshot['stride']
    assert max(ids) < stride
    keys = set()
    for point in snapshot['points']:
        key = point['f'], tuple(point['ids'])
        assert point['f'] in snapshot['families'] and key not in keys
        assert key[1] == tuple(sorted(set(key[1]))) and ids.issuperset(key[1])
        assert point['refs'] and all(doi.startswith('10.') for _,doi in point['refs'])
        keys.add(key)
    for family in snapshot['families'].values():
        pairs = family['eligible']
        assert pairs == sorted(set(pairs))
        for code in pairs:
            a,b = divmod(code,stride)
            assert a in ids and b in ids and a < b
    manifest = json.loads((root/'data/crystal-models/manifest.json').read_text('utf8'))
    models = {m['id']:m['sha256'] for m in manifest['curated_models']+manifest['reported_models']}
    assert {r['id']:r['sha256'] for r in snapshot['properties']} == models


def test_honeycomb_repeat_joins_image_edges_and_keeps_only_external_ports():
    recipe = prepare_template('O=Cc1cc(C=O)cc(C=O)c1','Nc1ccc(N)cc1','imine','A','B',12,'hcb_3_2')
    recipe.update(schema_version=VERSION, recipe_id='repeat-test')
    recipe['design_template_signature'] = design_signature(recipe)
    for n in (2,3):
        svg, summary = repeated_drawing(recipe,n,600)
        assert '<svg' in svg
        assert summary['blocks'] == 5*n*n
        # Three inter-sublattice edges per cell, two cross lattice boundaries.
        assert summary['continuation_sites'] == 6*n-2


def test_publication_lookup_uses_the_exact_precursor_set_and_keeps_distinct_reports(tmp_path):
    from fastapi.testclient import TestClient
    from rdkit import Chem
    from cof_vision.cofdraw_desktop import create_desktop_app

    data = Path(__file__).resolve().parents[1]/'data'
    a = 'O=Cc1ccc(C(c2ccc(C=O)cc2)(c2ccc(C=O)cc2)c2ccc(C=O)cc2)cc1'
    b = 'Nc1ccc(N)cc1'
    with TestClient(create_desktop_app(data, output_root=tmp_path)) as client:
        def match(*smiles):
            response = client.post('/api/drawing/published-precursors', json={'smiles': smiles})
            assert response.status_code == 200
            return response.json()['matches']

        rows = match(a, b)
        assert rows[0]['name'] == 'COF-303' and rows[0]['reviewed']
        assert rows[0]['doi'] == '10.1126/science.aat7679' and rows[0]['net'] == 'dia'
        assert match(b, Chem.MolToSmiles(Chem.MolFromSmiles(a), rootedAtAtom=3)) == rows
        assert len({(r['name'].casefold(), r['doi'].lower()) for r in rows}) == len(rows)
        assert match(a, b, 'C') == []
        assert match(a, 'Nc1c(N)cccc1') != rows
        multiple = match('O=Cc1cc(C=O)cc(C=O)c1', b)
        assert any(r['name']=='COF-LZU1' and r['reviewed'] for r in multiple)
        assert len({r['name'] for r in multiple if not r['reviewed']}) > 1


def test_pyal_and_pyam_reports_require_the_published_four_connected_monomers(tmp_path):
    from fastapi.testclient import TestClient
    from cof_vision.cofdraw_desktop import create_desktop_app

    data = Path(__file__).resolve().parents[1] / 'data'
    pyal = 'O=Cc1ccc(-c2cc(-c3ccc(C=O)cc3)c3ccc4c(-c5ccc(C=O)cc5)cc(-c5ccc(C=O)cc5)c5ccc2c3c54)cc1'
    pyam = pyal.replace('O=Cc1', 'Nc1').replace('C=O', 'N')
    tpbal = 'O=Cc1ccc(-c2cc(-c3ccc(C=O)cc3)c(-c3ccc(C=O)cc3)cc2-c2ccc(C=O)cc2)cc1'
    tpbam = tpbal.replace('O=Cc1', 'Nc1').replace('C=O', 'N')
    tapb = 'Nc1ccc(-c2cc(-c3ccc(N)cc3)cc(-c3ccc(N)cc3)c2)cc1'
    doi = '10.1039/d3ta05173k'
    with TestClient(create_desktop_app(data, output_root=tmp_path)) as client:
        def paper_matches(a, b):
            result = client.post('/api/drawing/published-precursors', json={'smiles': [a, b]})
            assert result.status_code == 200
            return {r['name'] for r in result.json()['matches'] if r['doi'].lower() == doi}

        assert paper_matches(pyal, tpbam) == {'PyAl-TpbAm-COF'}
        assert paper_matches(pyam, tpbal) == {'PyAm-TpbAl-COF'}
        assert paper_matches(pyal, tapb) == set()


def test_binary_partner_evidence_counts_dois_on_exact_compositions():
    from cof_vision.cofdraw_family_screen import binary_report_counts, partner_fingerprint

    paper = {'doi': '10.1000/ALPHA', 'linkage': 'beta_ketoenamine'}
    indexed = {'doi': '10.1000/alpha', 'family': 'beta-ketoenamine'}
    tp = 'O=Cc1c(O)c(C=O)c(O)c(C=O)c1O'
    pa = 'Nc1ccc(N)cc1'
    pair = tuple(sorted((tp, pa)))
    rows = binary_report_counts(
        {pair: [paper], ('C', 'N', 'O'): [paper], ('C', 'C'): [paper]},
        {pair: [indexed, {'doi': '10.1000/beta', 'family': 'imine'}, {'doi': '', 'family': 'imine'}],
         (pa, 'Nc1cccc(N)c1'): [{'doi': '10.1000/gamma', 'family': 'imine'}]})
    assert rows == [{'smiles': pair, 'counts': {'all': 2, 'beta_ketoenamine': 1, 'imine': 1}}]
    bits = partner_fingerprint('OCC')
    assert bits == sorted(set(bits)) == partner_fingerprint('CCO')
    assert bits and bits != partner_fingerprint('c1ccccc1')
