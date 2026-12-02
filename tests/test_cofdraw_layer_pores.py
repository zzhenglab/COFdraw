from pathlib import Path
import shutil

import numpy as np
import pytest
from fastapi.testclient import TestClient

from cof_vision.cofdraw_desktop import create_desktop_app


@pytest.mark.parametrize('template,registry_count', [('hcb-imine-aa', 1), ('hcb-imine-ab', 2),
                                                      ('hcb-expanded-aa', 1), ('hcb-tfb-tapb-aa', 1)])
def test_model_pores_follow_bonded_rims_and_original_stacking(tmp_path, template, registry_count):
    shutil.copytree(Path(__file__).resolve().parents[1]/'data/crystal-models', tmp_path/'crystal-models')
    with TestClient(create_desktop_app(tmp_path)) as client:
        api = '/api/drawing/science/'
        response = client.post(api+'model', json={'template_id': template})
        assert response.status_code == 200, response.text
        model = response.json()
        assert model['layer_pore_extents'] == list(range(1, 17))
        url = api+'reports/'+model['report_id']+'/pore-view'
        one = client.post(url, json={'count': 1, 'layers': 1}).json()['viewer']
        view = client.post(url, json={'count': 4, 'layers': 3}).json()['viewer']
        assert not view['periodic']
        crystal = model['structure']
        cell = np.array(crystal['cell'])
        atoms = view['atoms']
        for a in atoms:
            coord = (np.asarray(crystal['atoms'][a['source_site']]['fractional']) + a['image']) @ cell
            assert [a['x'], a['y'], a['z']] == pytest.approx(coord)
        layers = [[(a['source_site'], tuple(a['image'])) for a in atoms if a['layer'] == k] for k in range(3)]
        n = len(layers[0])
        assert len(one['atoms']) < n < len(one['atoms'])*4
        assert len(set(layers[0])) == len(layers[1]) == len(layers[2]) == n
        assert layers[registry_count] == [(site, (x, y, z+1)) for site, (x, y, z) in layers[0]]
        if registry_count == 2:
            assert {s for s, _ in layers[0]}.isdisjoint(s for s, _ in layers[1])
            centers = [np.mean([[a['x'], a['y'], a['z']] for a in atoms if a['layer'] == k], axis=0) for k in (0, 1, 2)]
            assert centers[1][2] - centers[0][2] == pytest.approx(cell[2][2]/2)
            assert np.linalg.norm((centers[0] - centers[1])[:2]) > 1
        adjacency = [set() for _ in atoms]
        for i, j in view['bonds']:
            assert atoms[i]['layer'] == atoms[j]['layer']
            adjacency[i].add(j)
            adjacency[j].add(i)
        seen, queue = {0}, [0]
        while queue:
            neighbors = adjacency[queue.pop()] - seen
            seen.update(neighbors)
            queue.extend(neighbors)
        assert len(seen) == n
        previous_sites = set()
        for count in (1, 2, 3, 4, 5):
            result = client.post(url, json={'count': count, 'layers': 1})
            assert result.status_code == 200
            grown = result.json()
            assert grown['count'] == count
            sites = {(a['source_site'], tuple(a['image'])) for a in grown['viewer']['atoms']}
            assert previous_sites < sites
            previous_sites = sites
        assert client.post(url, json={'count': 17, 'layers': 2}).status_code == 422
