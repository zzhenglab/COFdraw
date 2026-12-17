import json
from pathlib import Path

import numpy as np
import pytest

from cof_vision.cofdraw_crystal_figures import crystal_details
from cof_vision.cofdraw_network import inspect_periodic_network
from cof_vision.cofdraw_science import import_cif


@pytest.mark.parametrize("filename,has_circuit", [
    ("cof-300.cif",True), ("curated/13040N3.cif",True), ("curated/07011N3.cif",False)])
def test_coordinate_illustrations(filename,has_circuit):
    root=Path(__file__).resolve().parents[1]/"data/crystal-models"
    structure=import_cif((root/filename).read_text())
    original=json.dumps(structure,sort_keys=True)
    details=crystal_details(structure,inspect_periodic_network(structure)["edges"])
    assert len(details["junction"]["atoms"])==25
    assert ("ring" in details)==has_circuit
    if has_circuit:
        assert len(details["overlay"]["guides"])==4
        assert len(details["net"]["bonds"])==16
        ring=details["ring"]
        if filename == 'cof-300.cif':
            from collections import Counter
            from cof_vision.cofdraw_crystal_figures import diamond_cage
            cage = diamond_cage(ring, structure['cell'])
            vertices = {tuple(site) for site in cage['junctions']}
            sites = {(i, *image) for i, image in cage['site_images']}
            degrees = Counter()
            for a, b in cage['links']:
                assert a in vertices and b in vertices
                paths = {tuple((j, x+a[1], y+a[2], z+a[3])): path
                         for (j,x,y,z), path in ring['junction_arms'][str(a[0])]}
                assert b in paths and all((j,x+a[1],y+a[2],z+a[3]) in sites for j,x,y,z in paths[b])
                degrees.update((a,b))
            assert len(vertices) == 10 and len(cage['links']) == 12
            assert Counter(degrees.values()) == {2: 6, 3: 4}
            assert np.dot(cage['direction'], cage['horizontal']) == pytest.approx(0, abs=1e-8)
            from cof_vision.cofdraw_crystal_figures import crystal_cage_view
            groups = [cage['site_images'], *cage['face_extensions']]
            assert len(groups) == 5
            report = {'structure': structure, 'crystal_details': {'cage_site_groups': groups},
                      'display_edges': inspect_periodic_network(structure)['edges']}
            previous = set()
            for count in range(1, 6):
                viewer = crystal_cage_view(report, count)['viewer']
                display = viewer['atoms']
                ordered = [(a['source_site'], *a['image']) for a in display]
                assert len(set(ordered)) == len(ordered) and previous < set(ordered)
                xyz = ([structure['atoms'][i]['fractional'] for i, *image in ordered]
                       + np.array([image for i, *image in ordered])) @ structure['cell']
                assert np.allclose([[a[k] for k in 'xyz'] for a in display], xyz)
                # Every image shown is joined into the same molecular fragment.
                graph = [set() for _ in display]
                for a, b in viewer['bonds']:
                    graph[a].add(b)
                    graph[b].add(a)
                seen, todo = {0}, [0]
                while todo:
                    new = graph[todo.pop()] - seen
                    seen.update(new)
                    todo.extend(new)
                assert len(seen) == len(display)
                previous = set(ordered)
        xyz=np.array([[a[k] for k in ("x","y","z")] for a in ring["atoms"]])
        for a,b in ring["bonds"]:
            assert 1 < np.linalg.norm(xyz[a]-xyz[b]) < 1.9
        assert np.linalg.norm(ring["direction"])==pytest.approx(1)
    else:
        from cof_vision.cofdraw_crystal_circuits import reference_framework
        edges=inspect_periodic_network(structure)["edges"]
        patches,topology=reference_framework(structure,edges)
        assert list(patches)==[1,2,3,4]
        assert len(topology['site_ids'])==len(topology['points'])==len(topology['site_shifts'])
        assert any(any(shift) for _,_,*shift in topology['edges'])
        sites=set()
        for n,patch in patches.items():
            expanded={(i,tuple(image)) for i,image in patch["site_images"]}
            assert sites < expanded and len(expanded)==len(patch["site_images"])
            assert patch["circuits"]==n and np.linalg.norm(patch["direction"])==pytest.approx(1)
            sites=expanded
    assert json.dumps(structure,sort_keys=True)==original


@pytest.mark.parametrize("code,windows", [
    ("16250N3",[4]), ("07013N3",[6,8]), ("07012N3",[8,8]), ("21271N3",[4])])
def test_reference_projection_traces_one_connected_molecular_segment(code, windows):
    from cof_vision.cofdraw_crystal_circuits import reference_segments
    from cof_vision.cofdraw_crystal_figures import circuit_viewer

    root = Path(__file__).resolve().parents[1] / "data/crystal-models/curated"
    structure = import_cif((root/(code+".cif")).read_text())
    edges = inspect_periodic_network(structure)["edges"]
    patches, _, segment = reference_segments(structure, edges, template_id="curated-"+code)
    assert segment["window_sizes"] == windows
    sites = {(i,*shift) for i, shift in segment["site_images"]}
    assert len(sites) == len(segment["site_images"]) and any(any(v[1:]) for v in sites)
    assert {(i,*shift) for i,shift in patches[len(windows)]["site_images"]} <= sites

    viewer = circuit_viewer(structure, edges, segment["site_images"])
    graph = [set() for _ in viewer["atoms"]]
    for a,b in viewer["bonds"]:
        graph[a].add(b)
        graph[b].add(a)
    reached = {0}
    frontier = {0}
    while frontier:
        frontier = {n for site in frontier for n in graph[site]} - reached
        reached.update(frontier)
    assert len(reached) == len(graph)

    if code == "21271N3":
        # Independent check on the traced strand in the original cell. It
        # crosses the ring plane inside the four-sided aperture in projection.
        ring = np.asarray(segment["window_xyz"])
        strand = np.asarray(segment["thread_xyz"])
        normal = np.linalg.svd(ring-ring.mean(axis=0), full_matrices=False)[2][-1]
        height = (strand-ring.mean(axis=0)) @ normal
        assert height[0]*height[-1] < 0
        crossings = np.flatnonzero(height[:-1]*height[1:]<0)
        assert len(crossings)==1
        i = crossings[0]
        hit = strand[i] + (strand[i+1]-strand[i])*height[i]/(height[i]-height[i+1])
        sides = np.cross(np.roll(ring,-1,axis=0)-ring, hit-ring) @ normal
        assert np.all(sides>0) or np.all(sides<0)


def test_linker_derivative_keeps_periodic_graph_and_has_distinct_identity():
    from collections import Counter
    from cof_vision.cofdraw_crystal_linkers import fluorinated_model
    root=Path(__file__).resolve().parents[1]/"data/crystal-models"
    parent=import_cif((root/"cof-300.cif").read_text())
    parent["provenance"].update(model_name="COF-300",doi="10.1021/ja8096256")
    original=json.dumps(parent,sort_keys=True)
    design=fluorinated_model(parent,"cof-300-c5")
    provenance=design["provenance"]
    assert provenance["kind"]=="linker_design" and "doi" not in provenance
    assert inspect_periodic_network(design)["dimensions"]==[3]
    assert design["cell"]==parent["cell"] and json.dumps(parent,sort_keys=True)==original
    before=Counter(a["element"] for a in parent["atoms"])
    after=Counter(a["element"] for a in design["atoms"])
    count=len(provenance["substituted_atom_indices"])
    assert count==after["F"]-before["F"]==before["H"]-after["H"] and count>0


def test_generated_circuit_preserves_linker_substitution_and_block_views():
    from xml.etree import ElementTree as ET
    from cof_vision.cofdraw_dia import build_dia
    from cof_vision.cofdraw_crystal_figures import adjacent_circuits, chemical_drawing
    tetraamine="Nc1ccc(C(c2ccc(N)cc2)(c2ccc(N)cc2)c2ccc(N)cc2)cc1"
    model,audit=build_dia(tetraamine,"O=Cc1cc(F)c(C=O)cc1")
    edges=audit["periodic_bonds"]
    details=crystal_details(model,edges)
    ring=details["ring"]
    assert len(ring["backbone"])==len(ring["linkers"])==len(details["cage_overlay"]["guides"])==6
    svg=ET.fromstring(chemical_drawing(model,edges,circuit=ring,scheme=True))
    ns={"s":"http://www.w3.org/2000/svg"}
    labels=[t.text for t in svg.findall(".//s:text",ns)]
    assert labels.count("F")==6 and labels.count("N")==12
    assert svg.findall(".//s:polyline",ns)
    assert all(a["component"]=="A" for a in details["blockA"]["atoms"])
    assert any(a["element"]=="F" for a in details["blockB"]["atoms"])
    assert len(details["blocknet"]["bonds"])==len(details["block_overlay"]["spatial_guides"])>4
    topology=details["periodic_topology"]
    assert set(topology["site_ids"])==set(audit["junction_sites"])
    assert len(topology["edges"])==2*len(topology["site_ids"])
    assert any(any(edge[2:]) for edge in topology["edges"])
    joined=adjacent_circuits(ring,model["cell"])
    site_images={(i,tuple(image)) for i,image in joined["site_images"]}
    assert len(joined["site_images"])==len(site_images)
    assert {(i,tuple(image)) for i,image in ring["site_images"]}<site_images
    assert len(site_images)<3*len(ring["site_images"])
    depths=[float(el.attrib["data-depth"]) for el in svg.iter() if "data-depth" in el.attrib]
    assert min(depths)<.1 and max(depths)>.9
    prior=set()
    for n in (1,2,3,4,7):
        patch=adjacent_circuits(ring,model["cell"],n)
        sites={(i,tuple(image)) for i,image in patch["site_images"]}
        assert prior<sites
        prior=sites
        if n==1:continue
        assert len(patch["rings"])==n
        if n==2:
            import numpy as np
            normals=[]
            for face in patch["rings"]:
                xyz=np.array([(np.array(model["atoms"][i]["fractional"])+t)@model["cell"] for i,*t in face["backbone"]])
                normals.append(np.linalg.svd(xyz-xyz.mean(0))[2][-1])
            assert abs(normals[0]@normals[1])<.9
        loops=[{tuple(sorted((a,b))) for a,b in zip(r["backbone"],r["backbone"][1:]+r["backbone"][:1])} for r in patch["rings"]]
        assert all(any(bonds & earlier for earlier in loops[:i]) for i,bonds in enumerate(loops) if i)
        figure=ET.fromstring(chemical_drawing(model,edges,circuit=patch,scheme=True))
        if n==2:
            sizes=[]
            for polygon in figure.findall(".//s:polygon",ns):
                coords=np.array([p.split(",") for p in polygon.get("points").split()],dtype=float)
                if len(coords)==6:sizes.append(np.linalg.norm(coords-np.roll(coords,1,axis=0),axis=1).mean())
            assert len(sizes)>12 and max(sizes)/min(sizes)<1.25
        assert all(a.get('data-block') in ('','A','B') for a in figure.iter() if 'data-depth' in a.attrib)
        expected_f=sum(model["atoms"][i]["element"]=="F" for i,_ in sites)
        assert sum(t.text=="F" for t in figure.findall(".//s:text",ns))==expected_f


@pytest.mark.parametrize("net,atoms", [("4h",584),("6h",876)])
def test_tetrahedral_polytype_build_and_exchange(net,atoms):
    from cof_vision.cofdraw_dia import build_dia
    from cof_vision.cofdraw_cofex import parse_record
    amine="Nc1ccc(C(c2ccc(N)cc2)(c2ccc(N)cc2)c2ccc(N)cc2)cc1"
    model,audit=build_dia(amine,"O=Cc1ccc(C=O)cc1",topology=net)
    assert len(model["atoms"])==atoms
    assert audit["missing_bonds"]==audit["extra_bonds"]==0
    assert audit["junction_coordination_sequence"][:2]==[4,12]
    record=model["provenance"]["drawing_cofex"]
    assert record["compact"].endswith("COFex.unk.cat0")
    parsed=parse_record(record["text"],[])
    assert parsed[0]["crystal_project"]["topology"]==net


@pytest.mark.parametrize("example",["COF-105","TA","DMTA"])
def test_distinct_tetraaryl_arms_and_nonbonded_clearance(example,monkeypatch):
    from itertools import combinations
    from cof_vision import cofdraw_reticular_scheme as drawing
    from cof_vision.cofdraw_crystal_circuits import reference_framework
    from cof_vision.cofdraw_crystal_figures import adjacent_circuits, chemical_drawing, junction_patch
    from cof_vision.cofdraw_dia import build_dia
    from cof_vision.cofdraw_junction_layout import _remote_atoms

    boronate=example=="COF-105"
    if boronate:
        cif=Path(__file__).resolve().parents[1]/"data/crystal-models/curated/07012N3.cif"
        model=import_cif(cif.read_text())
        model["provenance"]["drawing_cofex"]={"linkage":"boronate_ester"}
        edges=inspect_periodic_network(model)["edges"]
        patches=[junction_patch(model,edges),reference_framework(model,edges)[0][2]]
    else:
        amine="Nc1ccc(C(c2ccc(N)cc2)(c2ccc(N)cc2)c2ccc(N)cc2)cc1"
        linker={"TA":"O=Cc1ccc(C=O)cc1","DMTA":"COc1cc(C=O)c(OC)cc1C=O"}[example]
        model,audit=build_dia(amine,linker)
        edges=audit["periodic_bonds"]
        ring=crystal_details(model,edges)["ring"]
        patches=[adjacent_circuits(ring,model["cell"],2)]
    monkeypatch.setattr(drawing,"vector_art",lambda *args:args)
    for patch in patches:
        mol,pos,depth,blocks=chemical_drawing(model,edges,circuit=patch,scheme=True)
        points=np.array([pos[i] for i in range(mol.GetNumAtoms())])
        centers=[a for a in mol.GetAtoms() if a.GetAtomicNum() in (6,14) and a.GetDegree()==4]
        assert centers
        for center in centers:
            near=center.GetNeighbors()
            assert all(a.GetAtomicNum()==6 and any(b.HasProp("drawingRing") for b in a.GetBonds()) for a in near)
            rays=points[[a.GetIdx() for a in near]]-points[center.GetIdx()]
            rays/=np.linalg.norm(rays,axis=1)[:,None]
            assert min(np.degrees(np.arccos(np.clip(p@q,-1,1))) for p,q in combinations(rays,2))>77
        if boronate:
            assert all(blocks[a.GetIdx()]=="A" for a in mol.GetAtoms() if a.GetSymbol() in ("B","Si"))
            assert all(blocks[a.GetIdx()]=="B" for a in mol.GetAtoms() if a.GetSymbol()=="O")
        if len(centers)>1:
            pairs=_remote_atoms(mol)
            remote=np.linalg.norm(points[pairs[:,0]]-points[pairs[:,1]],axis=1)
            assert remote.min()>1.65


def test_bond_crossing_opens_only_the_rear_stroke():
    from rdkit import Chem
    from cof_vision.cofdraw_junction_layout import crossing_gaps
    mol=Chem.MolFromSmiles("CC.CC")
    xy=np.array([[0.,0.],[20.,20.],[0.,20.],[20.,0.]])
    depth=np.array([0.,0.,1.,1.])
    assert set(crossing_gaps(mol,xy,depth))=={0}
    assert set(crossing_gaps(mol,xy,-depth))=={1}
