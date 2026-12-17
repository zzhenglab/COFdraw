import copy
import json

import pytest
from rdkit import Chem
from fastapi.testclient import TestClient

from cof_vision.cofdraw_core import normalize_monomer, STYLES, PRESETS
from cof_vision.cofdraw_desktop import create_desktop_app as create_app


@pytest.mark.parametrize("smiles", ["COc1cc(C=O)c(OC)cc1C=O", "N[C@@H](C)C(=O)O", "F/C=C/F", "Nc1ccc(N)cc1S(=O)(=O)O"])
def test_editor_graph_roundtrip_preserves_structure_and_stereo(smiles):
    imported = normalize_monomer(smiles=smiles)
    graph = copy.deepcopy(imported["graph"])
    for atom in graph["atoms"]:
        atom["x"] += 2.5
        atom["y"] -= 1
    edited = normalize_monomer(graph=graph)
    assert edited["smiles"] == imported["smiles"]
    assert normalize_monomer(molblock=edited["molblock"])["smiles"] == imported["smiles"]


def test_editor_rejects_invalid_valence_and_unconnected_graph():
    with pytest.raises(ValueError):
        normalize_monomer(smiles="CC.CC")
    value = normalize_monomer(smiles="CO")["graph"]
    value["bonds"][0]["order"] = 3
    with pytest.raises(ValueError):
        normalize_monomer(graph=value)


def test_scheme_precursor_bond_metric_matches_drawn_phenyl_rings(tmp_path):
    import math
    import re
    from xml.etree import ElementTree

    with TestClient(create_app(tmp_path)) as client:
        url = "/api/drawing/precursor-depiction"
        widths, lengths = [], []
        for smiles in ("c1ccccc1", "c1ccc(-c2ccc(-c3ccccc3)cc2)cc1"):
            response = client.post(url, json={"smiles": smiles})
            assert response.status_code == 200
            drawing = response.json()
            svg = ElementTree.fromstring(drawing["svg"])
            assert list(map(float, svg.get("viewBox").split())) == [0, 0, drawing["width"], drawing["height"]]
            # The outer stroke of this ring bond runs between two unlabeled carbon centers.
            bond = svg.find("{*}path[@class='bond-0 atom-0 atom-1']")
            xy = list(map(float, re.findall(r"-?\d+(?:\.\d+)?", bond.get("d"))))
            assert math.dist(xy[:2], xy[2:]) == pytest.approx(drawing["bond_length"], abs=0.15)
            widths.append(drawing["width"])
            lengths.append(drawing["bond_length"])
        assert widths[1] > 2 * widths[0]
        assert lengths[1] == pytest.approx(lengths[0], rel=0.07)
        ion = client.post(url, json={"smiles": "[Na+]"}).json()
        assert min(ion["width"], ion["height"], ion["bond_length"]) > 0
        for smiles in ("", "C.C", "C" * 401):
            assert client.post(url, json={"smiles": smiles}).status_code == 422


def test_scheme_precursor_uses_legible_atom_labels_and_fine_bonds():
    import re
    from xml.etree import ElementTree

    from cof_vision.cofdraw_core import precursor_depiction

    drawing = precursor_depiction("Nc1ccc(C=O)cc1")
    svg = ElementTree.fromstring(drawing["svg"])
    unit = drawing["bond_length"]
    bond = svg.find("{*}path[@class='bond-1 atom-1 atom-2']")
    stroke = re.search(r"stroke-width:([\d.]+)px", bond.get("style"))
    assert 0.035 < float(stroke[1]) / unit < 0.06

    # Compare the visible NH₂ and O letter heights with one drawn bond.
    for index in (0, 6):
        heights = []
        for glyph in svg.findall(f"{{*}}path[@class='atom-{index}']"):
            ys = [float(n) for n in re.findall(r"-?[\d.]+", glyph.get("d"))[1::2]]
            heights.append(max(ys) - min(ys))
        assert 0.34 < max(heights) / unit < 0.45


def test_scheme_precursor_keeps_crowded_phthalocyanine_nitrogens_separate():
    import re
    from xml.etree import ElementTree

    from cof_vision.cofdraw_core import precursor_depiction

    # The OH8PcCo core places two nonbonded nitrogens very close in the projection.
    smiles = ("Oc1cc2c(cc1O)-c1nc3c4cc(O)c(O)cc4c4nc5[n]6->[Co+2]7"
              "(<-[n]1c-2nc1c2cc(O)c(O)cc2c(nc6-c2cc(O)c(O)cc2-5)[n-]->71)<-[n-]34")
    drawing = precursor_depiction(smiles)
    svg = ElementTree.fromstring(drawing["svg"])
    bounds = []
    for i in (24, 47):
        glyphs = svg.findall(f"{{*}}path[@class='atom-{i}']")
        coords = [float(n) for glyph in glyphs for n in re.findall(r"-?[\d.]+", glyph.get("d"))]
        bounds.append([(min(axis), max(axis)) for axis in (coords[::2], coords[1::2])])
    # The gap may run horizontally or vertically depending on the depiction orientation.
    gap = max(max(a[0] - b[1], b[0] - a[1]) for a, b in zip(*bounds))
    assert gap > .01 * drawing["bond_length"]
    bond = svg.find("{*}path[@class='bond-2 atom-2 atom-3']")
    stroke = float(re.search(r"stroke-width:([\d.]+)px", bond.get("style"))[1])
    assert .035 < stroke / drawing["bond_length"] < .06


def test_editor_clean_and_mol_preserve_donor_direction_and_metal_charge():
    graph = {
        "atoms": [{"element": "N", "x": 0, "y": 0}, {"element": "Zn", "x": 5, "y": 1, "charge": 2}],
        "bonds": [{"a": 0, "b": 1, "order": 1, "kind": "dative"}],
    }
    clean = normalize_monomer(graph=graph, clean_layout=True)
    assert clean["smiles"] == "[NH3]->[Zn+2]"
    assert clean["graph"]["bonds"][0]["kind"] == "dative"
    assert clean["graph"]["atoms"][1]["charge"] == 2
    assert normalize_monomer(graph=clean["graph"])["smiles"] == clean["smiles"]
    assert normalize_monomer(molblock=clean["molblock"])["smiles"] == clean["smiles"]


def test_every_style_exports_same_chemical_graph_and_random_is_reproducible(tmp_path):
    with TestClient(create_app(tmp_path)) as client:
        # Sulfonated Tp/Pa exercises condensed labels without repeating the
        # expensive symmetric methoxy macrocycle for every presentation style.
        pre = {k: v for k, v in PRESETS[3].items() if k not in ("id", "label")}
        recipe = client.post("/api/drawing/prepare", json=pre).json()["recipe"]
        identities, images = set(), set()
        for style in STYLES:
            result = client.post("/api/drawing/render", json={"recipe": recipe, "size": 600, "style_id": style["id"]})
            assert result.status_code == 200, result.text
            result = result.json()
            assert result["audit"]["cofex_string"] is None
            # A finite port-cut macrocycle is not a molecule-wide aromaticity target.
            mol = Chem.MolFromMolBlock(client.get(result["downloads"]["mol"]).text, sanitize=False, removeHs=False)
            mol.UpdatePropertyCache(strict=True)
            atoms = tuple((a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsotope(), int(a.GetChiralTag())) for a in mol.GetAtoms())
            bonds = tuple((b.GetBeginAtomIdx(), b.GetEndAtomIdx(), str(b.GetBondType()), int(b.GetStereo())) for b in mol.GetBonds())
            identities.add((atoms, bonds))
            images.add(client.get(result["downloads"]["svg"]).text)
            assert client.get(result["downloads"]["png"]).content.startswith(b"\x89PNG")
            if style["id"] == "compact_labels":
                groups = result["audit"]["drawing_style"]["rules"]["collapsed_groups"]
                assert {g["label"] for g in groups} == {"SO3H", "HO3S"}
                assert all(g["attachment_atom"] == "S" for g in groups)
                assert all(g["label"].endswith("S") if g["attachment_side"] == "right" else g["label"].startswith("S") for g in groups)
        assert len(identities) == 1
        assert len(images) == len(STYLES)
        choices = [client.post("/api/drawing/render", json={"recipe": recipe, "size": 500, "style_id": "random", "style_seed": 42}).json()["audit"]["drawing_style"] for _ in range(2)]
        assert choices[0] == choices[1]


def test_catalog_identity_requires_current_recipe_and_exact_named_precursor_set(tmp_path):
    import hashlib
    with TestClient(create_app(tmp_path)) as client:
        pre = {k: v for k, v in PRESETS[0].items() if k not in ("id", "label")}
        recipe = client.post("/api/drawing/prepare", json=pre).json()["recipe"]
        recipe.update(recipe_id="source", cofex_id="COFEXM-TEST")
        directory = tmp_path / "framework-drawing"; directory.mkdir()
        p = directory / "source.json"; p.write_text(json.dumps(recipe))
        digest = hashlib.sha256(p.read_bytes()).hexdigest()
        (directory / "registry.json").write_text(json.dumps({"recipes": [{"recipe_id": "source", "cofex_id": "COFEXM-TEST", "path": "source.json", "sha256": digest}]}))
        notation = pre["monomer_a"] + "." + pre["monomer_b"] + " COFex.unk.cat0;Example"
        metadata = {"cofex_id": "COFEXM-TEST", "source_recipe_sha256": digest, "cofex_notation": notation, "monomers": [{"smiles": pre["monomer_a"]}, {"smiles": pre["monomer_b"]}]}
        catalog = directory / "catalog-v2" / "catalog.json"; catalog.parent.mkdir()
        catalog.write_text(json.dumps({"source_metadata": {"source": metadata}}))
        result = client.post("/api/drawing/render", json={"source_recipe_id": "source", "size": 500}).json()
        assert result["audit"]["cofex_string"] == notation
        recipe.update(cofex_string=notation, cofex_notation=notation)
        edited = client.post("/api/drawing/render", json={"recipe": recipe, "size": 500}).json()
        assert edited["audit"]["cofex_string"] is None
        metadata["monomers"][0]["smiles"] = "CO"
        catalog.write_text(json.dumps({"source_metadata": {"source": metadata}}))
        assert client.get("/api/drawing/sources/source").status_code == 422
def test_editor_preserves_radical_electrons_across_graph_round_trip():
    from cof_vision.cofdraw_core import normalize_monomer
    radical = normalize_monomer(smiles="[O]c1ccccc1")
    assert radical["graph"]["atoms"][0]["radical_electrons"] == 1
    assert normalize_monomer(graph=radical["graph"])["smiles"] == radical["smiles"]
