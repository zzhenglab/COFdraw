"""Exercise the two execution paths and the example a browsing agent can share."""
import hashlib
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import importlib.util
import json
from pathlib import Path
import socket
import sys
import threading

import pytest
from rdkit import Chem

from cof_vision.cofdraw_science import import_cif

SKILL = Path(__file__).resolve().parents[1] / "skills" / "cofdraw"
EXAMPLE = SKILL / "assets" / "cof-5"
spec = importlib.util.spec_from_file_location("cofdraw_portable", SKILL / "scripts" / "draw.py")
draw = importlib.util.module_from_spec(spec)
spec.loader.exec_module(draw)


def test_published_cof5_matches_its_inputs_and_the_independent_crystal(tmp_path, monkeypatch):
    provenance = json.loads((EXAMPLE / "provenance.json").read_bytes())
    assert set(provenance["sha256"]) == {f.name for f in EXAMPLE.iterdir() if f.name != "provenance.json"}
    for name, digest in provenance["sha256"].items():
        assert hashlib.sha256((EXAMPLE / name).read_bytes()).hexdigest() == digest
    cif = import_cif((EXAMPLE / "model.cif").read_text(encoding="utf-8"))
    elements = [site["element"] for site in cif["atoms"]]
    assert {el: elements.count(el) for el in set(elements)} == {"B": 12, "C": 108, "H": 48, "O": 24}
    pair = json.loads(draw.EXAMPLE.read_bytes())
    formats = draw.draw_locally(pair, tmp_path, "ring_fill", 600, 42)
    assert {"svg", "png", "mol", "sdf", "json"} <= set(formats)
    for folder in (tmp_path, EXAMPLE):
        mol = Chem.MolFromMolFile(str(folder / "drawing.mol"), sanitize=False, removeHs=False)
        assert (mol.GetNumAtoms(), mol.GetNumBonds(), len(Chem.GetMolFrags(mol))) == (204, 252, 1)
        assert sum(a.GetAtomicNum() == 0 for a in mol.GetAtoms()) == 6
        for atom in mol.GetAtoms():
            if atom.GetSymbol() == "B":
                assert sum(a.GetSymbol() == "O" for a in atom.GetNeighbors()) == 2
        assert (folder / "drawing.png").read_bytes().startswith(b"\x89PNG")
    recipe = json.loads((tmp_path / "drawing.json").read_bytes())["recipe"]
    def network_disabled(*args, **kwargs):
        pytest.fail("The offline crystal builder attempted to use the network.")
    with monkeypatch.context() as sealed:
        sealed.setattr(socket, "getaddrinfo", network_disabled)
        sealed.setattr(socket.socket, "connect", network_disabled)
        sealed.setattr(socket.socket, "bind", network_disabled)
        assert draw.local_periodic(recipe, tmp_path)
    for cell, report_name in ((EXAMPLE / "built-aa.cif", "built-aa.json"), (tmp_path / "periodic.cif", "periodic.json")):
        data = cell.read_bytes()
        report = json.loads((cell.parent / report_name).read_bytes())
        assert hashlib.sha256(data).hexdigest() == report["sha256"]
        generated_atoms = [site["element"] for site in import_cif(data.decode())["atoms"]]
        assert {el: generated_atoms.count(el) for el in set(generated_atoms)} == {"B": 6, "C": 54, "H": 24, "O": 12}
        assert report["coordinate_source"]["kind"] == "cofdraw_periodic_starting_model"
        assert report["coordinate_source"]["spacing_angstrom"] == pytest.approx(3.4)
        checks = report["cell_validation"]
        assert (checks["periodic_rank"], checks["expected_atom_edges_verified"], checks["short_contacts"]) == (2, 114, 0)


def test_finite_only_design_keeps_its_graph_and_explains_missing_cif(tmp_path, monkeypatch):
    pair = json.loads((SKILL / "references" / "tfb-pa.json").read_bytes())
    pair.update(template_id="alternating_hexagon", instances=6)
    request, output = tmp_path / "pair.json", tmp_path / "result"
    draw.write_json(request, pair)
    monkeypatch.setattr(sys, "argv", ["draw.py", "--pair", str(request), "--periodic", "--output", str(output)])
    assert draw.main() == 2
    assert (output / "drawing.png").read_bytes().startswith(b"\x89PNG")
    assert not (output / "periodic.cif").exists()
    report = json.loads((output / "periodic.json").read_bytes())
    assert report["available"] is False and "periodic cell" in report["reason"]
    files = {item["file"] for item in json.loads((output / "artifacts.json").read_bytes())}
    assert "periodic.json" in files and "periodic.cif" not in files


def test_an_incompatible_pair_never_returns_the_saved_example(tmp_path):
    pair = json.loads(draw.EXAMPLE.read_bytes())
    pair["monomer_b"] = "Nc1ccc(N)cc1"
    with pytest.raises(ValueError):
        draw.draw_locally(pair, tmp_path, "ring_fill", 600, 42)
    assert not (tmp_path / "drawing.png").exists()


def test_hosted_downloads_follow_the_session_that_created_the_drawing(monkeypatch, tmp_path):
    identifier = "b" * 32
    downloads = {ext: f"/api/drawing/exports/{identifier}/{ext}" for ext in ("png", "svg", "mol", "json")}

    class SessionStudio(BaseHTTPRequestHandler):
        def reply(self, body, *, cookie=False):
            self.send_response(200)
            if cookie:
                self.send_header("Set-Cookie", "cofdraw_session=example; Path=/; HttpOnly")
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self):
            if self.path == "/":
                self.reply(b"studio", cookie=True)
            elif self.path in downloads.values() and self.headers.get("Cookie") == "cofdraw_session=example":
                self.reply(self.path.rsplit("/", 1)[-1].encode())
            else:
                self.send_error(404)

        def do_POST(self):
            body = json.loads(self.rfile.read(int(self.headers["Content-Length"])))
            if self.headers.get("Cookie") != "cofdraw_session=example":
                self.send_error(403)
            elif self.path.endswith("/prepare") and body["label_a"] == "BDBA":
                self.reply(b'{"recipe":{"recipe_id":"prepared"}}')
            elif self.path.endswith("/render") and body["recipe"]["recipe_id"] == "prepared":
                self.reply(json.dumps(dict(drawing_id=identifier, downloads=downloads)).encode())
            else:
                self.send_error(400)

    with ThreadingHTTPServer(("127.0.0.1", 0), SessionStudio) as server:
        worker = threading.Thread(target=server.serve_forever)
        worker.start()
        try:
            monkeypatch.setattr(draw, "PUBLIC_STUDIO", f"http://127.0.0.1:{server.server_port}")
            assert set(draw.draw_hosted(json.loads(draw.EXAMPLE.read_bytes()), tmp_path, "ring_fill", 600, 42)) == set(downloads)
            assert (tmp_path / "drawing.png").read_bytes() == b"png"
        finally:
            server.shutdown()
            worker.join()
