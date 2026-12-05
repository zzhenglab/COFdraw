"""Draw a finite COF pore from precursor SMILES in a checkout or the portable skill ZIP."""
import argparse
import hashlib
from http.cookiejar import CookieJar
import json
from pathlib import Path
import sys
import tempfile
from urllib.error import HTTPError
from urllib.request import build_opener, HTTPCookieProcessor, Request


SKILL = Path(__file__).resolve().parents[1]
PUBLIC_STUDIO = "https://cofdraw-studio.onrender.com"
EXAMPLE = SKILL / "assets" / "cof-5" / "precursors.json"


def write_json(path, value):
    path.write_bytes((json.dumps(value, ensure_ascii=False, indent=2) + "\n").encode("utf-8"))


def draw_locally(pair, output, style, size, seed):
    # A skill ZIP carries the same Python sources as the application checkout.
    for src in (SKILL / "runtime" / "src", SKILL.parent.parent / "src"):
        if (src / "cof_vision" / "framework_drawing.py").is_file():
            sys.path.insert(0, str(src))
            break
    from cof_vision import __version__
    from cof_vision.cofdraw_chemistry import design_signature, prepare_template, refresh_design_identity
    from cof_vision.cofdraw_core import render_styled, export_chemical_formats, rasterize_drawing
    from cof_vision.framework_drawing import VERSION, build_patch
    from rdkit import rdBase

    prepared = prepare_template(**pair)
    recipe = dict(prepared, schema_version=VERSION, recipe_id="drawing", designed_variant=True,
                  ground_truth=False, review_status="user_design", topology=None,
                  topology_basis="explicit_user_chosen_template_not_experimental",
                  layout_refinement="manual" if prepared.get("atom_coordinates") else "bond_angle_pose_v2")
    recipe["design_template_signature"] = design_signature(recipe)
    refresh_design_identity(recipe)
    patch = build_patch(recipe)
    audit = render_styled(recipe, output, size, style, seed, prepared_patch=patch, defer_png=True)
    formats = ["svg", "mol", *export_chemical_formats(output, "drawing", source_mol=patch[0])]
    svg = (output / "drawing.svg").read_text(encoding="utf-8")
    try:
        png = rasterize_drawing(svg, background="white")
    except ModuleNotFoundError as error:
        if error.name != "resvg_py":
            raise
        try:
            import cairosvg
        except (ImportError, OSError):
            png = None
        else:
            png = cairosvg.svg2png(bytestring=svg.encode("utf-8"), background_color="white")
    if png:
        (output / "drawing.png").write_bytes(png)
        formats.append("png")
    else:
        print("SVG is ready. PNG export needs resvg-py or CairoSVG.", file=sys.stderr)
    audit["artifacts"] = {ext: f"drawing.{ext}" for ext in formats}
    audit["chemical_exports"] = json.loads((output / "drawing.chemical-export.json").read_bytes())
    audit["scope"] = "Finite designed pore with continuation sites. The template is a design choice."
    write_json(output / "drawing.json", dict(recipe=recipe, audit=audit,
                                             software={"COFdraw": __version__, "RDKit": rdBase.rdkitVersion}))
    return [*formats, "json"]


def hosted_session():
    # Exports on the public Studio belong to the requesting browser session.
    client = build_opener(HTTPCookieProcessor(CookieJar()))

    def fetch(path, body=None):
        data = None if body is None else json.dumps(body).encode("utf-8")
        request = Request(PUBLIC_STUDIO + path, data=data, headers={
            "Content-Type": "application/json", "Origin": PUBLIC_STUDIO, "User-Agent": "COFdraw-skill"})
        with client.open(request, timeout=120) as response:
            return response.read()

    fetch("/")
    return fetch


def draw_hosted(pair, output, style, size, seed, *, fetch=None):
    fetch = fetch or hosted_session()
    prepared = json.loads(fetch("/api/drawing/prepare", pair))
    result = json.loads(fetch("/api/drawing/render", dict(recipe=prepared["recipe"], style_id=style,
                                                           style_seed=seed, size=size)))
    identifier = result["drawing_id"]
    if len(identifier) != 32 or any(c not in "0123456789abcdef" for c in identifier):
        raise ValueError("The Studio returned an invalid drawing ID.")
    downloads = result["downloads"]
    if not {"svg", "png", "mol", "json"}.issubset(downloads):
        raise ValueError("The Studio returned an incomplete drawing.")
    for ext, path in downloads.items():
        if ext not in {"svg", "png", "mol", "sdf", "cdxml", "json"} or path != f"/api/drawing/exports/{identifier}/{ext}":
            raise ValueError("The Studio returned an unexpected export path.")
        (output / f"drawing.{ext}").write_bytes(fetch(path))
    return list(downloads)


def save_periodic(result, read_cif, output):
    """Use the Studio's model-selection rules and preserve its actual coordinate source."""
    if result.get("available") is False:
        write_json(output / "periodic.json", {"available": False, "reason": result["reason"]})
        return False
    report_id = result["report_id"]
    path = result["downloads"]["cif"]
    if len(report_id) != 32 or any(c not in "0123456789abcdef" for c in report_id) or path != f"/api/drawing/exports/{report_id}/cif":
        raise ValueError("Unexpected periodic CIF export.")
    cif = read_cif(path)
    if not cif.lstrip().startswith(b"data_") or b"_atom_site_fract_x" not in cif:
        raise ValueError("The periodic export did not contain fractional coordinates.")
    (output / "periodic.cif").write_bytes(cif)
    structure = result["structure"]
    write_json(output / "periodic.json", {
        "available": True, "engine_version": result["engine_version"], "scope": result["scope"],
        "coordinate_source": structure["provenance"], "cell_vectors_angstrom": structure["cell"],
        "atom_count": len(structure["atoms"]), "cell_validation": result.get("cell_validation"),
        "warnings": result.get("warnings", []), "sha256": hashlib.sha256(cif).hexdigest(),
    })
    return True


def local_periodic(recipe, output):
    from fastapi import HTTPException
    from cof_vision.drawing_api import PeriodicFromDrawing, create_drawing_router

    data = SKILL / "runtime" / "data"
    if not data.is_dir():
        data = SKILL.parent.parent / "data"
    with tempfile.TemporaryDirectory() as reports:
        # Invoke the actual synchronous Studio handlers. Even loopback sockets can
        # be disabled inside a chat's execution environment.
        router = create_drawing_router(data, output_root=Path(reports))
        handlers = {route.name: route.endpoint for route in router.routes
                    if getattr(route, "name", None) in {"build_periodic", "artifact"}}

        def read_cif(path):
            _, report_id, extension = path.rsplit("/", 2)
            return Path(handlers["artifact"](report_id, extension).path).read_bytes()

        try:
            reply = handlers["build_periodic"](PeriodicFromDrawing(recipe=recipe))
            result = reply if isinstance(reply, dict) else json.loads(reply.body)
            return save_periodic(result, read_cif, output)
        except HTTPException as error:
            raise ValueError(str(error.detail)) from error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pair", type=Path, default=EXAMPLE, help="Precursor request JSON (default: COF-5)")
    parser.add_argument("--output", type=Path, required=True, help="New directory for the generated files")
    parser.add_argument("--style", default="ring_fill")
    parser.add_argument("--size", type=int, default=1200, metavar="500..2400")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--hosted", action="store_true", help="Send this precursor request to the public COFdraw Studio")
    parser.add_argument("--periodic", action="store_true", help="Also export a corresponding periodic CIF and its model assumptions")
    args = parser.parse_args()
    if not 500 <= args.size <= 2400 or not 0 <= args.seed <= 2147483647:
        parser.error("Use a size of 500–2400 and a nonnegative 32-bit seed.")
    if args.output.exists():
        parser.error("Output already exists. Choose a new directory.")
    try:
        pair = json.loads(args.pair.read_text(encoding="utf-8-sig"))
        if not isinstance(pair, dict) or set(pair) - {"monomer_a", "monomer_b", "label_a", "label_b", "linkage", "instances", "template_id"}:
            raise ValueError("Use a precursor pair JSON with the fields in the supplied example.")
        pair = {"label_a": "A", "label_b": "B", "linkage": "imine", "instances": 6, **pair}
        if not all(isinstance(pair.get(key), str) and 0 < len(pair[key]) <= 4000 for key in ("monomer_a", "monomer_b")):
            raise ValueError("Supply both monomer SMILES.")
        if type(pair["instances"]) is not int or pair["instances"] not in (4, 6, 8, 12, 21, 22, 30, 32):
            raise ValueError("Choose a supported template extent.")
        args.output.parent.mkdir(parents=True, exist_ok=True)
        # Only publish complete sets of local files, including after a failed download.
        with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
            stage = Path(tmp) / "figure"
            stage.mkdir()
            session = hosted_session() if args.hosted else None
            formats = (draw_hosted(pair, stage, args.style, args.size, args.seed, fetch=session) if args.hosted
                       else draw_locally(pair, stage, args.style, args.size, args.seed))
            files = [stage / f"drawing.{ext}" for ext in formats]
            cell_ready = True
            if args.periodic:
                recipe = json.loads((stage / "drawing.json").read_bytes())["recipe"]
                try:
                    if args.hosted:
                        result = json.loads(session("/api/drawing/science/build-periodic", {"recipe": recipe}))
                        cell_ready = save_periodic(result, session, stage)
                    else:
                        cell_ready = local_periodic(recipe, stage)
                except (OSError, ImportError, ValueError, KeyError, RuntimeError) as error:
                    cell_ready = False
                    write_json(stage / "periodic.json", {"available": False, "reason": str(error)})
                files.append(stage / "periodic.json")
                if cell_ready:
                    files.append(stage / "periodic.cif")
                else:
                    (stage / "periodic.cif").unlink(missing_ok=True)
                    print("Periodic model unavailable: " + json.loads((stage / "periodic.json").read_bytes())["reason"], file=sys.stderr)
            records = []
            for path in files:
                data = path.read_bytes()
                records.append(dict(file=path.name, bytes=len(data), sha256=hashlib.sha256(data).hexdigest()))
            write_json(stage / "artifacts.json", records)
            stage.rename(args.output)
        print("Saved " + ", ".join(row["file"] for row in records) + " to " + str(args.output))
        return 0 if cell_ready else 2
    except HTTPError as error:
        parser.exit(1, f"Public Studio returned HTTP {error.code}: {error.read(400).decode('utf-8', 'replace')}\n")
    except ModuleNotFoundError as error:
        parser.exit(1, f"Missing local module {error.name}. Use the portable ZIP with RDKit and NumPy, "
                    "open the supplied COF-5 files, or select --hosted for public inputs.\n")
    except (OSError, ValueError, TypeError, KeyError, RuntimeError) as error:
        parser.exit(1, f"Drawing could not be completed: {error}\n")


if __name__ == "__main__":
    sys.exit(main())
