"""Draw a finite COF pore from precursor SMILES in a checkout or the portable skill ZIP."""
import argparse
import hashlib
from http.cookiejar import CookieJar
import json
from pathlib import Path
import sys
import tempfile
from urllib.error import HTTPError, URLError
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


def draw_hosted(pair, output, style, size, seed):
    # Exports on the public Studio belong to the requesting browser session.
    client = build_opener(HTTPCookieProcessor(CookieJar()))

    def fetch(path, body=None):
        data = None if body is None else json.dumps(body).encode("utf-8")
        request = Request(PUBLIC_STUDIO + path, data=data, headers={
            "Content-Type": "application/json", "Origin": PUBLIC_STUDIO, "User-Agent": "COFdraw-skill"})
        with client.open(request, timeout=120) as response:
            return response.read()

    fetch("/")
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pair", type=Path, default=EXAMPLE, help="Precursor request JSON (default: COF-5)")
    parser.add_argument("--output", type=Path, required=True, help="New directory for the generated files")
    parser.add_argument("--style", default="ring_fill")
    parser.add_argument("--size", type=int, default=1200, metavar="500..2400")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--hosted", action="store_true", help="Send this precursor request to the public COFdraw Studio")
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
            draw = draw_hosted if args.hosted else draw_locally
            formats = draw(pair, stage, args.style, args.size, args.seed)
            records = []
            for ext in formats:
                path = stage / f"drawing.{ext}"
                data = path.read_bytes()
                records.append(dict(file=path.name, bytes=len(data), sha256=hashlib.sha256(data).hexdigest()))
            write_json(stage / "artifacts.json", records)
            stage.rename(args.output)
        print("Saved " + ", ".join(row["file"] for row in records) + " to " + str(args.output))
    except HTTPError as error:
        parser.exit(1, f"Public Studio returned HTTP {error.code}: {error.read(400).decode('utf-8', 'replace')}\n")
    except ModuleNotFoundError as error:
        parser.exit(1, f"Missing local module {error.name}. Use the portable ZIP with RDKit and NumPy, "
                    "open the supplied COF-5 files, or select --hosted for public inputs.\n")
    except (OSError, ValueError, TypeError, KeyError, RuntimeError, URLError) as error:
        parser.exit(1, f"Drawing could not be completed: {error}\n")


if __name__ == "__main__":
    main()
