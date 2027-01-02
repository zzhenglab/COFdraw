"""Export a named COF with the bundled COFdraw Online renderer."""
import argparse
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent


def normalize(text):
    return re.sub(r"[\s‐‑–−-]", "", text.casefold())


def main():
    started = time.perf_counter()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("name", help="Exact library name, ID or building block label")
    ap.add_argument("--out", required=True, type=Path, help="Fresh output directory")
    ap.add_argument("--style")
    ap.add_argument("--layout", choices=["single","scheme","pair"], default="single")
    ap.add_argument("--pores", type=int)
    opts = ap.parse_args()
    rows = json.loads((HERE / "library.json").read_bytes())
    matches = [r for r in rows if any(normalize(opts.name)==normalize(r.get(k,"")) for k in ("id","name","label"))]
    if len(matches)!=1:
        ap.error("No unique exact match. Run render.py --list and confirm the requested entry.")
    row = matches[0]
    dest = opts.out.resolve()
    dest.mkdir(parents=True,exist_ok=False)
    vector = dest / "drawing.svg"
    cmd = [sys.executable, str(HERE / "render.py"), "--id", row["id"], "--layout", opts.layout, "--out", str(vector)]
    if opts.style:
        cmd.extend(["--style",opts.style])
    if opts.pores is not None:
        cmd.extend(["--pores",str(opts.pores)])
    proc = subprocess.run(cmd,capture_output=True,encoding="utf8",errors="replace")
    if proc.returncode:
        sys.exit(proc.stderr.strip() or "COFdraw could not render this selection.")
    result = json.loads(proc.stdout)
    result["files"] = [vector.name]
    try:
        try:
            import resvg_py
            svg = vector.read_text(encoding="utf8")
            box = re.search(r'viewBox="0 0 ([0-9.]+) ([0-9.]+)"', svg)
            if box:
                for attr, size in zip(("width", "height"), box.groups()):
                    svg = re.sub(attr + r'="[0-9.]+pt"', attr + '="' + size + '"', svg, count=1)
            def png(width):
                return resvg_py.svg_to_bytes(svg_string=svg,width=width)
        except ImportError:
            import cairosvg
            def png(width):
                return cairosvg.svg2png(bytestring=vector.read_bytes(),output_width=width)
        for width,filename in [(900,"preview.png"),(2400,"drawing.png")]:
            (dest / filename).write_bytes(png(width))
            result["files"].append(filename)
    except (ImportError,OSError,ValueError) as exc:
        result["raster_notice"] = "SVG saved. Install resvg-py or CairoSVG for PNG. "+str(exc)
    result["method"] = "COFdraw Online renderer" if shutil.which("node") else "Bundled COFdraw Online SVG"
    result.update(renderer="COFdraw Online", invocation=sys.argv, elapsed_seconds=round(time.perf_counter()-started,3))
    report=json.dumps(result,indent=2,ensure_ascii=True)
    (dest/"review.json").write_text(report,encoding="utf8")
    print(report)


if __name__ == "__main__":
    main()
