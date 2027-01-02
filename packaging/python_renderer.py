"""Stage the COFdraw Online renderer for isolated Python installation."""
import sys
from pathlib import Path
from zipfile import ZipFile

out = Path(sys.argv[1])
module = out / "cofdraw_cli"
module.mkdir(parents=True, exist_ok=False)
with ZipFile(sys.argv[2]) as bundle:
    (out / "LICENSE").write_bytes(bundle.read("cofdraw-online/LICENSE"))
    for entry in bundle.namelist():
        if entry.startswith("cofdraw-online/scripts/"):
            relative = Path(entry).relative_to("cofdraw-online/scripts")
            if ".." in relative.parts or relative.is_absolute():
                raise ValueError(entry)
            target = module / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(bundle.read(entry))
(module / "__init__.py").write_text('''"""Run COFdraw Online with its bundled data."""
from pathlib import Path
import subprocess
import sys


def main():
    args = sys.argv[1:]
    vector = args[:1] == ["--vector"]
    script = "render.py" if vector or args[:1] == ["--list"] else "figure.py"
    return subprocess.call([sys.executable, "-I", str(Path(__file__).with_name(script)), *(args[1:] if vector else args)])
''', encoding="utf8")
(out / "pyproject.toml").write_text('''[build-system]
requires = ["setuptools>=77"]
build-backend = "setuptools.build_meta"

[project]
name = "cofdraw"
version = "0.10.7"
description = "Draw covalent organic framework figures with the COFdraw Online renderer"
authors = [{name = "Zheng Lab (WashU)"}]
readme = "README.md"
requires-python = ">=3.10"
dependencies = ["resvg-py>=0.5,<1"]
license-files = ["LICENSE"]
keywords = ["COF", "covalent organic frameworks", "chemical drawing", "crystallography", "visualization"]
classifiers = ["Topic :: Scientific/Engineering :: Chemistry", "Topic :: Scientific/Engineering :: Visualization", "Programming Language :: Python :: 3"]

[project.urls]
Homepage = "https://zzhenglab.github.io/COFdraw/"
Repository = "https://github.com/zzhenglab/COFdraw"
Documentation = "https://zzhenglab.github.io/COFdraw/agents/"
Gallery = "https://zzhenglab.github.io/COFdraw/structures/"

[project.scripts]
cofdraw = "cofdraw_cli:main"

[tool.setuptools]
packages = ["cofdraw_cli"]

[tool.setuptools.package-data]
cofdraw_cli = ["*.js", "*.cjs", "*.json", "vectors/*.svg.gz"]
''', encoding="utf8")
(out / "README.md").write_text("""# COFdraw · Draw covalent organic frameworks

Use a COF name or catalog ID to export a preview, a 2400-pixel PNG, a vector SVG and a JSON record from the COFdraw Online library. The package includes 75 examples. Install in a fresh environment separate from the desktop source tree.

```sh
python -m pip install cofdraw
cofdraw --list COF-5
cofdraw COF-5 --style rings --layout scheme --out figures
cofdraw COF-300 --style diagonal --out crystal
```

Choose a new output directory each time. Python can retrieve the bundled SVGs offline and rasterize them. With Node.js 18.3 or later, the same commands run the original JavaScript renderer. Use `cofdraw --vector --help` for custom vector exports. Finite pore drawings show continuation points. Crystal projections show heavy atoms with inferred bonds. Check each source and license before reuse, including noncommercial restrictions.

[Open COFdraw](https://zzhenglab.github.io/COFdraw/) · [Browse structures](https://zzhenglab.github.io/COFdraw/structures/) · [ChatGPT and Claude](https://zzhenglab.github.io/COFdraw/agents/) · [Full desktop app](https://github.com/zzhenglab/COFdraw)

Developed by Zheng Lab (WashU).
""", encoding="utf8")
