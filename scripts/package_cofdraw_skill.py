"""Package the uploadable COFdraw skill and its runtime from one Git revision."""
import argparse
import io
from pathlib import Path
import subprocess
import tarfile
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


REPO = Path(__file__).resolve().parents[1]
SKILL = "skills/cofdraw/"
RUNTIME_PATHS = ("src/cof_vision", "data", "scripts/launch_cofdraw.py", "pyproject.toml",
                 "README.md", "LICENSE", "docs/third-party-licenses")


def build(target, revision):
    commit = subprocess.check_output(["git", "rev-parse", "--verify", revision + "^{commit}"],
                                     cwd=REPO, text=True).strip()
    # Use tracked blobs so local projects, export history and credentials on disk cannot enter the ZIP.
    data = subprocess.check_output(["git", "archive", "--format=tar", commit, SKILL, *RUNTIME_PATHS], cwd=REPO)
    target.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(fileobj=io.BytesIO(data)) as archive, ZipFile(target, "w") as output:
        def add(name, payload):
            entry = ZipInfo("cofdraw/" + name)
            entry.create_system = 3
            entry.external_attr = 0o100644 << 16
            output.writestr(entry, payload, compress_type=ZIP_DEFLATED, compresslevel=9)
        add("runtime/REVISION", (commit + "\n").encode())
        for item in sorted(archive.getmembers(), key=lambda i: i.name):
            if item.isfile():
                name = item.name.removeprefix(SKILL) if item.name.startswith(SKILL) else "runtime/" + item.name
                add(name, archive.extractfile(item).read())
    print(f"{target} ({target.stat().st_size:,} bytes) from {commit}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--revision", default="HEAD")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.output, args.revision)
