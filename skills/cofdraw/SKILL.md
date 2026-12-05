---
name: cofdraw
description: Draw covalent organic frameworks from a name, COFex record, precursor SMILES or recipe. Use for editable ChemDraw CDXML, publication figures, connected pore drawings and inspection of periodic COF models.
---

# Draw with COFdraw

## Start in an online chat

For a generic example or a request for **COF-5**, a browsing chat can return the ready-made [pore PNG](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/drawing.png) or [SVG](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/drawing.svg) directly. Embed the PNG when the client displays remote images, and include an ordinary download link. Describe an existing export as a published example. COFdraw built the finite pore and an unrelaxed AA cell from BDBA and HHTP. [Generated CIF](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/built-aa.cif) · [Generated crystal view](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/built-aa.png)

If the user wants literature-based coordinates, the separate reference is CURATED-COFs model 05001N2. [Reference CIF](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/model.cif) · [Reference crystal view](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/crystal.png) · [Inputs and provenance](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/provenance.json)

For a **new drawing**, download and extract the [portable skill ZIP](https://github.com/zzhenglab/COFdraw/releases/download/agent-skill/cofdraw-skill.zip) if the session can fetch files. If only uploads reach the execution environment, the same link supplies the file to attach. The ZIP contains `cofdraw/SKILL.md`, the engine, its catalog and the COF-5 artifacts. It works without Git or GitHub code search.

From the extracted `cofdraw` directory, run either command with Python 3.11+, RDKit and NumPy.

```sh
python scripts/draw.py --output result
python scripts/draw.py --pair references/tfb-pa.json --style standard --output imine-result
```

The first command rebuilds COF-5 from the supplied precursor SMILES. For a custom pair, edit a copy of the input JSON, select an appropriate linkage and template, and run the second command with that file. Each run writes to a new directory. Return `drawing.svg`, the requested chemical files in `artifacts.json` and `drawing.png` when available. Local PNG export uses resvg-py or CairoSVG. The included COF-5 PNG opens without either dependency.

Add `--periodic` to also request a CIF for that exact design. The local periodic route uses FastAPI and Pydantic 2 in process and works with networking disabled. Read `periodic.json` for the coordinate source, cell checks and modeling assumptions. Some designs match a registered structure and others produce an unrelaxed cell. If a periodic model is unavailable, the helper keeps the 2D files, reports the reason and exits with status 2.

For **public precursor inputs** in a session with outbound HTTPS, only two small files are needed. Fetch the [standalone client](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/scripts/draw.py) and [COF-5 precursor JSON](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/precursors.json), then run `python draw.py --hosted --pair precursors.json --output hosted-result`. Substitute another pair JSON for a different design. This uses Python's standard library and sends the pair to the public COFdraw Studio. It keeps an in-memory session cookie through the export downloads. Attach the downloaded files to the conversation. Other clients receive a 404 for session-specific export URLs. Keep unpublished inputs in the local workflow unless the user chooses the hosted service.

For a requested material outside the published examples, use the matching precursors or a registered source recipe. If a chat can only browse, it can share an existing matching figure or the input needed for a fresh run. A finite pore drawing and a periodic CIF have separate provenance. Attach a CIF only for a corresponding model.

For **editing in ChemDraw**, deliver the molecular drawing as CDXML. For **publication artwork**, deliver the SVG or PNG of the same drawing and extent. COFdraw generates these files headlessly. For the export checks, continuation points and a runnable example, see [Editable drawings for ChemDraw](references/chemdraw.md).

## Use the full engine

In the skill ZIP, `runtime/` is the source tree for the full helper. From the extracted `cofdraw` directory, install its dependencies with `python -m pip install ./runtime` and run `python scripts/cofdraw_client.py --repo runtime --output tppa-result source tppa-pore-v1 --style standard`. The other examples below use paths from a full repository checkout.

Use an existing checkout of [zzhenglab/COFdraw](https://github.com/zzhenglab/COFdraw), or start in an empty working directory and run these commands.

```sh
git clone https://github.com/zzhenglab/COFdraw.git
cd COFdraw
python -m venv .venv
```

Use Python 3.11. Activate with `source .venv/bin/activate` on macOS/Linux or `.\.venv\Scripts\Activate.ps1` in PowerShell. You can also use the environment's Python executable directly for both commands below.

```sh
python -m pip install -e .
python skills/cofdraw/scripts/cofdraw_client.py --repo . --output outputs/tppa source tppa-pore-v1 --style standard
```

Open `outputs/tppa/drawing.svg` to inspect the figure. Use `artifacts.json` to locate the PNG, editable chemical files and provenance bundle. Each invocation takes a fresh output directory. If the user already has the Windows app, use the helper with `--exe "path/to/COFdraw.exe"` in place of `--repo .` and skip the dependency install. Keep the extracted app folder intact. An installed copy of this skill can use its own `scripts/cofdraw_client.py` with an absolute path to either runtime.

## Choose a drawing route

All commands use the same global arguments before the operation. For example, use `python skills/cofdraw/scripts/cofdraw_client.py --repo . --output outputs/catalog library` to save the running engine's IDs in `library.json`.

| User provides | Operation | What to do with the response |
| --- | --- | --- |
| COF name or literature figure | `library`, then `source RECIPE_ID` when a matching recipe exists | Match the precursors, source and DOI where available. Preserve the registered layout. For a named pair without a source recipe, inspect its `describe` plan and use the proposed design. |
| Description or unfamiliar common name | `describe --request description.json` with `{"text":"Draw TpPa"}` | Read the plan, alternatives and unresolved constraints. Use its source ID or prepare request to render. Rules mode works offline. |
| Two precursor SMILES | `design --request pair.json` | Supply the actual monomers, linkage and compatible template. The helper saves the prepared recipe and renders it. See the [runnable precursor file](references/tfb-pa.json). |
| COFex record | `resolve --request record.json` with the full string in the `text` field | Inspect `choices` in `result.json`. Select the construction consistent with the request. An unknown net can yield several choices. |
| Saved or edited recipe | `render --request render.json` | Put the recipe object in the `recipe` field. A saved `drawing.json` contains both the recipe and its audit. |
| More pores in the same drawing | `repeat --request extent.json` | Use an offered extent from the first render's `result.json` → `repeat_options`. Read the actual face count in the repeat summary. |
| Periodic CIF, 3D framework or properties | `science capabilities` | Start from the selected design or the supplied CIF. [Model and calculation workflows](references/science-api.md) |

A COFex choice containing `source_recipe_id` can go straight to `source`. For a choice containing `prepare_request`, save that object as `pair.json` and use `design`. A `crystal_project` choice identifies a periodic model. Use `source cof-300-projection-v1` for the registered COF-300 projection. When the user substitutes a linker, prepare a new design from that pair and select a supported framework view. Use the periodic model route for atomic coordinates or a CIF.

## Custom design and connected pores

From the repository root, this example draws a TFB + Pa imine patch using a chosen honeycomb net.

```sh
python skills/cofdraw/scripts/cofdraw_client.py --repo . --output outputs/imine design --request skills/cofdraw/references/tfb-pa.json
```

For three connected pores in that design, save this as `expand.py` and run `python expand.py` from the same directory. For other inputs, select the mode and repeat count the engine offers for that recipe.

```python
import json
from pathlib import Path

recipe = json.loads(Path("outputs/imine/prepared.json").read_bytes())["recipe"]
request = {"recipe": recipe, "repeats": 3, "extent_mode": "triad", "size": 1200}
Path("extent.json").write_text(json.dumps(request), encoding="utf-8")
```

```sh
python skills/cofdraw/scripts/cofdraw_client.py --repo . --output outputs/three-pores repeat --request extent.json
```

## Deliver the figure

Return the generated SVG or PNG, the requested editable formats listed in `artifacts.json`, and the JSON recording the recipe and audit. Inspect the rendered image when possible. Report geometry warnings, continuation points and any omitted export the caller requested. For a custom pair, describe the net as a design choice. Preserve the recorded DOI and coordinate qualifications for a source drawing. For exchange, use the returned compact COFex and retain the full record when the construction or linkage matters.

For style controls, geometry editing, COFex ambiguity, spatial projections and source reconstruction, use the [drawing decisions](references/drawing-decisions.md) and [local API](references/local-api.md). For information queries, conversation context or an explicitly requested provider-assisted plan, use [agent workflows](references/agent-workflows.md).
