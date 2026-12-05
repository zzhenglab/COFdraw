---
name: cofdraw
description: Draw covalent organic frameworks, retrieve published figures and crystal files, or use precursor SMILES to generate new chemical drawings.
---

# COFdraw for agents

For a drawing request with no material specified, COF-5 is a working example. Return the graphic itself or its direct image link. These files open using ordinary HTTPS and can be shared in a browsing chat.

| COF-5 artifact | Download |
| --- | --- |
| Finite boronate-ester pore drawn from BDBA and HHTP | [PNG](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/drawing.png) · [SVG](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/drawing.svg) · [ChemDraw CDXML](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/drawing.cdxml) |
| Unrelaxed AA crystal built from the same precursors | [Crystal view](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/built-aa.png) · [Generated CIF](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/built-aa.cif) · [Model and bond checks](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/built-aa.json) |
| Periodic crystal model from CURATED-COFs, entry 05001N2 | [Crystal view](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/crystal.png) · [CIF](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/model.cif) · [Provenance](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/provenance.json) |

For a fresh drawing, open the [plain-text skill](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/SKILL.md) directly. With a GitHub contents tool, read `skills/cofdraw/SKILL.md` on `main` by path. The [uploadable skill ZIP](https://github.com/zzhenglab/COFdraw/releases/download/agent-skill/cofdraw-skill.zip) includes the Python engine and examples. Inside the extracted `cofdraw` directory, run `python scripts/draw.py --output result` to construct COF-5. Add `--periodic` to request its crystal file or `--pair references/tfb-pa.json` to draw a different framework. Attach the resulting graphic to the answer.

For other COFs, the [full drawing workflow](skills/cofdraw/SKILL.md) handles source recipes, custom precursors, COFex, connected pores, ChemDraw exports and periodic models. Skill installers can select `zzhenglab/COFdraw`, directory `skills/cofdraw`.
