# COFdraw for agents

Read the [portable drawing skill](skills/cofdraw/SKILL.md) for a tested path from this repository to an SVG, PNG, editable chemical files and provenance. If your client reads plain text, open the [raw skill instructions](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/SKILL.md). Resolve relative paths in those instructions from the checkout or skill folder as indicated.

A request you can paste into an agent with local execution:

> Use https://github.com/zzhenglab/COFdraw to draw the reviewed TpPa pore. Give me an editable ChemDraw CDXML with its wavy continuation points, a matching SVG, and the recipe and audit JSON.

For ChemDraw requests, the [CDXML workflow](skills/cofdraw/references/chemdraw.md) covers export, verification and how to retain boundary atoms during editing.

The same skill handles custom monomer pairs, COFex, connected pores and periodic models. Hosts that support installing repository skills can select `zzhenglab/COFdraw`, directory `skills/cofdraw`. A one-off drawing can use the checkout directly.
