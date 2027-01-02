<p align="center"><img src="docs/assets/cofdraw-logo.png" alt="" width="72"></p>

# COFdraw · Draw publication-quality covalent organic framework figures

**[Launch COFdraw Online](https://zzhenglab.github.io/COFdraw/)** · [Browse 75 structures](https://zzhenglab.github.io/COFdraw/structures/) · [Agent skill ZIP](https://zzhenglab.github.io/COFdraw/cofdraw-online.zip)

Developed by **Zheng Lab (WashU)**. Choose a COF by name, compare pore drawings and crystal projections, and export SVG or PNG figures. No installation is needed for the online editor.

Draw covalent organic frameworks from their building blocks, explore periodic crystal models, and compare simulated properties. The desktop app opens in a 2D chemical drawing workspace. You can start with monomers, a COF name, a COFex record, or a description. The drawing engine and catalog run locally.

**[Download for Windows](https://github.com/zzhenglab/COFdraw/releases/download/v0.10.7-faststart.1/COFdraw-Windows.zip)** · **[Download for Mac (beta)](https://github.com/zzhenglab/COFdraw/releases/tag/v0.10.7-mac-beta.25)** · **[Download the screening dataset](https://github.com/zzhenglab/COFdraw/releases/tag/screening-2026-11-30-final)**

**409 monomers · 38 topology entries · 24,760 hypothetical periodic CIFs.** For a paper, pin the software version and dataset snapshot under [Citing COFdraw](#citing-cofdraw).

## Draw with ChatGPT or Claude

1. [Download the COFdraw Online skill ZIP](https://zzhenglab.github.io/COFdraw/cofdraw-online.zip). Keep it zipped.
2. In [ChatGPT Skills](https://chatgpt.com/skills), choose **Add → Upload from your computer**. Select the ZIP and check **Installed**. [ChatGPT installation guide](https://help.openai.com/en/articles/20001066-skills-in-chatgpt).
3. Start a new chat and ask “Draw COF-5 with filled rings and its two precursors. Show a preview and return the SVG and PNG.”

In [Claude](https://claude.ai/plugins), enable code execution and file creation. Open **Plugins → Add → Upload plugin** and select the same ZIP. If your sidebar shows **Customize**, use **Skills → + → Create skill → Upload a skill**. [Claude installation guide](https://support.claude.com/en/articles/12512180-use-skills-in-claude).

The [online skill](https://zzhenglab.github.io/COFdraw/SKILL.md) includes 75 examples. Python can retrieve bundled SVGs offline. Custom views require Node.js 18.3 or later. PNG export uses resvg-py or CairoSVG. [Open COF-5](https://zzhenglab.github.io/COFdraw/structures/cof-5.html) or [view the COF-300 crystal projection](https://zzhenglab.github.io/COFdraw/structures/cof-300.html). A chat without code execution can use the [direct SVG library](https://zzhenglab.github.io/COFdraw/agents/).

For custom chemistry, precursor SMILES, CDXML or periodic model building, use the separate [full chemistry skill](https://github.com/zzhenglab/COFdraw/releases/download/agent-skill/cofdraw-skill.zip). For metal–organic frameworks, use [MOFdraw](https://zzhenglab.github.io/MOFdraw/).

## Python installation

Install [COFdraw from PyPI](https://pypi.org/project/cofdraw/) in a fresh Python 3.10+ environment. The standalone renderer includes all 75 examples and PNG export. Use a separate environment for the desktop source.

```sh
python -m pip install cofdraw
cofdraw --list COF-5
cofdraw COF-5 --style rings --layout scheme --out figures
```

The command saves a PNG preview, full PNG, SVG and JSON record in a new folder. Without Node.js, it uses the bundled vector for the requested preset. With Node.js 18.3 or later, it runs the JavaScript renderer. Use `cofdraw --vector --help` to explore custom views.

[Download the wheel directly](https://zzhenglab.github.io/COFdraw/cofdraw-0.10.7-py3-none-any.whl) if you need to transfer the installer to another computer.

## Desktop drawing workspace

![COFdraw 0.10.7 with the COF-953 precursor in the left editor and a kagome patch on the canvas. The central hexagonal pore is purple and its six triangular neighbors are green.](docs/assets/cofdraw-workspace-v0107.png)

*Try this drawing:* In **Build manually**, choose **One monomer · self-condensation**, select **COF-953 · Kagome**, then choose **Hexagon + 6 triangles** under **Drawing extent**. Each triangular pore shares an edge with the central hexagon.

**[Drawing gallery](#drawing-gallery)** · **[Monomers and topology](#monomers-and-topology)** · **[3D and properties](#3d-diffraction-and-gas-sorption)** · **[Linkage explorer](#explore-chemical-space-by-linkage)** · **[Hypothetical database](#explore-the-screening-dataset)**

## Drawing gallery

| TpPa · Reaction scheme | F-COF-1 · Source-style highlights |
| :---: | :---: |
| [![Tp and Pa above a reaction arrow leading to one beta-ketoenamine pore with a double-ended measurement arrow](docs/assets/gallery-tppa-reaction.png)](docs/assets/gallery-tppa-reaction.png) | [![A red-and-black vinylene pore with a yellow halo around the bonds](docs/assets/gallery-f-cof-1-highlight.png)](docs/assets/gallery-f-cof-1-highlight.png) |
| A precursor scheme and the measured opening in the drawing plane. | A recovered drawing that preserves the source bond colors and decorative halo. [Drawing notes](docs/recovered-source-drawings.md) |

| COF-300 · Source-informed 2D drawing | COF-300 · Periodic crystal view |
| :---: | :---: |
| [![COF-300 chemical drawing with black phenyl rings, red imine nitrogens, and a faded rear branch](docs/assets/gallery-cof-300-projection.png)](docs/assets/gallery-cof-300-projection.png) | [![Interpenetrating diamond networks colored by component around translucent blue pore surfaces](docs/assets/gallery-cof-300-crystal.png)](docs/assets/gallery-cof-300-crystal.png) |
| This reviewed finite drawing shows the tetrahedral junctions, bis-imine linkers, and faded rear branch of the published scheme. [Source scheme](https://doi.org/10.1021/acsami.3c12826) · [Drawing notes](docs/recovered-source-drawings.md) | The fivefold phase reported in 2009, shown with a pore-surface overlay. [Supporting CIF](https://doi.org/10.1021/ja8096256.s002) |

### Color and drawing extent

The **Rendering** controls sit below the drawing. Four presets on the same TFB–TAPB graph show how color and depth change the figure. The layer and sphere effects are illustrations.

![The same imine pore in four compact panels with pastel ring fills, teal gradient layers, purple spheres and bonds, and half-space-filling layers](docs/assets/gallery-style-strip.png)

Full-size views · [Ring fills](docs/assets/gallery-aromatic-ring-fills.png) · [Gradient layers](docs/assets/gallery-gradient-layers.png) · [Spheres and bonds](docs/assets/gallery-spheres-and-bonds.png) · [Half-space layers](docs/assets/gallery-half-space-layers.png)

**Aromatic ring palettes.** Within **Filled aromatic rings**, change only the palette to distinguish the two building blocks. The four panels share identical connectivity and layout.

![TFB–TAPB ring fills in lavender mint, ocean coral, purple gold, and forest berry palettes](docs/assets/gallery-ring-palettes.png)

Imine drawings use bent C=N junctions. For equivalent node arms and straight linkers, the layout seeks consistent turns around the node and opposite-sided bends across the linker. Crowded projections still need visual review.

**Drawing extent** expands a single motif into its connected neighborhood. The SIOC-COF example opens up both triangular and hexagonal pores in the same 2D patch.

![SIOC-COF drawn as a short triangular pore and then as an expanded neighborhood with multiple pore shapes](docs/assets/feature-pore-expansion.png)

**COF-616 has two pore shapes.** In the **Common COFs** group under **Starting combination**, choose **3P-COOH + TAPE (COF-616)**. The drawing opens on the Kagome motif from Figure 1a, with a central hexagon sharing its six edges with six triangles. Choose **One triangle** or **One hexagon** under **Drawing extent** to inspect either pore. You can edit both precursors. The same construction accepts other compatible four-connected nodes and linear two-connected spacers. [Guo et al., *Angewandte Chemie International Edition*](https://doi.org/10.1002/anie.201912579)

[![COF-616 generated from its tetraamine and dialdehyde in two views. The skeletal drawing highlights one violet hexagon and six green triangles. The adjacent molecular-sphere illustration shows the same framework.](docs/assets/cof616-dual-pore.png)](docs/assets/cof616-dual-pore.png)

**Perspective + depth fade** shows four connected pores of Azo-COF and Tp-COF at the same drawing scale, with twelve illustrative layers behind a white-edged skeletal formula. Both materials use the same pyrene tetraaldehyde and differ in their diamine linker. [Wang, Azhar et al., *Nano Research*](https://doi.org/10.1007/s12274-022-4078-z)

[![Azo-COF and Tp-COF side by side, each with four pores. Blue pyrene nodes and gold linker segments recede behind crisp chemical bonds.](docs/assets/cofdraw-perspective-channels.png)](docs/assets/cofdraw-perspective-channels.png)

## Monomers and topology

Change A in a starting combination to keep working with B. The picker keeps B visible if it needs replacing and ranks compatible alternatives by reported precursor pairs and molecular similarity. For example, start with **Azo-COF (Wang 2022)**, keep **TFPPy**, and choose **TAPT** as B. Compare two designs for the same precursors by selecting the layered `mtf` net or the three-dimensional `tbo` net. In **3D & properties**, the CIF and periodic PXRD use the same unrelaxed unit cell.

Use **Draw / edit** to build a monomer with atoms, bonds, and templates. In the **Monomer library**, filter by **Connectivity** and **Functional group** independently or together. For example, choose **3-connected** and **Aldehyde** to find TFB. When choosing a compatible partner, the functional group filter follows the role each candidate can play in the selected linkage. Each card includes the monomer’s aliases and source records.

[![COFdraw monomer editor showing TAPB and the atom and bond tools](docs/assets/feature-monomer-editor.png)](docs/assets/feature-monomer-editor.png)

[![Searchable monomer library with structure cards for aldehydes, amines, and other building blocks](docs/assets/feature-monomer-library.png)](docs/assets/feature-monomer-library.png)

| Monomer class or eligibility · v0.10.7 | Structures |
| --- | ---: |
| **Distinct monomer structures** | **409** |
| Eligible for at least one binary drawing role | 323 |
| Aromatic aldehydes | 151 |
| Primary aromatic amines | 131 |
| Nitriles | 25 |
| Arylboronic acids | 22 |
| Terminal acylhydrazides | 18 |
| Aromatic vicinal diols | 10 |
| Aromatic carboxylic acids | 10 |
| Primary aliphatic amines | 5 |

The table counts structural motifs in distinct monomers. Classes overlap. The **Functional group** filter uses framework-forming roles, so its counts can differ from the table. A compatible role checks functional groups. Automatic matching also considers the selected linkage, attachment-site count, and geometry before proposing a supported drawing template.

**Browse topology references** to compare node geometry and net diagrams. The library API exposes **38 topology entries** and **26 drawing templates**. The browser marks reference entries and supports design choices such as honeycomb, square, and kagome layouts. For compatible monomers, the picker offers geometries such as dia for a tetrahedral node and a linear spacer, pts for tetrahedral and square-planar nodes, and sql or kgm for eligible planar four-connected nodes with linear spacers. The canvas shows molecular projections of dia and pts. Open **3D & properties** to rotate those fragments. Assigning an experimental topology requires structural evidence. [Net geometries and supporting literature](docs/topology-priorities.md)

[![Topology browser with honeycomb, square, and triangular net diagrams and guidance on geometry](docs/assets/feature-topology-browser.png)](docs/assets/feature-topology-browser.png)

## 3D, diffraction and gas sorption

**From drawing to periodic CIF.** A 2D COF can form a periodic crystal of stacked sheets. COFdraw generated the unrelaxed DMTP–TAPB AA cell below from the same precursor pair as the chemical drawing. For a three-dimensional covalent net, the COF‑300 example below uses the published CIF. Both workflows support CIF export and structure analysis. [Materials workflows](docs/materials-workflows.md)

![DMTP and TAPB shown as a finite 2D pore drawing beside its generated periodic AA-stacked CIF](docs/assets/feature-sheet-to-cif.png)

**Space-filling figures.** On the drawing canvas, open **Rendering** and select **3D space-filling plot** to stack the displayed pore patch. In the crystal viewer, choose **Space filling** in the **Rendering** side panel to show the current atomic model, including imported CIFs. Rotate to face the channel, adjust **Perspective** and **Depth fading**, then use **View PNG** to export the figure. The **− / +** controls above the viewer adjust the displayed extent. Layered drawings offer pore and layer counts. A molecular dia drawing such as TFPM + Pa offers neighboring cages. In a crystal packing view the counts refer to lattice repeats.

[![Space-filling views of a finite three-pore drawing, a periodic stack of imine COF sheets and interpenetrated COF-300](docs/assets/cofdraw-space-filling-views.png)](docs/assets/cofdraw-space-filling-views.png)

**Figure colors.** In either Rendering panel, choose **Figure colors** for a molecular sphere drawing. Conventional element colors use gray carbon, blue nitrogen, red oxygen and yellow sulfur. The COF-1 view uses gold for boron and silver for carbon. Choose pink and blue to distinguish the precursors in an assembled framework. Imported CIFs without precursor assignments use element colors. Rotating the structure or switching the view preset preserves the color assignment.

[![Three COFdraw exports showing element-colored imine pores, red oxygen and gold boron in COF-1, and pink and blue precursor groups](docs/assets/cofdraw-reference-colors.png)](docs/assets/cofdraw-reference-colors.png)

**Molecular figure styles.** Under **Rendering → View preset**, compare a channel-axis perspective, oblique stack, soft rear layers, outlined spheres, foreground spheres with a skeletal background, or a projected framework envelope. The six examples pair different views and palettes on the same three-pore TFB + TAPB drawing and three layers. The envelope shows the projected atom silhouette. The pore surface below comes from a separate probe calculation.

[![Six rendering treatments of the same TFB and TAPB pore patch](docs/assets/cofdraw-molecular-styles.png)](docs/assets/cofdraw-molecular-styles.png)

**Carbon and atom finishes.** Choose **Elements → Carbon in element colors** for light silver, graphite gray, or warm gray. **Atom finish** controls the surface lighting independently. For a reaction scheme, choose **Building blocks** to color atoms by precursor when the model includes those assignments.

![The same light-silver carbon atoms with matte, brushed satin and polished reflective lighting](docs/assets/cofdraw-silver-carbon-finishes.png)

**Reuse an appearance.** Both Rendering panels offer **Save appearance** and **Load appearance**. A small JSON file carries colors, carbon tone and atom finish between drawings and crystal views. In the 3D viewer it also restores the saved representation, perspective and depth fading. Select **Match drawing colors** to use the drawing's own palette, including custom building-block colors. Six coordinated palettes are available in both workspaces: Sea glass, Indigo apricot, Mulberry sage, Ceramic blue, Iris amber and Fjords.

[![Six coordinated building-block palettes on the same custom fluorinated COF drawing](docs/assets/cofdraw-transferable-palettes.png)](docs/assets/cofdraw-transferable-palettes.png)

**Pore surface and volume.** Map probe-center voids in the periodic viewer, then open **Pore geometry** for limiting and cavity diameters, accessible volume, surface area, and void fraction. The example uses the same DMTP–TAPB cell. Values depend on the probe and grid, and gas uptake comes from a separate adsorption calculation. [Geometric methods and property definitions](docs/geometric-properties.md)

[![Blue pore surfaces inside the generated DMTP–TAPB crystal beside geometric property results](docs/assets/feature-pore-surface-volume.png)](docs/assets/feature-pore-surface-volume.png)

**3D crystal views.** Rotate a structure, color its interpenetrating networks, or switch to a simplified topology. These two COF‑300 views show the published fivefold phase and a local set of connected tetrahedral junctions. [Supporting CIF](https://doi.org/10.1021/ja8096256.s002)

[![COF-300 crystal packing colored by network next to a simplified graph of its local tetrahedral junctions](docs/assets/feature-cof-300-network-views.png)](docs/assets/feature-cof-300-network-views.png)

**Powder diffraction.** In **3D & properties → PXRD**, compare calculated AA, AB, ABC, and slipped packing patterns for a TFB–TAPB model. The separation slider spreads the traces vertically and the low-angle control zooms into the first peaks. [PXRD methods](docs/characterization-methods.md)

[![COFdraw's PXRD comparison with four vertically separated simulated traces from 2 to 22 degrees two theta](docs/assets/feature-stacking-pxrd.png)](docs/assets/feature-stacking-pxrd.png)

**Gas sorption.** The **Gas adsorption** panel ran RASPA3 for pure methane at seven pressures from 0.1 to 20 bar. The figure shows absolute loading from a short demonstration with a rigid, uncharged TFB–TAPB model and an ideal-gas reservoir. Error bars are internal sampling intervals from this run. [Force fields, charges, and simulation settings](docs/raspa-methods.md)

[![Seven simulated methane adsorption points at 298 K on a logarithmic pressure axis with 95 percent sampling intervals](docs/assets/feature-methane-sorption.png)](docs/assets/feature-methane-sorption.png)

## Explore chemical space by linkage

Open **Explore COF chemical space** to browse families by their reaction schemes. Select a family to inspect which building-block pairs were screened as eligible, which have indexed reports, and which have both kinds of evidence. Select a heatmap cell to see the precursor structures and available literature entries.

[![COFdraw linkage cards with reaction schemes for imine, beta-ketoenamine, carbon–carbon linkages, and other families](docs/assets/feature-linkage-families.png)](docs/assets/feature-linkage-families.png)

[![Imine precursor pair heatmap with records and precursor structures for a selected combination](docs/assets/feature-imine-pairs.png)](docs/assets/feature-imine-pairs.png)

The linkage gallery draws on the classification and reaction schemes discussed by Ke Tian Tan, Donglin Jiang and coauthors, especially Figure 3 of their 2023 Primer. [Covalent organic frameworks, Nature Reviews Methods Primers 3, 1](https://doi.org/10.1038/s43586-022-00181-z)

## Run the desktop app

| Platform | First launch |
| --- | --- |
| Windows x64 | Extract the **entire ZIP** to a writable folder and open `COFdraw.exe`. Keep `COFdraw.exe.config`, `_internal`, and `data` beside it. The package includes Python. [Windows startup help](docs/windows-startup.md) |
| macOS beta | Choose the [Apple silicon (arm64) ZIP](https://github.com/zzhenglab/COFdraw/releases/download/v0.10.7-mac-beta.25/COFdraw-macOS-arm64.zip) or the [Intel (x86_64) ZIP](https://github.com/zzhenglab/COFdraw/releases/download/v0.10.7-mac-beta.25/COFdraw-macOS-x86_64.zip). Extract the ZIP, move **COFdraw.app** to Applications, and follow the first-open instructions for your build. [Mac beta downloads and tested macOS versions](https://github.com/zzhenglab/COFdraw/releases/tag/v0.10.7-mac-beta.25) |
| iPhone or iPad | Open [COFdraw Online](https://zzhenglab.github.io/COFdraw/) in Safari and choose **Share → Add to Home Screen**. Enable **Open as Web App** if shown. An internet connection is required. |

The [iOS developer build](https://github.com/zzhenglab/COFdraw/actions/workflows/ios.yml) opens the online editor in WebKit and supports the native share sheet. The workflow produces a simulator build and an unsigned device build for iOS 16 or later. To run it on your own device, use XcodeGen in [packaging/ios](packaging/ios), then select a signing team in Xcode.

## From building blocks to a figure

| If you want to… | In COFdraw |
| --- | --- |
| Draw or edit a COF | Choose a starting combination or draw monomer A and pick a compatible B. Automatic matching suggests a linkage and a layout. **Drawing extent** shows the neighboring pores supported by that topology. |
| Work from a name or a description | Open **Describe a COF** and try “Draw TFB and TAPB with an imine linkage in pastel colors.” Review the matched structures before applying. Local rules work offline. GPT and Claude are optional. [API setup and data handling](docs/llm-api.md) |
| Prepare a figure | Add precursor structures and a reaction arrow, label the COF, measure the drawn opening, or adjust the palette and geometry. Export SVG or PNG for a figure, CDXML for ChemDraw, MOL/SDF for the finite chemical graph, or project JSON to resume editing. [Chemical export guide](docs/chemdraw-export-validation.md) |
| Examine a crystal | Open **3D & properties**. Build an unrelaxed periodic model for a supported design or import a CIF. Inspect the cell, compare stacking and PXRD, and screen pore dimensions, accessible volume, and surface area. [Materials workflows](docs/materials-workflows.md) |
| Compare chemistry or adsorption | Inspect monomer descriptors and synthetic accessibility, or run local RASPA adsorption calculations with documented force-field and charge settings. BET fitting uses a supplied adsorption isotherm. [Scientific methods](docs/scientific-methods.md) |

<details>
<summary>See the geometry and layer-stacking examples</summary>

![Before-and-after examples of drawing geometry with rigid building blocks and adjusted linkage angles](docs/assets/cofdraw-geometry-v062.png)

![Five illustrations of layer stacking, colored by layer](docs/assets/cofdraw-stacking-v062.png)

</details>

## Explore the screening dataset

The final 298 K equimolar methane/hydrogen study contains **17,760 simulations on 2,960 imine COFs**. Each structure has three independent runs at 1 bar and three at 30 bar. The downloadable files include component loadings and the resolved methane/hydrogen selectivities. [Pressure-series methods and coverage](benchmarks/screening-2026-11-30-final.md)

The **November 30, 2026 dataset** records all **45,439 eligible construction outcomes**, with **24,760 unique periodic CIFs** for generated, unrelaxed AA-stacked sheets. **22,050** have a first-pass gas screen in this snapshot. Each coordinate file is linked to its precursor SMILES and proposed net through the CSV index. The index also records rejected builds and held calculations. Empty property fields mean the result is unavailable. [Coverage and methods](benchmarks/screening-2026-11-30-final.md)

| Hypothetical design family | Recorded outcomes | Periodic CIFs |
| --- | ---: | ---: |
| Imine | 39,938 | 21,039 |
| Hydrazone | 5,001 | 3,350 |
| β-Ketoenamine | 217 | 147 |
| Azine | 122 | 97 |
| Nitrone | 122 | 93 |
| Keto-hydrazide | 39 | 34 |
| **Total** | **45,439** | **24,760** |

The 1,133-model follow-up adds seven-pressure methane isotherms and three-seed equimolar CH₄/H₂ mixture calculations. The temperature and paired force-field studies are complete. The latest coordinate cohort adds independent methane delivery checks for 192 models. Both 10-bar CH₄/H₂ mixture series are complete. The public collection uses proposed honeycomb and square sheets. The bundled 3D reference crystals are a separate collection.

| Download | How to use it |
| --- | --- |
| [CIFs and property index (ZIP)](https://github.com/zzhenglab/COFdraw/releases/download/screening-2026-11-30-final/COFdraw-screening-CIFs.zip) | Open `results.csv` and use the `cif` column to find a model. The `cif_sha256` column identifies its exact coordinates. |
| [COFdraw results file (JSON.GZ)](https://github.com/zzhenglab/COFdraw/releases/download/screening-2026-11-30-final/research-screen.json.gz) | In **Explore COF chemical space → Simulation results → Open results file**, select the compressed file directly. |

![Methane simulations for the 1,133-model subset. A scatter plot relates crystal density to volumetric delivery. A second panel shows median uptake and the 10th to 90th percentile at seven pressures.](docs/assets/methane-screen-2026-11-24.png)

*Reading the figure.* Each point on the left is one of the **1,133 selected models** with a three-seed, seven-pressure methane isotherm at 298 K. Median predicted delivery from 65 to 5.8 bar is **111.6 cm³(STP) per cm³ of ideal crystal**. On the right, the shaded band shows variation across frameworks at each pressure. Both panels use the downloadable CSV.

**Interpreting a design.** A drawing records a finite patch and its continuation points. A COFex string identifies precursors and carries the assigned net and catenation when known. Periodic properties depend on the particular CIF, packing, and simulation settings. A literature precedent for a precursor pair does not establish that a proposed crystal has been synthesized. [Pore definitions](docs/geometric-properties.md) · [Adsorption assumptions](docs/raspa-methods.md)

## Use with an AI agent

Try this in a browsing chat.

> Use https://github.com/zzhenglab/COFdraw to show me COF-5. Return its 2D pore drawing, crystal view and downloadable CIF. Use the published example if you only have browsing.

COFdraw assembles the pore and a 96-site, unrelaxed AA model from benzene-1,4-diboronic acid and hexahydroxytriphenylene. A separate 192-site reference cell comes from CURATED-COFs entry 05001N2. [2D PNG](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/drawing.png) · [Generated crystal view](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/built-aa.png) · [Generated CIF](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/built-aa.cif) · [Reference CIF](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/assets/cof-5/model.cif) · [Provenance](skills/cofdraw/assets/cof-5/provenance.json)

For a custom pair, give the chat the ZIP and your monomers. It contains the drawing engine, catalog, example inputs and ready-to-open graphics. The quick drawing command runs inside Python. For public inputs, its optional hosted mode works with the Python standard library. [Download the agent skill](https://github.com/zzhenglab/COFdraw/releases/download/agent-skill/cofdraw-skill.zip) · [Drawing commands](skills/cofdraw/SKILL.md)

For a reviewed source drawing, try this with a local execution tool.

> Use https://github.com/zzhenglab/COFdraw to draw the reviewed TpPa pore in Standard style. Return the SVG, PNG, editable chemical files and provenance JSON.

For a design from scratch, try “Draw a TFB + Pa imine honeycomb sheet with three connected pores.” The skill includes a runnable precursor file, commands for expanding the drawing, and instructions for resolving a pasted COFex record. [First drawing and custom-pair walkthrough](skills/cofdraw/SKILL.md) · [Plain-text instructions](https://raw.githubusercontent.com/zzhenglab/COFdraw/main/skills/cofdraw/SKILL.md)

| Agent workflow | What to ask for |
| --- | --- |
| **Find a structure** | Look up a COF name, DOI, precursor, or linkage. Return the catalog IDs, exact SMILES, and source qualifications. |
| **Reproduce a reviewed drawing** | Use the source recipe and preserve its layout and continuation points. Export PNG and SVG for figures, MOL/SDF or available CDXML for editing, and the recipe and audit JSON. |
| **Edit a COF in ChemDraw** | Request CDXML for the atoms and bonds, plus a matching SVG for the figure. The agent checks the export and identifies the wavy framework boundaries. [ChemDraw workflow and example](skills/cofdraw/references/chemdraw.md) |
| **Draw from custom monomers or COFex** | Resolve the actual precursors, inspect linkage and topology choices, and prepare a finite drawing. Use **Drawing extent** or the repeat API to expand supported pores. Keep the compact COFex for exchange and the full record for the selected construction. |
| **Work with a periodic model** | Build a supported periodic CIF or inspect a supplied CIF. Calculate ideal PXRD or geometric bounds with explicit settings. Preserve the model, its hash, and its assumptions. |
| **Run and retrieve calculations** | Check local engine availability, run a scoped job, and return the report and its supporting files. For adsorption, retain the force field, charges, gas conditions, and archived inputs and outputs. |

From a source checkout with its dependencies installed, the helper can query the catalog and make an actual reference drawing headlessly. Use a new output directory for each invocation.

```sh
python skills/cofdraw/scripts/cofdraw_client.py --repo . --output outputs/library library
python skills/cofdraw/scripts/cofdraw_client.py --repo . --output outputs/tppa source tppa-pore-v1 --style standard --size 1200
```

On Windows the helper also accepts `--exe` with the path to the extracted desktop application. Agent hosts that install skills can load the entire `skills/cofdraw` directory. [Installable skill](skills/cofdraw/SKILL.md) · [Agent workflows](skills/cofdraw/references/agent-workflows.md) · [Drawing API](skills/cofdraw/references/local-api.md) · [Science API](skills/cofdraw/references/science-api.md)

## Citing COFdraw

- **Software.** zzhenglab (2026). *COFdraw*. Cite the build you ran. The current Windows build is `v0.10.7-faststart.1`. [Windows release](https://github.com/zzhenglab/COFdraw/releases/tag/v0.10.7-faststart.1) · [Machine-readable citation](CITATION.cff)
- **Dataset.** zzhenglab (2026). *COFdraw hypothetical COF screening dataset*, snapshot `screening-2026-11-30-final`. For individual structures, report the record ID and CIF SHA‑256. [Versioned dataset](https://github.com/zzhenglab/COFdraw/releases/tag/screening-2026-11-30-final)
- **Linkage chemistry.** Tan, K. T. et al. (2023). *Covalent organic frameworks*. Nature Reviews Methods Primers **3**, 1. [DOI](https://doi.org/10.1038/s43586-022-00181-z)

## Run from source

For Windows development, use Python 3.11 from the repository root.

```powershell
py -3.11 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements-cofdraw-desktop.txt
.\.venv\Scripts\python.exe scripts\launch_cofdraw.py --data-dir data
```

[User guide](docs/cofdraw-desktop-release.md) · [Contributing and tests](CONTRIBUTING.md) · [All releases](https://github.com/zzhenglab/COFdraw/releases) · [Report an issue](https://github.com/zzhenglab/COFdraw/issues)

## License and acknowledgments

COFdraw application code is distributed under the [MIT License](LICENSE). The desktop package includes third-party notices. The Gemmi IT92 coefficients retain their [MPL-2.0 license](docs/third-party-licenses/Gemmi-MPL-2.0.txt), the RDKit SA Score retains its [Novartis BSD notice](docs/third-party-licenses/RDKit-SA-Score-BSD.txt), and periodic templates credit [pyCOFBuilder](https://github.com/lipelopesoliveira/pyCOFBuilder). Catalog records retain their publication identifiers. [RASPA and force-field attribution](docs/raspa-methods.md)
