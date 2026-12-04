# Editable COF drawings for ChemDraw

Use CDXML when a chemist needs to select an atom, change a bond or move a fragment in ChemDraw. COFdraw writes the chemical graph and its 2D coordinates. Keep an SVG of the same extent when the requested figure uses ring colors, depth fading, or a space-filling background. Those effects belong to the artwork.

## Draw the reviewed TpPa pore

From the COFdraw checkout, using the Python environment described in the [skill](../SKILL.md), run the following command with a fresh output directory.

```sh
python skills/cofdraw/scripts/cofdraw_client.py --repo . --output outputs/tppa-editable source tppa-pore-v1 --style standard
```

For a new precursor pair, use `design` with the user's monomers, linkage and chosen net. For an expanded sheet or a projected 3D net, take the editable file and the figure from the same final `repeat` or drawing result. Report the selected pore or circuit extent. A CDXML projection describes the displayed molecular patch. Use the periodic CIF route for a request for crystal coordinates.

## Check the handoff

1. Read `artifacts.json` from the final invocation. It lists the files written, their byte counts and SHA-256 hashes. Read `drawing.json` for the recipe and audit.
2. Check `audit.chemical_exports.cdxml`. A value of `validated_native_writer_explicit_XML_tables` records the exporter’s comparison of chemical records and coordinates. Read `boundary_connection_points` for the number of wavy ends. For the TpPa example above, expect 126 nodes including six boundary points, and 138 bonds. Other designs have their own counts.
3. Inspect the matching SVG or PNG for legible labels, overlaps at linkages and the requested drawing extent. Carry forward any geometry warning. For a literature drawing, retain the source qualification and DOI from the result. For a substituted linker, identify the drawing as a design.
4. Return `drawing.cdxml` for editing, `drawing.svg` for the figure, and `drawing.json` for provenance. If CDXML is absent, report the export status and its `reason` when present. Offer the available MOL/SDF as a chemical fallback and identify its format explicitly.

In ChemDraw, save edits to a patch with continuation points as **CDXML**. These wavy ends mark bonds that continue into the framework. ChemDraw 23.1.2.7 removed them when the tested patches were saved back to MOL. Retain the original COFdraw files for comparison. Claim a native ChemDraw open or save only for a file actually tested there. [Native round-trip results](https://github.com/zzhenglab/COFdraw/blob/main/benchmarks/cofdraw-chemdraw-native.json) · [Export validation methods](https://github.com/zzhenglab/COFdraw/blob/main/docs/chemdraw-export-validation.md)
