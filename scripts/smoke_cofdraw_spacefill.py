"""Verify full-sphere plots from a drawing, a layered crystal and a 3D CIF."""
import argparse
import base64
import json
import re
from pathlib import Path

from playwright.sync_api import expect, sync_playwright


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base-url", required=True)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with sync_playwright() as playwright:
        edge = Path(r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe")
        chrome = Path("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome")
        installed = next((path for path in (edge, chrome) if path.is_file()), None)
        browser = playwright.chromium.launch(executable_path=str(installed) if installed else None)
        page = browser.new_page(viewport={"width": 1500, "height": 980})
        errors = []
        page.on("pageerror", lambda error: errors.append(str(error)))
        canvas = page.locator("#structure-canvas")

        def image():
            return canvas.evaluate("e=>e.toDataURL()")

        def check_view(stem):
            expect(page.locator("#viewer-mode")).to_have_value("spacefill")
            expect(page.locator("#viewer-guides")).not_to_be_checked()
            expect(page.locator("#pore-visible")).not_to_be_checked()
            for control in ("#camera-fade", "#camera-perspective"):
                before = image()
                slider = page.locator(control)
                value = slider.input_value()
                slider.focus()
                page.keyboard.press("Home")
                assert before != image(), control
                slider.fill(value)
            with page.expect_download() as download:
                page.get_by_role("button", name="View PNG", exact=True).click()
            target = args.output_dir / (stem + ".png")
            download.value.save_as(target)
            assert target.read_bytes() == base64.b64decode(image().split(",", 1)[1])

        def compare_finishes():
            page.locator("#viewer-mode").select_option("spacefill")
            page.locator("#viewer-color").select_option("element")
            original = image()
            page.locator("#viewer-carbon").select_option("silver")
            assert image() != original
            assert page.evaluate("""() => {
                const view = COFdrawScience.viewer;
                const atom = view.atoms.find(a => a.element === 'C');
                return view.colorsFor(view.atoms).get(atom.index) === '#c7ccce';
            }""")
            finishes = set()
            for finish in ("matte", "satin", "polished"):
                page.locator("#viewer-finish").select_option(finish)
                rendered = image()
                assert rendered not in finishes
                finishes.add(rendered)
                (args.output_dir / f"silver-{finish}.png").write_bytes(base64.b64decode(rendered.split(",", 1)[1]))
            page.locator("#viewer-carbon").select_option("")

        def compare_styles(prefix):
            model = page.evaluate("JSON.stringify(COFdrawScience.viewer.model.atoms)")
            seen = set()
            for style in ("channel-depth", "layer-staircase", "soft-depth", "ink-spheres", "front-skeletal", "envelope"):
                page.locator("#viewer-preset").select_option(style)
                expect(page.locator("#viewer-preset")).to_have_value(style)
                rendered = image()
                assert rendered not in seen, style
                seen.add(rendered)
                assert model == page.evaluate("JSON.stringify(COFdrawScience.viewer.model.atoms)")
                target = args.output_dir / f"{prefix}-{style}.png"
                target.write_bytes(base64.b64decode(rendered.split(",", 1)[1]))

        page.goto(args.base_url)
        expect(page.locator("#framework-image")).to_be_visible(timeout=120000)
        with page.expect_response("**/api/drawing/repeat", timeout=90000) as repeated:
            page.locator("#extent-options").select_option("three-pores")
        sites = repeated.value.json()["summary"]["atoms"]
        expect(page.locator("#drawing-summary")).to_contain_text(f"{sites} atoms", timeout=90000)
        page.locator("#appearance-options summary").first.click()
        with page.expect_response("**/science/patch", timeout=90000) as pending:
            page.locator("#draw-spacefill").click()
        response = pending.value
        assert response.ok, response.text()
        result = response.json()
        assert result["source_audit"]["pore_count"] == 3
        assert len(result["viewer"]["atoms"]) == sites * result["parameters"]["layers"]
        expect(page.locator("#science-status")).to_contain_text("Finite layers ready")
        check_view("finite-tfb-tapb")
        # The finite 3D preview starts from the three pores already visible in 2D.
        expect(page.locator("#viewer-pore-count")).to_have_text("3")
        expect(page.locator("#viewer-layer-count")).to_have_text("2")
        page.locator("#viewer-pore-less").click()
        page.wait_for_function("n => COFdrawScience.viewer.atoms.length < n", arg=sites * 2)
        expect(page.locator("#viewer-pore-count")).to_have_text("1")
        expect(page.locator("#extent-options")).to_have_value("three-pores")
        page.locator("#viewer-pore-more").click()
        page.wait_for_function("n => COFdrawScience.viewer.atoms.length === n", arg=sites * 2)
        compare_styles("finite")
        compare_finishes()
        print("Finite three-pore drawing:", len(result["viewer"]["atoms"]), "layer sites", flush=True)

        def reference_colors(key):
            page.locator("#reference-colors").select_option(key)
            return page.evaluate("""() => {
                const v=COFdrawScience.viewer,colors=v.colorsFor(v.atoms);
                return Object.fromEntries(v.atoms.map(a=>[a.element,colors.get(a.index)]));
            }""")

        element_ink=reference_colors("cpk")
        assert element_ink["C"]=="#989d9f" and element_ink["N"]=="#3059bd"
        page.locator("#viewer-preset").select_option("channel-depth")
        (args.output_dir/"reference-element.png").write_bytes(base64.b64decode(image().split(",",1)[1]))
        reference_colors("rose_blue")
        page.locator("#viewer-preset").select_option("soft-depth")
        assert page.locator("#viewer-color").input_value()=="component"
        assert set(page.evaluate("Array.from(new Set(COFdrawScience.viewer.colorsFor(COFdrawScience.viewer.atoms).values()))"))=={"#df91ae","#588cc5"}
        (args.output_dir/"reference-precursors.png").write_bytes(base64.b64decode(image().split(",",1)[1]))
        page.locator("#close-science").click()
        page.locator("#assembly-count").select_option("1")
        page.locator("#assembly-example").select_option("cof-1")
        expect(page.locator("#drawing-summary")).to_contain_text("atoms", timeout=90000)
        expect(page.locator("#extent-options")).to_be_enabled(timeout=90000)
        if page.locator('#extent-options option[value="three-pores"]').count():
            page.locator("#extent-options").select_option("three-pores")
        with page.expect_response(lambda r:r.url.endswith("/science/patch") and r.ok,timeout=90000):
            page.locator("#draw-spacefill").click()
        expect(page.locator("#science-status")).to_contain_text("Finite layers ready",timeout=90000)
        page.locator("#viewer-preset").select_option("layer-staircase")
        ink=reference_colors("boron_oxygen")
        assert (ink["B"],ink["O"],ink["C"])==("#eabd38","#df3530","#b6babc"),ink
        page.locator("#viewer-finish").select_option("studio")
        page.evaluate("() => { const v=COFdrawScience.viewer; v.phi=.23; v.theta=-.10; v.draw(); }")
        (args.output_dir/"reference-boroxine.png").write_bytes(base64.b64decode(image().split(",",1)[1]))
        page.goto(args.base_url + "?workspace=crystal")
        expect(page.locator("#science-status")).to_contain_text("Periodic model ready", timeout=120000)
        for stem, crystal in (("layered-hcb", "hcb-imine-aa"), ("cof-300", "cof-300-c5")):
            if page.locator("#crystal-template").input_value() != crystal:
                page.locator("#crystal-template").select_option(crystal)
                with page.expect_response("**/science/model", timeout=90000) as pending:
                    page.locator("#build-crystal").click()
                assert pending.value.ok, pending.value.text()
                expect(page.locator("#science-status")).to_contain_text("Periodic model ready", timeout=90000)
            if crystal == "hcb-imine-aa":
                page.locator("#display-settings summary").click()
                for axis, count in (("a", "3"), ("b", "3"), ("c", "4")):
                    control = page.locator("#display-" + axis)
                    if control.input_value() != count:
                        with page.expect_response("**/view"):
                            control.select_option(count)
                expect(page.locator("#cell-view-status")).to_contain_text("3 \u00d7 3 \u00d7 4")
                page.locator("#display-settings summary").click()
                page.locator("#viewer-axis").select_option("c")
            before = page.evaluate("JSON.stringify(COFdrawScience.structure)")
            assert page.evaluate("COFdrawScience.structure.periodic")
            page.locator("#viewer-preset").select_option("channel-depth")
            check_view(stem)
            compare_styles(stem)
            assert before == page.evaluate("JSON.stringify(COFdrawScience.structure)")
            print("Periodic space-filling export:", crystal, flush=True)
        cif = Path(__file__).resolve().parents[1] / "data/crystal-models/cof-300.cif"
        with page.expect_file_chooser() as picker:
            page.locator("#import-cif").click()
        picker.value.set_files(cif)
        expect(page.locator("#science-status")).to_contain_text("CIF imported", timeout=90000)
        page.locator("#viewer-mode").select_option("ballstick")
        sticks = image()
        page.locator("#viewer-preset").select_option("channel-depth")
        assert image() != sticks
        check_view("imported-cif")
        compare_styles("imported")
        # Transfer a look from an imported CIF to a new fluorinated precursor pair.
        page.locator("#viewer-mode").select_option("spacefill")
        page.locator("#viewer-color").select_option("element")
        page.locator("#viewer-palette").select_option("mulberry_sage")
        page.locator("#viewer-carbon").select_option("silver")
        page.locator("#viewer-finish").select_option("polished")
        with page.expect_download() as saved:
            page.locator("#viewer-save-look").click()
        appearance = args.output_dir / "appearance.json"
        saved.value.save_as(appearance)
        record = json.loads(appearance.read_bytes())
        assert record["ink"]["palette"] == "mulberry_sage" and "recipe" not in record
        page.locator("#close-science").click()
        page.locator("#smiles-b").fill("Nc1c(F)ccc(N)c1")
        with page.expect_response("**/api/drawing/render", timeout=90000):
            page.locator("#build").click()
        expect(page.locator("#framework-image")).to_be_visible(timeout=90000)
        if not page.locator("#appearance-options").evaluate("e=>e.open"):
            page.locator("#appearance-options summary").first.click()
        def load_drawing_appearance():
            with page.expect_file_chooser() as opened:
                page.locator("#drawing-load-look").click()
            opened.value.set_files(appearance)
        with page.expect_response(lambda r: r.url.endswith("/api/drawing/render")
                                  and r.request.post_data_json.get("style_options",{}).get("sphere_finish") == "polished",
                                  timeout=90000) as styled:
            load_drawing_appearance()
        result=styled.value.json()
        assert result["audit"]["drawing_style"]["options"]["sphere_finish"] == "polished"
        from urllib.parse import urljoin
        svg=page.request.get(urljoin(args.base_url,result["downloads"]["svg"])).text()
        assert "#c7ccce" in svg and "#58699d" in svg
        assert "sphere-" in svg
        page.locator("#draw-spacefill").click()
        expect(page.locator("#viewer-palette")).to_have_value("drawing",timeout=90000)
        expect(page.locator("#viewer-finish")).to_have_value("polished")
        assert page.evaluate("COFdrawScience.viewer.atoms.some(a=>a.element==='F')")
        page.locator("#viewer-color").select_option("component")
        for name in ("sea_glass","indigo_apricot","mulberry_sage","ceramic_blue","iris_amber","fjords"):
            page.locator("#viewer-palette").select_option(name)
            (args.output_dir / (name+".png")).write_bytes(base64.b64decode(image().split(",",1)[1]))
        coords = page.evaluate("JSON.stringify(COFdrawScience.viewer.model.atoms)")
        page.locator("#viewer-mode").select_option("wireframe")
        with page.expect_file_chooser() as opened:
            page.locator("#viewer-load-look").click()
        opened.value.set_files(appearance)
        expect(page.locator("#science-status")).to_have_text("Appearance applied.")
        expect(page.locator("#viewer-palette")).to_have_value("mulberry_sage")
        expect(page.locator("#viewer-mode")).to_have_value("spacefill")
        assert page.evaluate("JSON.stringify(COFdrawScience.viewer.model.atoms)") == coords
        custom = {**record, "ink": {**record["ink"], "custom_palette": ["#1a6070", "#c68e69"]},
                  "view": {**record["view"], "palette": "drawing", "color": "component"}}
        with page.expect_file_chooser() as opened:
            page.locator("#viewer-load-look").click()
        opened.value.set_files({"name": "lab-appearance.json", "mimeType": "application/json",
                                "buffer": json.dumps(custom).encode()})
        expect(page.locator("#viewer-palette")).to_have_value("drawing")
        colors = page.evaluate("Array.from(new Set(COFdrawScience.viewer.colorsFor(COFdrawScience.viewer.atoms).values()))")
        assert set(colors) == set(custom["ink"]["custom_palette"])
        page.locator("#close-science").click()
        page.locator("#cof-preset").select_option("crystal:cof-300-c5")
        expect(page.locator("main.studio")).to_have_class(re.compile("crystal-design-active"),timeout=90000)
        expect(page.locator("#framework-image")).to_be_visible(timeout=90000)
        load_drawing_appearance()
        expect(page.locator("#notice")).to_contain_text("Appearance applied",timeout=90000)
        assert page.evaluate("""() => {
            const doc=new DOMParser().parseFromString(COFdrawCrystalDesign.visible.text,'image/svg+xml');
            const sites=doc.querySelector('[data-projected-sites]');
            return sites && !sites.hasAttribute('display') && sites.querySelectorAll('circle').length>20;
        }""")
        print("Reused the same appearance on an edited fluorinated drawing and a generated COF-300 projection.")
        page.locator("#style-controls").evaluate("e=>e.open=true")
        for treatment, expected in (("rose_blue", ["df91ae","588cc5"]),("cpk",["989d9f","3059bd"])):
            page.locator("#drawing-figure-colors").select_option(treatment)
            page.wait_for_function("colors => colors.every(hex=>COFdrawCrystalDesign.visible.text.includes('projected-atom-'+hex))",arg=expected)
        assert not errors, errors
        browser.close()


if __name__ == "__main__":
    main()
