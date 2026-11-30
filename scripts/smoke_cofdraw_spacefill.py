"""Verify full-sphere plots from a drawing, a layered crystal and a 3D CIF."""
import argparse
import base64
from pathlib import Path
from urllib.parse import urljoin

from playwright.sync_api import expect, sync_playwright


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base-url", required=True)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with sync_playwright() as playwright:
        edge = Path(r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe")
        browser = playwright.chromium.launch(**({"executable_path": str(edge)} if edge.exists() else {}))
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
        print("Finite three-pore drawing:", len(result["viewer"]["atoms"]), "layer sites", flush=True)

        page.goto(args.base_url + "?workspace=crystal")
        expect(page.locator("#science-status")).to_contain_text("Periodic model ready", timeout=120000)
        for stem, crystal in (("layered-hcb", "hcb-imine-aa"), ("cof-300", "cof-300-c5")):
            if page.locator("#crystal-template").input_value() != crystal:
                page.locator("#crystal-template").select_option(crystal)
                with page.expect_response("**/science/model", timeout=90000) as pending:
                    page.locator("#build-crystal").click()
                assert pending.value.ok, pending.value.text()
                cif_url = pending.value.json()["downloads"]["cif"]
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
            page.locator("#spacefill-plot").click()
            check_view(stem)
            assert before == page.evaluate("JSON.stringify(COFdrawScience.structure)")
            print("Periodic space-filling export:", crystal, flush=True)
        cif = page.request.get(urljoin(args.base_url, cif_url))
        assert cif.ok
        with page.expect_file_chooser() as picker:
            page.locator("#import-cif").click()
        picker.value.set_files({
            "name": "cof-300.cif", "mimeType": "chemical/x-cif", "buffer": cif.body()
        })
        expect(page.locator("#science-status")).to_contain_text("CIF imported", timeout=90000)
        page.locator("#viewer-mode").select_option("ballstick")
        sticks = image()
        page.locator("#spacefill-plot").click()
        assert image() != sticks
        check_view("imported-cif")
        assert not errors, errors
        browser.close()


if __name__ == "__main__":
    main()
