"""Exercise the 2D → periodic 3D → linker change path in a running desktop app."""
import argparse
import json
import time
from pathlib import Path
from xml.etree import ElementTree
from playwright.sync_api import expect, sync_playwright
from rdkit import Chem


def check_planar_viewer_extent(page, wait, screenshot):
    """Grow the default hcb drawing in 3D, including overlapping layer requests."""
    extent_2d = page.locator('#extent-options')
    expect(extent_2d).to_have_value('1', timeout=90000)
    page.locator('#open-science').click()
    pores = page.locator('#viewer-pore-count')
    layers = page.locator('#viewer-layer-count')
    expect(pores).to_have_text('1', timeout=90000)
    expect(layers).to_have_text('2')
    wait('COFdrawScience.viewer.atoms.length && new Set(COFdrawScience.viewer.atoms.map(a=>a.layer)).size===2')
    toolbar = page.locator('#viewer-extent').bounding_box()
    canvas = page.locator('#structure-canvas')
    assert toolbar['y'] + toolbar['height'] <= canvas.bounding_box()['y'] + 1

    # Preserve a user-selected view rather than just checking the default camera.
    canvas.dispatch_event('wheel', {'deltaY': -120})
    camera_state = '[COFdrawScience.viewer.theta, COFdrawScience.viewer.phi, COFdrawScience.viewer.zoom]'
    camera = page.evaluate(camera_state)
    original_model = page.evaluate('COFdrawScience.viewer.atoms.map(a=>[a.element,a.x,a.y,a.z])')
    expect(page.locator('#viewer-pore-less')).to_be_disabled()
    page.locator('#viewer-pore-more').click()
    wait(f'COFdrawScience.viewer.atoms.length > {len(original_model)}')
    assert int(pores.inner_text()) > 1
    double_layer_sites = page.evaluate('COFdrawScience.viewer.atoms.length')
    page.locator('#viewer-layer-less').click()
    expect(layers).to_have_text('1')
    wait('new Set(COFdrawScience.viewer.atoms.map(a=>a.layer)).size===1')
    expect(page.locator('#viewer-layer-less')).to_be_disabled()
    single_layer_sites = page.evaluate('COFdrawScience.viewer.atoms.length')
    assert single_layer_sites * 2 == double_layer_sites

    page.locator('#viewer-layer-more').evaluate('button=>{button.click();button.click()}')
    expect(layers).to_have_text('3',timeout=90000)
    wait(f'COFdrawScience.viewer.atoms.length==={single_layer_sites * 3}')
    assert page.evaluate('new Set(COFdrawScience.viewer.atoms.map(a=>a.layer)).size') == 3
    screenshot('hcb-two-pores-three-layers.png')
    plus = page.locator('#viewer-layer-more')
    for _ in range(3):
        plus.click()
    expect(plus).to_be_disabled()
    expect(layers).to_have_text('6')
    wait(f'COFdrawScience.viewer.atoms.length==={single_layer_sites * 6}')
    for _ in range(4):
        page.locator('#viewer-layer-less').click()
    page.locator('#viewer-pore-less').click()
    wait(f'COFdrawScience.viewer.atoms.length==={len(original_model)}')
    assert page.evaluate('COFdrawScience.viewer.atoms.map(a=>[a.element,a.x,a.y,a.z])') == original_model
    assert page.evaluate(camera_state) == camera
    page.locator('#close-science').click()
    expect(extent_2d).to_have_value('1')


def check_manual_dia_views(page, wait, screenshot):
    """Follow the drawing, exports and periodic-model actions from the actual monomer selectors."""
    page.locator('#preset-a').select_option('tfpm')
    page.locator('#preset-b').select_option('pa')
    wait("COFdrawExtent.visible && COFdrawStudio.state.recipe?.selected_template?.id==='dia_4_2' "
         "&& !COFdrawStudio.state.inputsDirty && !COFdrawStudio.state.busy")
    published = page.locator('#published-precursor-matches')
    expect(published).to_contain_text('COF-303')
    expect(published).to_be_visible()
    summary = published.locator('summary')
    expect(summary).to_contain_text('COF-303 + 1 more')
    builder = published.get_by_role('button', name='Build editable periodic model')
    expect(builder).to_be_hidden()
    summary.click()
    expect(builder).to_be_visible()
    disclosure_box = published.bounding_box()
    library_box = page.locator('#open-monomer-library').bounding_box()
    assert disclosure_box['y'] + disclosure_box['height'] <= library_box['y'] + 1
    expect(published.locator('a[href="https://doi.org/10.1126/science.aat7679"]')).to_be_visible()
    expect(published).to_contain_text('3D-IL-COF-1')
    summary.click()
    extent = page.locator('#extent-options')
    options = extent.locator('option').evaluate_all("rows=>rows.map(r=>[r.value,r.textContent])")
    assert options[:2] == [['1', 'Framework projection'], ['junction', 'Tetrahedral junction']], options
    assert all('circuit' in label.lower() for _, label in options[2:]), options
    assert extent.input_value() == '1'
    assert not page.evaluate('COFdrawCrystalDesign.active')
    def show_drawing(name):
        extent.evaluate("""async element => {
            element.blur();
            for(let parent=element;parent;parent=parent.parentElement) parent.scrollTop=0;
            window.scrollTo(0,0);
            await new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(resolve)));
        }""")
        box=extent.bounding_box()
        assert box and 0 < box['y'] < page.viewport_size['height']/2
        screenshot(name)
    def molecule():
        with page.expect_download() as out:
            page.locator('#exports').get_by_role('button',name='MOL',exact=True).click()
        return Chem.MolFromMolFile(str(out.value.path()),sanitize=False,removeHs=False)
    cage = molecule()
    show_drawing('COF-303-framework-projection.png')
    with page.expect_response(lambda r: r.url.endswith('/repeat') and
                              r.request.post_data_json.get('extent_mode')=='junction') as selected:
        extent.select_option('junction')
    assert selected.value.ok, selected.value.text()
    wait("COFdrawExtent.value==='junction' && !!COFdrawExtent.visible")
    junction = molecule()
    assert cage.GetNumAtoms() == 402 and junction.GetNumAtoms() == 65
    assert sum(atom.GetAtomicNum() == 0 for atom in junction.GetAtoms()) == 4
    assert len(Chem.GetMolFrags(junction)) == 1
    assert not page.evaluate('COFdrawCrystalDesign.active')
    expect(page.locator('#measure-pore')).to_be_disabled()
    expect(published).to_contain_text('COF-303')
    show_drawing('COF-303-tetrahedral-junction.png')
    page.locator('#open-science').click()
    wait("COFdrawScience.origin==='dia' && !document.querySelector('.science-busy')")
    assert page.evaluate('COFdrawScience.viewer.atoms.length') == cage.GetNumAtoms()
    expect(page.locator('#structure-source')).to_have_value('drawing')
    toolbar = page.locator('.viewer-toolbar')
    for name in ('Rendering', 'Space-filling plot'):
        expect(toolbar.get_by_role('button', name=name, exact=True)).to_have_count(0)
    mode = page.locator('#render-panel').get_by_role('combobox', name='3D representation')
    original = mode.input_value()
    camera = page.evaluate('[COFdrawScience.viewer.theta, COFdrawScience.viewer.phi, COFdrawScience.viewer.zoom]')
    mode.select_option('spacefill')
    expect(mode).to_have_value('spacefill')
    assert page.evaluate('COFdrawScience.viewer.atoms.length') == cage.GetNumAtoms()
    assert page.evaluate('[COFdrawScience.viewer.theta, COFdrawScience.viewer.phi, COFdrawScience.viewer.zoom]') == camera
    pores = page.locator('#viewer-pore-count')
    expect(pores).to_have_text('1')
    expect(page.locator('#viewer-pore-less')).to_be_disabled()
    expect(page.locator('#viewer-layer-control')).to_be_hidden()
    page.locator('#viewer-pore-more').click()
    wait(f'COFdrawScience.viewer.atoms.length > {cage.GetNumAtoms()}')
    expect(pores).to_have_text('2')
    screenshot('COF-303-two-cages.png')
    expect(mode).to_have_value('spacefill')
    assert page.evaluate('[COFdrawScience.viewer.theta, COFdrawScience.viewer.phi, COFdrawScience.viewer.zoom]') == camera
    page.locator('#viewer-pore-less').click()
    wait(f'COFdrawScience.viewer.atoms.length === {cage.GetNumAtoms()}')
    mode.select_option(original)
    expect(page.locator('#science-model #build-periodic-from-pair')).to_have_count(0)
    page.locator('[data-science-tab="pxrd"]').click()
    with page.expect_response('**/science/build-periodic', timeout=90000) as generated:
        page.locator('#pxrd-model-state .build-cif-from-drawing').click()
    result = generated.value.json()
    assert result['available'] and result['cell_validation']['network_dimensions'] == [3]
    wait("COFdrawScience.origin==='current-periodic' && COFdrawScience.structure?.periodic")
    expect(page.locator('#viewer-title')).to_contain_text('periodic dia')
    expect(page.locator('#structure-exports').get_by_role('button',name='CIF',exact=True)).to_be_visible()
    expect(page.locator('#calculate-pxrd')).to_be_enabled()
    page.get_by_role('tab', name='COF structure').click()
    page.locator('#show-block-topology').click()
    wait("COFdrawScience.origin==='spatial-net' && !COFdrawScience.structure")
    expect(page.locator('#build-current-cell')).to_be_visible()
    page.locator('#close-science').click()
    expect(extent).to_have_value('junction')
    assert molecule().GetNumAtoms() == junction.GetNumAtoms()
    extent.select_option('circuit')
    wait("COFdrawExtent.value==='circuit' && !!COFdrawExtent.visible")
    assert molecule().GetNumAtoms() > junction.GetNumAtoms()
    extent.select_option('1')
    wait("COFdrawExtent.value===1 && !!COFdrawExtent.visible")
    assert molecule().GetNumAtoms() == cage.GetNumAtoms()
    print(f'Manual TFPM + Pa, COF-303 literature matches, selected exports and original 3D cage verified '
          f'({cage.GetNumAtoms()} cage sites, {junction.GetNumAtoms()} junction sites).', flush=True)


def check_edited_layer_cell(page):
    """A preset edit, a second topology and a return must track the same selected pair."""
    page.locator('#combination-search').fill('Azo-COF')
    page.locator('#combination-suggestions [role=option]').filter(has_text='Azo-COF (Wang 2022)').first.click()

    def ready(a, b, net):
        page.wait_for_function("""([a,b,net])=>{
            const s=COFdrawStudio.state;
            return !s.busy&&!s.inputsDirty&&!s.dirty&&s.recipe?.selected_template?.id===net
                &&document.querySelector('#preset-a').value===a&&document.querySelector('#preset-b').value===b;
        }""", arg=[a, b, net])

    ready('tfppy', 'azoda', 'sql_4_2')
    page.locator('#preset-b').select_option('tapt')
    hashes = []
    for a, net, sites in [('tfppy', 'mtf_4_3', 366), ('tfb', 'hcb_3_3', 54),
                          ('tfppy', 'mtf_4_3', 366), ('tfppy', 'tbo_4_3', 732)]:
        if page.locator('#preset-a').input_value() != a:
            page.locator('#preset-a').select_option(a)
        if net == 'tbo_4_3':
            page.locator('#template').select_option(net)
        ready(a, 'tapt', net)
        page.locator('#open-science').click()
        page.wait_for_function("n=>COFdrawScience.origin==='current-periodic'&&COFdrawScience.structure?.atoms?.length===n", arg=sites)
        with page.expect_download() as download:
            page.locator('#structure-exports').get_by_role('button', name='CIF', exact=True).click()
        # Use the same importer a chemist would use to reopen this download.
        cif = download.value.path().read_text(encoding='utf8')
        reopened = page.request.post(page.url.rstrip('/')+'/api/drawing/science/model', data={'cif_text':cif,'repeats':[1,1,1]})
        assert reopened.ok and len(reopened.json()['structure']['atoms']) == sites
        page.locator('[data-science-tab="pxrd"]').click()
        if net == 'tbo_4_3':
            expect(page.locator('#compare-pxrd-stacks')).to_be_disabled()
        with page.expect_response('**/api/drawing/science/pxrd') as scan:
            page.locator('#calculate-pxrd').click()
        result = scan.value.json()
        assert scan.value.ok and result['peak_count'] > 0
        hashes.append(result['structure_sha256'])
        page.locator('#close-science').click()
    assert hashes[0] == hashes[2] and len(set(hashes)) == 3


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--base-url", required=True)
    parser.add_argument("--screenshots", type=Path)
    args = parser.parse_args()
    with sync_playwright() as p:
        chrome = Path(r"C:\Program Files\Google\Chrome\Application\chrome.exe")
        if not chrome.is_file():
            chrome = Path("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome")
        browser = p.chromium.launch(executable_path=str(chrome) if chrome.is_file() else None)
        page = browser.new_page(viewport={"width": 1440, "height": 930})
        errors = []
        calls = []
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.on("request",lambda req: calls.append((req.url.rsplit('/',1)[-1],req.post_data_json))
                if req.method=='POST' and '/api/drawing/science/' in req.url else None)
        page.set_default_timeout(90000)
        def wait_for(expression):
            deadline=time.monotonic()+85
            while not page.evaluate(expression):
                if time.monotonic()>deadline:
                    raise AssertionError((expression,page.locator("#drawing-summary").inner_text(), errors))
                page.wait_for_timeout(100)
        page.goto(args.base_url)
        wait_for("document.querySelector('#cof-preset option[value=\u0022crystal:cof-300-c5\u0022]') !== null")
        assert page.locator('#crystal-template option[value="curated-07011N3"]').count()==1
        wait_for("!document.getElementById('cof-preset').disabled")

        def ready():
            wait_for("window.COFdrawCrystalDesign?.visible && document.getElementById('framework-image').naturalWidth > 0")
            assert page.locator("#science-dialog").is_hidden()

        def screenshot(name):
            if args.screenshots:
                args.screenshots.mkdir(parents=True, exist_ok=True)
                page.screenshot(path=str(args.screenshots / name))

        check_planar_viewer_extent(page, wait_for, screenshot)
        check_manual_dia_views(page, wait_for, screenshot)
        check_edited_layer_cell(page)

        catalog=page.request.get(args.base_url.rstrip('/')+'/api/drawing/science/library').json()
        entries={row['id']:row for group in ['templates','linker_models','curated_models','reported_models','starter_designs'] for row in catalog.get(group,[])}
        presets=page.locator('#cof-preset option[value^="crystal:"]').evaluate_all("(os)=>os.map(o=>o.value)")
        presets=[s for s in presets if s not in ('crystal:custom-dia','crystal:cof-300-c5')]+['crystal:cof-300-c5']
        generated=references=0
        for preset in presets:
            start=len(calls)
            page.select_option("#cof-preset",preset)
            ready()
            starter=entries[preset.split(':',1)[1]].get('starter',{})
            if starter.get('kind')=='reference':
                assert [(name,p['template_id']) for name,p in calls[start:] if name=='model']==[('model',preset.split(':',1)[1])]
                assert page.evaluate("COFdrawCrystalDesign.report.structure.periodic")
                reaction=page.evaluate("COFdrawCrystalDesign.referenceReaction()")
                assert len(reaction['feeds'])==len(starter['monomer_ids']) and reaction['linkage']==starter['linkage']
                arrow=page.locator('.canvas-panel .scheme-toggle')
                assert arrow.is_enabled()
                if preset=='crystal:curated-07013N3':
                    page.select_option('#extent-options','junction_partner')
                    wait_for("COFdrawCrystalDesign.visible?.extent==='junction_partner'")
                    assert 'Triangular junction' in page.locator('#drawing-summary').inner_text()
                    page.select_option('#extent-options','3')
                    wait_for("COFdrawCrystalDesign.visible?.count===3")
                    screenshot('COF-108-three-connected-circuits.png')
                    arrow.click()
                    wait_for("COFdrawScheme.composed && document.querySelector('.reaction-figure')?.naturalWidth>0")
                    arrow.click()
                references+=1
            else:
                builds=[p for name,p in calls[start:] if name in ('build-dia','build-reticular')]
                assert len(builds)==1 and not any(name=='model' for name,_ in calls[start:]),(preset,calls[start:])
                assert [builds[0]['monomer_'+b] for b in ('a','b')]==[page.locator('#smiles-'+b).input_value() for b in ('a','b')]
                assert page.evaluate("COFdrawCrystalDesign.report.structure.provenance.kind==='monomer_dia_design'")
                assert page.locator('#crystal-drawing-view option',has_text='Chemical drawing + periodic network').count()==1
                if preset=='crystal:starter-cof-303':
                    picker=page.locator('#extent-options')
                    views=picker.locator('option').evaluate_all("rows=>rows.map(r=>r.value)")
                    assert views[:3]==['projection','junction','1'],views
                    assert picker.input_value()=='projection'
                    assert page.evaluate("COFdrawCrystalDesign.visible.extent==='projection' && !!COFdrawCrystalDesign.report.chemical_cage_svg")
                    report_id=page.evaluate('COFdrawCrystalDesign.report.report_id')
                    for selection,kind in [('junction','junction'),('1','circuit'),('projection','projection')]:
                        picker.select_option(selection)
                        wait_for(f"COFdrawCrystalDesign.visible?.extent==='{kind}'")
                        assert page.evaluate('COFdrawCrystalDesign.report.report_id')==report_id
                    picker.select_option('junction')
                    wait_for("COFdrawCrystalDesign.visible?.extent==='junction'")
                    with page.expect_download() as saved:
                        page.click('#save-project')
                    project_file = saved.value.path()
                    document = json.loads(project_file.read_text())
                    assert document['framework_extent'] == 'junction'
                    picker.select_option('projection')
                    wait_for("COFdrawCrystalDesign.visible?.extent==='projection'")
                    page.set_input_files('#project-file',{'name':'cof-303.json','mimeType':'application/json','buffer':project_file.read_bytes()})
                    wait_for("COFdrawCrystalDesign.visible?.extent==='junction'")
                    assert picker.input_value() == 'junction'
                generated+=1
            print(preset, 'ready',flush=True)
            page.click('#open-science')
            assert page.evaluate("COFdrawScience.structure===COFdrawCrystalDesign.report.structure")
            assert page.evaluate("COFdrawScience.viewer.atoms.length>=COFdrawScience.structure.atoms.length")
            if preset=='crystal:starter-cof-303':
                scene = page.locator('#crystal-scene')
                with page.expect_response(lambda r:r.url.endswith('/pore-view') and r.ok) as single:
                    scene.select_option(label='Connected cages')
                one = len(single.value.json()['viewer']['atoms'])
                wait_for(f'COFdrawScience.viewer.atoms.length === {one}')
                expect(page.locator('#viewer-layer-control')).to_be_hidden()
                page.locator('#viewer-pore-more').click()
                wait_for(f'COFdrawScience.viewer.atoms.length > {one}')
                expect(page.locator('#viewer-pore-count')).to_have_text('2')
            if starter.get('kind')=='reference':
                page.check('#crystal-topology')
                assert page.evaluate("COFdrawScience.viewer.model.spatial_guides.length>0")
                if preset=='crystal:curated-07013N3':screenshot('COF-108-periodic-topology.png')
                page.uncheck('#crystal-topology')
            page.click('#close-science')
            if preset=='crystal:starter-cof-303':
                expect(page.locator('#extent-options')).to_have_value('junction')
            if starter.get('kind')!='reference':
                assert not any(name=='model' for name,_ in calls[start:]),(preset,calls[start:])
        print(f'{generated} editable designs and {references} reported CIFs on the shared canvas.',flush=True)
        assert page.locator("#crystal-drawing-view").input_value()=="Framework drawing"
        page.click('#zoom-in')
        assert page.locator('#zoom-label').inner_text()=='125%'
        page.click('#zoom-fit')
        assert page.locator('#zoom-label').inner_text()=='100%'
        page.click('#random-style')
        assert page.evaluate("COFdrawStudio.state.style!=='reticular_depth'")
        page.click('#measure-pore')
        assert page.locator('#science-dialog').is_hidden()
        wait_for("COFdrawCrystalDesign.visible?.text.includes('Periodic cavity (LCD)')")
        page.click('#measure-pore')
        page.select_option('#extent-options','junction')
        wait_for("COFdrawCrystalDesign.visible?.extent==='junction'")
        page.locator('#appearance-options summary').first.click()
        page.click('#style-list [data-style="reticular_blocks"]')
        wait_for("COFdrawCrystalDesign.visible?.text.includes('data-drawing-style=\\\"reticular_blocks\\\"')")
        with page.expect_download() as faded:
            page.locator('#exports').get_by_role('button',name='SVG',exact=True).click()
        drawing=ElementTree.parse(faded.value.path()).getroot()
        marks=[float(n.attrib['opacity']) for n in drawing.findall('.//{*}g') if 'data-depth' in n.attrib]
        assert .59<=min(marks)<.7 and max(marks)>.95
        screenshot('COF-300-depth-drawing.png')
        page.click('.canvas-panel .scheme-toggle')
        for n in [1,2,3]:
            page.select_option('#extent-options',str(n))
            wait_for(f"COFdrawCrystalDesign.visible?.count==={n}")
            page.wait_for_selector('#canvas-sheet .reaction-figure')
            with page.expect_download() as saved:
                page.locator('#exports').get_by_role('button',name='SVG',exact=True).click()
            root=ElementTree.parse(saved.value.path()).getroot()
            framework=root.find(".//*[@data-part='framework']")
            assert framework is not None and framework.get('preserveAspectRatio')=='xMidYMid meet'
            assert float(framework.get('width'))>0 and float(framework.get('height'))>0
        if page.locator('#appearance-options').evaluate('el=>el.open'):page.locator('#appearance-options > summary').click()
        screenshot('COF-300-three-circuit-scheme.png')
        page.click('.canvas-panel .scheme-toggle')
        assert page.locator('#card-a').is_visible() and page.locator('#card-b').is_visible()
        assert page.locator('#preset-a').input_value()=='tapm' and page.locator('#preset-b').input_value()=='ta'
        screenshot("COF-300-drawing.png")
        if not page.locator('#appearance-options').evaluate('el=>el.open'):page.click('#appearance-options > summary')
        page.select_option('#crystal-drawing-view','Chemical drawing + periodic network')
        wait_for("COFdrawCrystalDesign.visible?.label==='Chemical drawing + periodic network'")
        page.click('#appearance-options > summary')
        with page.expect_download() as download:
            page.locator('#exports').get_by_role('button',name='SVG',exact=True).click()
        svg=ElementTree.parse(download.value.path()).getroot()
        network=svg.find(".//*[@data-view='periodic-network']")
        assert int(network.attrib['data-source-sites'])*8==int(network.attrib['data-displayed-sites'])
        assert len(network)>16 and svg.find('{http://www.w3.org/2000/svg}svg') is not None
        screenshot('COF-300-drawing-and-network.png')
        page.click("#open-science")
        wait_for("COFdrawScience.structure?.provenance?.kind==='monomer_dia_design'")
        assert page.locator("#structure-canvas").is_visible()
        assert page.locator("#crystal-scene").input_value()=="cell"
        page.check('#crystal-topology')
        assert page.evaluate("COFdrawScience.viewer.model.spatial_guides.length>20")
        screenshot('COF-300-full-topology.png')
        before=page.evaluate("COFdrawScience.viewer.theta")
        box=page.locator("#structure-canvas").bounding_box()
        x,y=box["x"]+.5*box["width"],box["y"]+.45*box["height"]
        page.mouse.move(x,y); page.mouse.down(); page.mouse.move(x+60,y+25,steps=5); page.mouse.up()
        assert page.evaluate("COFdrawScience.viewer.theta")!=before
        for scene in ['blockA','blockB','blocknet','block_overlay','cage_overlay']:
            page.select_option('#crystal-scene',scene)
            assert page.evaluate("COFdrawScience.viewer.atoms.length>0 && COFdrawScience.structure===COFdrawCrystalDesign.report.structure"),scene
            assert page.evaluate("COFdrawScience.viewer.model.illustration"),scene
        page.select_option('#crystal-scene','cell')
        for mode in ['spacefill','halfspace','ballstick']:
            page.select_option('#viewer-mode',mode)
            assert page.evaluate("COFdrawScience.viewer.atoms.length>0 && COFdrawScience.structure===COFdrawCrystalDesign.report.structure")
        page.select_option('#crystal-scene','pores')
        wait_for("document.getElementById('map-status').textContent.includes('Mapped across')")
        assert page.locator('#pore-visible').is_checked()
        print('Generated-cell scenes verified: A, B, block net, two overlays, CPK, half space filling, and computed pore surface.',flush=True)
        page.click("#close-science")
        page.click("#compare-crystal-reference")
        wait_for("COFdrawScience.structure?.provenance?.template==='cof-300-c5'")
        assert any(name=='model' for name,_ in calls)
        page.click("#crystal-interpenetration")
        assert page.locator('#crystal-scene').input_value()=='spotlight'
        page.select_option("#crystal-net-index",index=1)
        assert page.evaluate("COFdrawScience.viewer.model.highlightNetwork")==1
        screenshot("COF-300-network.png")
        page.click("#close-science")
        ready()
        page.select_option("#crystal-linker","design-dia-dmta")
        ready()
        assert page.locator('#preset-b').input_value()=='dmtp'
        assert page.evaluate("COFdrawCrystalDesign.report.structure.provenance.kind==='monomer_dia_design'")
        screenshot("TAPM-DMTA-drawing.png")
        page.click("#open-science")
        assert page.evaluate("COFdrawScience.structure===COFdrawCrystalDesign.report.structure")
        assert page.evaluate("COFdrawScience.viewer.model.periodic")
        screenshot("TAPM-DMTA-cell.png")
        if not page.locator('#display-settings').evaluate('(panel) => panel.open'):
            page.click('#display-settings > summary')
        page.select_option('#display-a','1')
        wait_for("COFdrawScience.viewer.atoms.length===4*COFdrawScience.structure.atoms.length")
        page.select_option('#crystal-scene','blockA')
        page.click('#close-science')
        page.click('#open-science')
        assert page.locator('#display-a').input_value()=='1' and page.locator('#crystal-scene').input_value()=='blockA'
        page.click("#close-science")
        page.select_option("#preset-b","ta")
        ready()
        assert page.evaluate("COFdrawCrystalDesign.report.structure.provenance.kind==='monomer_dia_design'")
        assert page.locator("#cof-preset").input_value()=="crystal:custom-dia"
        page.select_option('#reticular-net','lon')
        ready()
        assert page.evaluate("COFdrawCrystalDesign.report.structure.provenance.net==='lon' && COFdrawCrystalDesign.report.cell_validation.junction_coordination_sequence[2]===25")
        assert page.locator('#crystal-drawing-view').input_value()=='Chemical drawing + periodic network'
        screenshot('lon-drawing-and-network.png')
        page.select_option('#dia-net-count','3')
        ready()
        assert page.evaluate("COFdrawCrystalDesign.report.structure.provenance.network_count===3")
        print('Custom lon drawing and three independent periodic networks verified.',flush=True)
        page.click("#open-science")
        assert page.evaluate("COFdrawScience.structure===COFdrawCrystalDesign.report.structure")
        page.click('#crystal-interpenetration')
        page.select_option('#crystal-build-nets','1')
        wait_for("COFdrawScience.structure?.provenance?.network_count===1 && COFdrawScience.structure===COFdrawCrystalDesign.report?.structure")
        assert page.locator('#crystal-scene').input_value()=='cell'
        page.click('#crystal-interpenetration')
        page.select_option('#crystal-build-nets','3')
        wait_for("COFdrawScience.structure?.provenance?.network_count===3 && COFdrawScience.structure===COFdrawCrystalDesign.report?.structure")
        assert page.locator('#crystal-scene').input_value()=='spotlight'
        page.click("#close-science")
        page.fill("#smiles-b","CC")
        wait_for("COFdrawCrystalDesign.report===null && !window.COFdrawCrystalDesign?.visible")
        wait_for("document.getElementById('drawing-summary').textContent.length>0 && !document.getElementById('drawing-summary').textContent.includes('Preparing')")
        assert page.locator("#framework-image").is_hidden()
        assert page.evaluate("COFdrawScience.structure===null")
        page.select_option("#cof-preset","crystal:cof-300-c5")
        ready()
        page.select_option("#crystal-linker","curated-13040N3")
        page.select_option("#crystal-linker","cof-300-c5")
        ready()
        assert page.locator('#preset-b').input_value()=='ta'
        assert page.evaluate("COFdrawCrystalDesign.report.structure.provenance.kind==='monomer_dia_design'")
        page.select_option("#crystal-linker","aryl_f")
        wait_for("COFdrawScience.structure?.provenance?.kind==='linker_design'")
        page.click('#close-science')
        ready()
        assert page.evaluate("COFdrawCrystalDesign.report.structure.provenance.kind==='monomer_dia_design'")
        page.click("#leave-crystal-design")
        assert page.locator(".canvas-panel").is_visible() and not page.evaluate("COFdrawCrystalDesign.active")
        # The optional repeated-cell view can fail independently of a successful
        # construction. Both the diagram and the primitive model remain usable.
        repeat_url='**/api/drawing/science/reports/*/view'
        page.route(repeat_url,lambda route: route.fulfill(status=503,content_type='application/json',body='{"detail":"repeat service unavailable"}'))
        page.select_option('#cof-preset','crystal:cof-300-c5')
        ready()
        assert 'Showing the source cell' in page.locator('#drawing-summary').inner_text()
        assert page.evaluate("COFdrawCrystalDesign.report.structure.provenance.kind==='monomer_dia_design'")
        page.click('#open-science')
        assert page.evaluate("COFdrawScience.viewer.atoms.length===COFdrawScience.structure.atoms.length")
        page.unroute(repeat_url)
        assert not errors,errors
        print("Passed default 2D selection, rotation, network focus, linker swap, fast reselection, aryl substitution and editor return.")
        browser.close()


if __name__=="__main__":
    main()
