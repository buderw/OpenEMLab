"""Optional headless import, selection, study and PDF check after emlab.demo."""
import json
import threading
from pathlib import Path
from playwright.sync_api import sync_playwright, Error
from emlab.workbench import server


def check():
    with server(0) as http, sync_playwright() as pw:
        threading.Thread(target=http.serve_forever,daemon=True).start()
        try:
            browser=pw.chromium.launch(headless=True)
        except Error:
            browser=pw.chromium.launch(channel="msedge",headless=True)
        try:
            page=browser.new_page(viewport=dict(width=1600,height=1050))
            page.set_default_timeout(15000)
            errors=[]
            page.on("pageerror",lambda exc:errors.append(str(exc)))
            page.goto("http://"+http.address_text)
            frame=page.frame_locator("#report")
            def run():
                page.click("#run")
                page.wait_for_function("document.getElementById('run').disabled===false")
                frame.locator("body").wait_for()
                assert page.locator('#state').inner_text().startswith("Saved"),page.locator('#state').inner_text()
            def prepare(kind):
                frame.locator("#send").click()
                page.wait_for_function("k=>document.getElementById('study').value===k",arg=kind)
                return json.loads(page.input_value("#spec"))
            for kind,src in [("odb","coupon_odb.tgz"),("allegro","allegro.csv"),("ipc_vias","ipc_vias.xml")]:
                page.select_option("#study",kind)
                page.set_input_files("#upload","examples/"+src)
                run()
                page.click("#links button")
                frame.locator("#art path").first.wait_for()
                if kind=="odb":
                    assert prepare("route")["nets"]==["DP+","DP-"]
                    run()
                elif kind=="allegro":
                    assert frame.locator("#pairs input:checked").count()==8
                    assert len(prepare("osfp")["sections"][0]["nets"])==8
                    run()
                else:
                    frame.locator("#role").select_option("sp")
                    for name in ["J1.1","J1.2","J2.1","J2.2"]:
                        frame.locator("#nets button").filter(has_text=name).click()
                    assert prepare("board")["loads"][0]["positive"]=="J2.1"
                    page.check("#pdf")
                    run()
                    pdf=page.locator('#links a[download="report.pdf"]').get_attribute("href")
                    assert page.request.get("http://"+http.address_text+pdf).body().startswith(b"%PDF")
            page.uncheck("#pdf")
            page.select_option("#study","layout")
            page.set_input_files("#upload","examples/transition.kicad_pcb")
            run()
            frame.locator("#viaFit").click()
            assert prepare("cutout")["bounds_mm"]==[3,1.1,5,3.9]
            run()
            assert "field.vtu" in page.locator("#links").inner_text()
            page.select_option("#study","layout")
            page.set_input_files("#upload","examples/transition.kicad_pcb")
            run()
            frame.locator("#kind").select_option("autopair")
            frame.locator("#kind").evaluate("() => {windowBox([1.5,.9,6.5,4.1]);update()}")
            assert prepare("autopair")["feature_margin_mm"] == .55
            run()
            assert "channel.s4p" in page.locator("#links").inner_text()
            page.select_option("#study","ipc_heat")
            page.set_input_files("#upload","examples/ipc_materials.xml")
            run()
            assert "connectivity.json" in page.locator("#links").inner_text()
            assert not errors,errors
        finally:
            browser.close()
            http.shutdown()


if __name__=="__main__":
    check()
