"""Headless end-to-end check. Run after python -m emlab.demo from project root."""
from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Thread
from urllib.request import Request, urlopen
from urllib.error import HTTPError
from emlab.workbench import server


def main():
    with TemporaryDirectory(dir="runs") as folder, server(0,Path(folder)) as http:
        thread=Thread(target=http.serve_forever,daemon=True)
        thread.start()
        url="http://"+http.address_text
        try:
            conf=json.load(urlopen(url+"/presets"))
            for name,opt in conf["options"].items():
                data=dict(preset=name,spec=opt["spec"],rate=6400,
                          rise=None if opt["kind"] in ("network","autopair","cutout","pair3d") else 80)
                if opt["kind"]=="network":
                    data.update(upload=Path("examples/multiport.s8p").read_text(),filename="sample.s8p",order=[1,3,5,7])
                elif opt["kind"] in ("ibis","ipc","condition","macromodel"):
                    source=Path(opt["spec"]["file"])
                    data.update(upload=source.read_text(encoding="utf8"),filename=source.name)
                try:
                    request=Request(url+"/run",data=json.dumps(data).encode(),headers={"X-Study-Token":conf["token"]})
                    with redirect_stdout(StringIO()):
                        r=json.load(urlopen(request))
                    base=url+"/jobs/"+r["id"]+"/"
                    assert b"html" in urlopen(base+"report.html").read()
                    assert json.load(urlopen(base+"summary.json"))
                    print("OK",name,flush=True)
                except HTTPError as exc:
                    raise AssertionError((name,exc.read())) from exc
        finally:
            http.shutdown()
            thread.join()


if __name__=="__main__":
    main()
