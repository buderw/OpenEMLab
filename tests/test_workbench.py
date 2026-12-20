import base64
import json
from pathlib import Path
from threading import Thread
from urllib.request import Request, urlopen
from urllib.error import HTTPError
import pytest
from emlab.workbench import server, validate_files


def test_http(tmp_path):
    with server(0,tmp_path) as http:
        thread=Thread(target=http.serve_forever,daemon=True)
        thread.start()
        url="http://"+http.address_text
        try:
            assert b"OpenEMLab" in urlopen(url).read()
            conf=json.load(urlopen(url+"/presets"))
            with pytest.raises(HTTPError):
                urlopen(Request(url+"/run",data=b"{}"))
            def post(data):
                req=Request(url+"/run",data=json.dumps(data).encode(),headers={"X-Study-Token":conf["token"]})
                return json.load(urlopen(req))
            assert all(opt["group"]!="Other" for opt in conf["options"].values())
            assert b"function preview" in urlopen(url+"/studio.js").read()
            assert b".tile" in urlopen(url+"/studio.css").read()
            with pytest.raises(HTTPError) as denied:
                urlopen(url+"/history")
            assert denied.value.code==403
            channels={key:dict(name=key+".s4p",base64=base64.b64encode(Path(f"examples/correlation_{key}.s4p").read_bytes()).decode())
                      for key in ("reference","simulation")}
            data=dict(preset="correlation",spec=conf["options"]["correlation"]["spec"],channels=channels)
            with pytest.raises(HTTPError):
                post(data)
            data["provenance_checked"]=True
            with pytest.raises(HTTPError):
                post(dict(data,channels={"reference":channels["reference"]}))
            job=post(data)
            req=Request(url+"/history",headers={"X-Study-Token":conf["token"]})
            assert json.load(urlopen(req))["jobs"]==[job]
            base=url+"/jobs/"+job["id"]+"/"
            for key,item in channels.items():
                assert urlopen(base+item["name"]).read()==base64.b64decode(item["base64"])
            assert b"Acceptance checks" in urlopen(base+"report.html").read()
            result=post(dict(preset="strobe",spec=conf["options"]["strobe"]["spec"],rate=6400,rise=35))
            location=url+"/jobs/"+result["id"]+"/"
            assert "channel.s4p" in result["files"]
            assert b"Differential" in urlopen(location+"report.html").read()
            uploaded=post(dict(preset="network",spec={},upload=urlopen(location+"channel.s4p").read().decode()))
            summary=json.load(urlopen(url+"/jobs/"+uploaded["id"]+"/summary.json"))
            assert summary["samples"]==401
            request=dict(preset="network",spec={},upload=Path("examples/multiport.s8p").read_text(),
                         filename="lab.s8p",z0=50,order=[1,3,5,7])
            selected=post(request)
            assert "channel.ts" in selected["files"]
            result=json.load(urlopen(url+"/jobs/"+selected["id"]+"/summary.json"))
            assert result["touchstone"]["matched_ports"]==[2,4,6,8]
            with pytest.raises(HTTPError):
                post(dict(request,order=None))
        finally:
            http.shutdown()
            thread.join(timeout=2)


def test_project_paths():
    validate_files({"joint":{"board":{"node":"Board","cte_ppm_K":16}}})
    with pytest.raises(ValueError):
        validate_files({"data":{"DQ0":{"file":"../outside.s4p"}}})
