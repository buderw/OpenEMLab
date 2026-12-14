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
            result=post(dict(preset="strobe",spec=conf["options"]["strobe"]["spec"],rate=6400,rise=35))
            location=url+"/jobs/"+result["id"]+"/"
            assert "channel.s4p" in result["files"]
            assert b"Differential" in urlopen(location+"report.html").read()
            uploaded=post(dict(preset="network",spec={},upload=urlopen(location+"channel.s4p").read().decode()))
            summary=json.load(urlopen(url+"/jobs/"+uploaded["id"]+"/summary.json"))
            assert summary["samples"]==401
            from pathlib import Path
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
