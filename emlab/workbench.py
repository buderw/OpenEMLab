"""Local, single-user workbench. No browser is launched."""
from .__main__ import run
from .demo import STUDIES, command
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Lock
from types import SimpleNamespace
from urllib.parse import urlsplit
import argparse
import base64
import json
import mimetypes
import re
import secrets


GROUPS={
    "Layout & import":"layout buildup boardedit fabcheck cadbridge allegro odb gerber ipc_vias ipc_negative ipc_clearances ipc_extended antipads ipc rules audit schematic codesign pads",
    "Signal integrity":"osfp channels hybrid hybrid_local bank3d strobe cascade deembed escalate autopair autopair_local route network cable serial filters condition materials weave library synthesis stackup mask xtalk foil package3d amilink ami linkmargin ibispkg macromodel",
    "Power integrity":"ipc_dc board diegrid powergrid dc_batch rails circuit planes broadplane interposer copper solid dc pdn decaps regulator cosim powerchain busbar magnetics harmonic pdnedit rom powerfault defgrid",
    "Timing & memory":"timing training poweraware memory burst memorycheck scope serialrx receiver statistical buffer eye",
    "Thermal & mechanical":"laminate warpage thermobow vibration enclosure airflow duct assembly_heat component_heat ipc_heat boardheat reliability mission package cooling heatnet thermal feedback assembly3d electromotor flex heatcontrol prism mcad thermalblock rfheat",
    "Fields & RF":"wave charging rfscene scatter planarfilter touchcell particle planarwave multipole wavecell fieldwire rfarray cavity shunt fdtd pair3d layered3d wave_port port_refined port_control cutout rough_transition transition",
    "Validation & sweeps":"review campaign boardsearch corners optimize yield workflow jobqueue refine wavecheck edgecheck compare portstudy portstudy_auto portstudy_anchored portstudy_depth portstudy_joint portstudy_edges correlation"
}
CATEGORY={name:group for group,names in GROUPS.items() for name in names.split()}


def presets():
    options={}
    # These opt-in studies are too expensive for a routine demo regeneration.
    heavy=[(name,"portstudy",name,title,"Large mesh study. "+desc+" Allow several minutes.")
           for name,title,desc in [
               ("portstudy_auto","Automatic via refinement","Alternate XY and depth until the checks pass."),
               ("portstudy_anchored","Anchored via convergence","Check three in-plane refinements."),
               ("portstudy_depth","Via depth refinement","Subdivide each dielectric at fixed XY pitch."),
               ("portstudy_joint","Via volume convergence","Check changes in pitch and dielectric depth.")]]
    heavy.append(("hybrid_local","osfp","hybrid_local","Eight-pair via convergence",
                  "Check all eight lanes, both directions and the combined channel after local refinement."))
    heavy.append(("autopair_local","autopair","autopair_local","Hybrid route with via refinement",
                  "Refine each via window and verify three successive changes before cascading."))
    for folder,kind,src,title,desc in [*STUDIES,*heavy]:
        if folder in ("flight","trained","multiport"):
            continue
        path=Path(command(folder,kind,src)[1])
        spec={} if kind=="network" else json.loads(path.read_text(encoding="utf-8-sig"))
        options[folder]=dict(kind=kind,title=title,description=desc,spec=spec,group=CATEGORY.get(folder,"Other"))
    return options


def validate_files(obj):
    if isinstance(obj,list):
        for item in obj:
            validate_files(item)
    if isinstance(obj,dict):
        for key,value in obj.items():
            if key in ("board","file","pair_file") and not (key=="board" and isinstance(value,dict)):
                if not isinstance(value,str) or ":" in value or value.startswith(("/","\\")):
                    raise ValueError("Use a project-relative file.")
                path=Path(value).resolve()
                if not any(path.is_relative_to(Path(folder).resolve()) for folder in ("runs","examples")):
                    raise ValueError("Files must be in runs or examples.")
                if not re.fullmatch(r"[.](s[0-9]+p|ts|csv|asc|def|mat|step|stp|iges|igs|dxf|gds|gdsii|gbr|drl|xln|cir|xml|ibs|json|zip|tar|tgz|gz|kicad_pcb)",path.suffix.lower()) or not path.is_file():
                    raise ValueError("Missing or unsupported input. Generate examples with python -m emlab.demo first.")
            validate_files(value)


def study(payload, options, root):
    kind=options[payload["preset"]]["kind"]
    folder=root/secrets.token_hex(8)
    folder.mkdir(parents=True)
    spec=payload["spec"]
    if not isinstance(spec,dict):
        raise ValueError("Study settings must be a JSON object.")
    path=folder/"input.json"
    if kind=="network":
        if not payload.get("upload"):
            raise ValueError("Select a Touchstone file.")
        ext=Path(payload.get("filename","input.s4p")).suffix.lower()
        if not re.fullmatch(r"[.](s[0-9]+p|ts)",ext):
            raise ValueError("Expected .sNp or .ts")
        path=folder/("input"+ext)
        path.write_text(payload["upload"],encoding="utf-8")
    else:
        uploaded_key=None
        if kind in ("layout","board","audit","route","autopair","solid","cutout","rules","planes","fabcheck","planarwave","pdnedit","assembly3d") and payload.get("upload"):
            uploaded_key="board"
            if isinstance(spec.get("board"),dict):
                if spec["board"].get("format")!="ipc" or not payload.get("filename","").lower().endswith(".xml"):
                    raise ValueError("Use an IPC-2581 XML file for inline board upload.")
                validate_files({k:v for k,v in spec["board"].items() if k!="file"})
                board=folder/"input.xml"
                spec["board"]["file"]=str(board)
            else:
                board=folder/"input.kicad_pcb"
                spec[uploaded_key]=str(board)
            board.write_text(payload["upload"],encoding="utf-8")
        if kind=="odb" and payload.get("upload"):
            name=payload["filename"].lower()
            suffix=next((s for s in (".zip",".tar.gz",".tgz",".tar") if name.endswith(s)),None)
            if not suffix:
                raise ValueError("Use an ODB++ ZIP or TAR archive.")
            source=folder/("source"+suffix)
            source.write_bytes(base64.b64decode(payload["upload"],validate=True))
            uploaded_key="file"
            spec["file"]=str(source)
        if kind in ("ibis","ipc","allegro","circuit","macromodel","condition","defgrid","pads","mcad") and payload.get("upload"):
            suffix=Path(payload.get("filename","")).suffix.lower()
            required={"allegro":".csv","ibis":".ibs","ipc":".xml","circuit":".cir"}.get(kind)
            if kind in ("defgrid","pads","mcad"):
                allowed={"defgrid":(".def",),"pads":(".asc",),"mcad":(".step",".stp",".iges",".igs")}
                if suffix not in allowed[kind]:
                    raise ValueError("Unexpected file format.")
                required=suffix
            if required and suffix!=required:
                raise ValueError("Expected "+required)
            if not required and not re.fullmatch(r"[.](s[0-9]+p|ts)",suffix):
                raise ValueError("Expected a Touchstone file.")
            source=folder/("source"+suffix)
            source.write_text(payload["upload"],encoding="utf8")
            uploaded_key="file"
            spec[uploaded_key]=str(source)
            if kind=="circuit":
                spec.pop("devices",None)
        if kind=="osfp":
            for key,kind_to_replace in (("pcb","kicad"),("conn","demo_connector"),("ref",None)):
                if key not in payload:
                    continue
                upload=payload[key]
                suffix=Path(upload["name"]).suffix.lower()
                pattern=r"[.]kicad_pcb" if key=="pcb" else r"[.](s[0-9]+p|ts)"
                if not re.fullmatch(pattern,suffix):
                    raise ValueError("Unexpected input extension for "+key)
                source=(folder/(key+suffix)).resolve().relative_to(Path.cwd().resolve())
                source.write_text(upload["text"],encoding="utf8")
                mapped=dict(file=str(source),order=upload.get("order"))
                if key=="ref":
                    spec["reference"]=mapped
                    continue
                targets=[s for s in spec["sections"] if s["type"]==kind_to_replace or (key=="pcb" and s["type"] in ("cutout","hybrid"))]
                if len(targets)!=1:
                    if key=="conn" and not targets and all(s["type"] in ("kicad","bundle","cutout","hybrid") for s in spec["sections"]):
                        spec["sections"].append(dict(type="touchstone",**mapped))
                        continue
                    raise ValueError("Upload requires exactly one "+kind_to_replace+" section.")
                if key=="pcb":
                    targets[0]["board"]=str(source)
                else:
                    targets[0].clear()
                    targets[0].update(type="touchstone",**mapped)
        maps={}
        if kind=="solid":
            for key in ("power_map","film_map"):
                if key in payload:
                    if not isinstance(payload[key],str) or "laminate" not in spec.get("thermal",{}):
                        raise ValueError("Map uploads require a laminate solid study.")
                    target=folder/(key+".csv")
                    target.write_text(payload[key],encoding="utf8")
                    maps[key]={"file":str(target)}
                    spec["thermal"].pop(key,None)
        validate_files({k:v for k,v in spec.items() if k!=uploaded_key})
        if maps:
            spec["thermal"].update(maps)
        if kind=="correlation" and payload.get("channels"):
            channels=payload["channels"]
            if len(spec["cases"])!=1 or set(channels)!={"reference","simulation"}:
                raise ValueError("Upload both channels for a single case.")
            case=spec["cases"][0]
            if payload.get("provenance_checked") is not True:
                raise ValueError("Verify reference type, source, stackup, reference planes and port orders first.")
            for label,item in channels.items():
                suffix=Path(item["name"]).suffix.lower()
                if not re.fullmatch(r"[.](s[0-9]+p|ts)",suffix):
                    raise ValueError("Expected two Touchstone networks.")
                target=folder/(label+suffix)
                target.write_bytes(base64.b64decode(item["base64"],validate=True))
                case[label]["file"]=str(target)
        path.write_text(json.dumps(spec,indent=2,allow_nan=False),encoding="utf-8")
    order=payload.get("order") if kind=="network" else None
    def number(k):
        return float(payload[k]) if payload.get(k) not in ("",None) else None
    run(SimpleNamespace(study=kind,input=path,out=folder,pdf=bool(payload.get("pdf")),fields=True,order=order,
                        rate=number("rate"),tdr_ps=number("rise"),max_il=number("max_il"),
                        min_rl=number("min_rl"),z0=number("z0") if kind=="network" else None))
    summary=json.loads((folder/"summary.json").read_text(encoding="utf8"))
    entry=dict(id=folder.name,preset=payload["preset"],timestamp=(folder/"summary.json").stat().st_mtime,
               headline=summary.get("headline",""),warning_count=len(summary.get("warnings",[])),
               files=sorted(p.name for p in folder.iterdir() if p.is_file()))
    (folder/"job.json").write_text(json.dumps(entry),encoding="utf8")
    return entry


def recent(root):
    jobs=[]
    for path in root.glob("*/job.json"):
        if not re.fullmatch("[a-f0-9]{16}",path.parent.name):
            continue
        try:
            record=json.loads(path.read_text(encoding="utf8"))
            if (record["id"]==path.parent.name and (path.parent/"report.html").is_file()
                    and isinstance(record["timestamp"],(float,int))):
                jobs.append(record)
        except (OSError,ValueError,KeyError,TypeError):
            continue
    return sorted(jobs,key=lambda job:job["timestamp"],reverse=True)[:100]


class Handler(BaseHTTPRequestHandler):
    def send(self,code,body,mime="application/json"):
        if isinstance(body,dict):
            body=json.dumps(body).encode()
        self.send_response(code)
        self.send_header("Content-Type",mime)
        self.send_header("X-Content-Type-Options","nosniff")
        self.send_header("Cache-Control","no-store")
        self.send_header("Content-Length",str(len(body)))
        self.end_headers()
        try:
            self.wfile.write(body)
        except ConnectionError:
            # The browser can cancel a report download when a new run starts.
            return

    def authorized(self):
        return self.headers.get("Host")==self.server.address_text

    def do_GET(self):
        if not self.authorized():
            return self.send(403,{})
        path=urlsplit(self.path).path
        if path=="/":
            return self.send(200,Path(__file__).with_name("workbench.html").read_bytes(),"text/html; charset=utf-8")
        if path=="/history":
            if self.headers.get("X-Study-Token")!=self.server.token:
                return self.send(403,{})
            return self.send(200,{"jobs":recent(self.server.root)})
        if path in ("/studio.css","/studio.js"):
            mime="text/css" if path.endswith("css") else "text/javascript"
            return self.send(200,Path(__file__).with_name(path[1:]).read_bytes(),mime+"; charset=utf-8")
        if path=="/presets":
            return self.send(200,{"token":self.server.token,"options":self.server.options})
        if re.fullmatch(r"/jobs/[a-f0-9]{16}/[a-zA-Z0-9_-]+(?:[.][a-zA-Z0-9_-]+)*[.](html|pdf|csv|docx|sqlite|jsonl|cir|svg|ibs|xml|json|s[0-9]+p|ts|kicad_pcb|kicad_dru|geojson|mat|pkg|vtu|igs|iges|step|stp|asc|def|zip|tgz|gz|tar|gbr)",path,re.I):
            target=self.server.root/path[6:]
            if target.is_file():
                return self.send(200,target.read_bytes(),mimetypes.guess_type(target.name)[0] or "application/octet-stream")
        self.send(404,{})

    def do_POST(self):
        if (not self.authorized() or self.path!="/run" or
                self.headers.get("X-Study-Token")!=self.server.token):
            return self.send(403,{})
        if not self.server.lock.acquire(False):
            return self.send(409,{"error":"Another study is running."})
        try:
            size=int(self.headers.get("Content-Length","0"))
            if not 0<size<=32*1024**2:
                raise ValueError("Request exceeds the 32 MiB workbench limit.")
            payload=json.loads(self.rfile.read(size))
            response=study(payload,self.server.options,self.server.root)
        except Exception as exc:
            return self.send(400,{"error":str(exc)})
        finally:
            self.server.lock.release()
        self.send(200,response)


def server(port=8765,root=Path("runs/jobs")):
    options=presets()
    http=ThreadingHTTPServer(("127.0.0.1",port),Handler)
    http.address_text="127.0.0.1:"+str(http.server_port)
    http.token=secrets.token_hex(20)
    http.lock=Lock()
    http.options=options
    http.root=root
    return http


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--port",type=int,default=8765)
    with server(parser.parse_args().port) as http:
        print("Open http://"+http.address_text+" to run local studies. Ctrl+C stops the workbench.",flush=True)
        try:
            http.serve_forever()
        except KeyboardInterrupt:
            pass
