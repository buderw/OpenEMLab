"""Straight PADS ASCII route coupons converted to checked KiCad geometry."""
from math import dist
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from . import boardedit,report


def solve(spec,out=None):
    path=Path(spec["file"])
    if path.suffix.lower()!=".asc":
        raise ValueError("Use PADS .asc")
    lines=[s.strip() for s in path.read_text(encoding="utf-8-sig").splitlines()
           if s.strip() and not s.strip().startswith("*REMARK*")]
    head=re.fullmatch(r"!PADS-POWERPCB-V[0-9.]+-(MILS|METRIC|BASIC)!.*",lines[0] if lines else "")
    if not head or lines[-1]!="*END*" or not lines[1].startswith("*ROUTE*"):
        raise ValueError("Export only a PADS ROUTE section with 30-layer header and END.")
    unit=head[1]
    scale={"MILS":.0254,"METRIC":1.,"BASIC":1/1500000}[unit]
    ox,oy=spec.get("origin_mm",[0,0])
    height=spec["create"]["size_mm"][1]
    operations=[]
    lengths={}
    pins={}
    net=None
    start=None
    active=False
    for line in lines[2:-1]:
        parts=line.split()
        if parts[0]=="*SIGNAL*":
            if (len(parts)<2 or parts[1] in lengths or active or
                    (net and not lengths[net])):
                raise ValueError("Empty, repeated or incomplete route")
            net=parts[1]
            lengths[net]=0.
            pins[net]=[]
        elif net and len(parts)>=2 and all(re.fullmatch(r"[A-Za-z_][\w-]*\.[\w-]+",p) for p in parts[:2]):
            if active:
                raise ValueError("Missing route geometry")
            active=True
            pins[net].append(parts[:2])
        elif active and len(parts)==5:
            x,y,layer,width,flag=parts
            if int(flag)!=0:
                raise ValueError("Only plain straight coordinates with zero flags are supported")
            xy=[float(x)*scale-ox,height-(float(y)*scale-oy)]
            if start is not None:
                if layer not in (previous,"65","31"):
                    raise ValueError("Layer transitions need a via model")
                operations.append(dict(op="route",net=net,layer=spec["layer_map"][previous],
                                       width_mm=w,points_mm=[start,xy]))
                lengths[net]+=dist(start,xy)
            if layer in ("65","31"):
                if start is None:
                    raise ValueError("End without start")
                active=False
                start=None
            else:
                if layer=="0" or layer not in spec["layer_map"]:
                    raise ValueError("Unrouted or unmapped layer")
                start,previous,w=xy,layer,float(width)*scale
        else:
            raise ValueError("Unsupported PADS route record")
    if active or not net or not lengths[net]:
        raise ValueError("Incomplete route")
    setup=dict(create=dict(spec["create"],nets=list(lengths)),operations=operations,
               clearance_mm=spec["clearance_mm"])
    with TemporaryDirectory() as tmp:
        result=boardedit.solve(setup,tmp if out else None)
        result.update(units=unit,length_mm=lengths,pin_pairs=pins,assumptions=spec)
        result["warnings"].append("Route copper only. Outline and stack supplied separately. Pins are labels without pads.")
        if out:
            target=Path(out)
            target.mkdir(exist_ok=True,parents=True)
            (target/"imported.kicad_pcb").write_bytes((Path(tmp)/"edited.kicad_pcb").read_bytes())
            report.render(target/"report.html","PADS ASCII route import",result,[])
    return result
