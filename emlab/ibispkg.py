"""Export a single IBIS package model using ordered RLC matrices."""
from pathlib import Path
import re

import numpy as np
from . import package3d, report


def _value(x):
    if type(x) not in (int,float) or not 0<x<np.inf:
        raise ValueError("Use positive finite parasitics")
    return float(x)


def _text(x):
    if not isinstance(x,str) or not re.fullmatch(r"[a-zA-Z0-9_][a-zA-Z0-9_. -]{0,39}",x) or x!=x.strip():
        raise ValueError("Invalid package metadata")
    return x


def solve(spec,out=None):
    pins=spec["pins"]
    n=len(pins)
    if not 1<=n<=128:
        raise ValueError("Specify 1 to 128 package pins")
    names=[p["pin"] for p in pins]
    if (not all(isinstance(k,str) and re.fullmatch("[a-zA-Z0-9_]{1,5}",k) for k in names)
            or len({k.lower() for k in names})!=n):
        raise ValueError("Pin IDs must be unique with at most five characters")
    er=_value(spec["er"])
    if er<1:
        raise ValueError("Check permittivity")
    extracted=[]
    fields=["R_ohm","L_H","C_F"]
    for pin in pins:
        if set(pin)!={"pin","net","path"} or not 1<=len(pin["path"])<=32:
            raise ValueError("Supply one series path and net per pin")
        terms=[]
        for element in pin["path"]:
            if set(element)==set(fields):
                data=element
            else:
                data=package3d._extract(element,er,0)
            terms.append([_value(data[k]) for k in fields])
        extracted.append(dict(pin=pin["pin"],net=_text(pin["net"]),
                              **dict(zip(fields,map(float,np.sum(terms,axis=0))))))
    r,l,c=[np.diag([item[key] for item in extracted]) for key in fields]
    pairs=set()
    for link in spec.get("coupling",[]):
        a,b=link["pins"]
        i,j=names.index(a),names.index(b)
        if i==j or frozenset((i,j)) in pairs or set(link)!={"pins","mutual_F"}:
            raise ValueError("Use each capacitive pair once")
        pairs.add(frozenset((i,j)))
        v=np.eye(n)[i]-np.eye(n)[j]
        c+=_value(link["mutual_F"])*np.outer(v,v)
    lines=["[IBIS Ver] 7.2","[File Name] package.pkg","[File Rev] 1.0",
           "[Source] OpenEMLab","[Define Package Model] "+_text(spec["name"]),
           "[Manufacturer] "+_text(spec["manufacturer"]),"[OEM] "+_text(spec["oem"]),
           "[Description] Lumped package parasitics",f"[Number Of Pins] {n}","[Pin Numbers]",
           *names,"[Model Data]"]
    for kind,matrix in (("Resistance",r),("Inductance",l),("Capacitance",c)):
        if not np.isfinite(matrix).all():
            raise ValueError("Matrix overflow")
        lines.append(f"[{kind} Matrix] Full_matrix")
        for i,row in enumerate(matrix):
            lines.append(f"[Row] {i+1}")
            for start in range(i,n,3):
                lines.append(" ".join(f"{a:.12e}" for a in row[start:start+3]))
    lines.extend(["[End Model Data]","[End Package Model]","[End]"])
    result=dict(headline=f"{n} mapped package pins",pin_count=n,paths=extracted,
                capacitance_F=c.tolist(),assumptions=spec,
                warnings=["One lumped series path per pin. Geometry uses package3d local coefficients. "
                          "No mutual resistance or inductance. Capacitive coupling must be supplied separately.",
                          "Verify pin mapping with the component and run an independent IBIS checker before use."])
    if out:
        root=Path(out)
        root.mkdir(exist_ok=True,parents=True)
        (root/"package.pkg").write_text("\n".join(lines)+"\n",encoding="ascii")
        charts=[dict(name=key,x=np.arange(n)+1,xunit="pin index",yunit=unit,lines={key:np.diag(a)*scale})
                for key,a,scale,unit in [("Resistance",r,1e3,"mohm"),("Inductance",l,1e9,"nH"),
                                         ("Maxwell diagonal",c,1e12,"pF")]] if n>1 else []
        report.render(root/"report.html","IBIS package model",result,charts)
    return result
