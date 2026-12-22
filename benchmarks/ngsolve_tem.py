"""Optional independent HCurl control. Run with the isolated NGSolve interpreter."""
import json
from pathlib import Path

import ngsolve as ng
from ngsolve.meshes import MakeStructured3DMesh
import numpy as np


def solve(spec,order,backend="sparsecholesky"):
    a,b,d=[spec[key]*.001 for key in ("width_mm","height_mm","length_mm")]
    nx,ny,nz=spec["cells"]
    mesh=MakeStructured3DMesh(hexes=False,nx=nx,ny=ny,nz=nz,mapping=lambda x,y,z:(a*x,b*y,d*z))
    space=ng.HCurl(mesh,order=order,complex=True,dirichlet="left|right")
    u,v=space.TnT()
    p,q=u.Trace(),v.Trace()
    modes=[]
    for name in ["bottom","top"]:
        source=ng.LinearForm(space)
        source+=q[1]*ng.ds(name)
        source.Assemble()
        modes.append(source.vec)
    samples=[]
    for f in spec["frequency_hz"]:
        k=float(2*np.pi*f*np.sqrt(spec["er"])/299792458.)
        A=ng.BilinearForm(space,symmetric=False)
        A+=(ng.curl(u)*ng.curl(v)-k*k*u*v)*ng.dx
        A+=1j*k*p*q*ng.ds("bottom|top")
        A.Assemble()
        inverse=A.mat.Inverse(space.FreeDofs(),inverse=backend)
        s=-np.eye(2,dtype=complex)
        for i,mode in enumerate(modes):
            field=mode.CreateVector()
            field.data=inverse*mode
            for j,receive in enumerate(modes):
                s[j,i]+=2j*k*ng.InnerProduct(receive,field,conjugate=False)/(a*b)
        samples.append(s)
    samples=np.array(samples)
    return dict(order=order,backend=backend,dofs=int(sum(space.FreeDofs())),s_real=samples.real.tolist(),
                s_imag=samples.imag.tolist())


if __name__=="__main__":
    spec=json.loads(Path("examples/wave.json").read_text())
    spec["cells"]=[2,1,12]
    data=dict(version=ng.__version__,spec=spec,results=[])
    for order in (0,1,2):
        row=solve(spec,order,"pardiso")
        print(order,row["dofs"],row["s_real"][-1])
        data["results"].append(row)
    out=Path("runs/tem_order")
    out.mkdir(exist_ok=True,parents=True)
    (out/"ngsolve.json").write_text(json.dumps(data,indent=2))
