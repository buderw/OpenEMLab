"""Lossless PEC eigenmodes with a discrete divergence constraint."""
from itertools import product
import numpy as np
from scipy.sparse import coo_matrix, bmat
from scipy.sparse.linalg import LinearOperator, eigsh, splu
from skfem import MeshTet,Basis,ElementTetN1,asm
from .wave import stiffness,mass
from .dc import _positive
from . import report


def solve(spec,out=None):
    sizes = np.array([_positive(x,"dimension") for x in spec["size_mm"]])*1e-3
    cells = spec["cells"]
    count = spec.get("modes",5)
    if (len(sizes)!=3 or len(cells)!=3 or any(type(n)!=int or not 2<=n<=80 for n in cells)
            or np.prod(cells)>1900 or type(count)!=int or not 1<=count<=12):
        raise ValueError("Use 3 dimensions, 2..80 divisions, <=1900 cells and 1..12 modes")
    mesh = MeshTet.init_tensor(*[np.linspace(0,d,n+1) for d,n in zip(sizes,cells)])
    basis = Basis(mesh,ElementTetN1())
    free = basis.complement_dofs(basis.get_dofs())
    if len(free)<=count:
        raise ValueError("Increase mesh resolution")
    er = np.full(mesh.nelements,_positive(spec["er"],"permittivity"))
    mu = np.full(mesh.nelements,_positive(spec.get("mu_r",1),"permeability"))
    centers = mesh.p[:,mesh.t].mean(axis=1).T
    used = np.zeros(mesh.nelements,bool)
    for box in spec.get("inserts",[]):
        lo,hi = np.array(box["bounds_mm"],float)*.001
        for corner in (lo,hi):
            u = corner/sizes*cells
            if corner.shape!=(3,) or not np.allclose(u,u.round(),rtol=0,atol=1e-7):
                raise ValueError("Align insert to cell faces")
        inside = ((centers>lo)&(centers<hi)).all(axis=1)
        if not inside.any() or (used&inside).any() or (lo<0).any() or (hi>sizes).any():
            raise ValueError("Provide disjoint material boxes inside cavity")
        er[inside] = _positive(box["er"],"insert permittivity")
        mu[inside] = _positive(box.get("mu_r",1),"insert permeability")
        used |= inside

    def weighted(form,values):
        a = sum(asm(form,basis.with_elements(np.flatnonzero(values==x)))*x for x in np.unique(values))
        return a[free][:,free].tocsc()
    K = weighted(stiffness,1/mu)
    M = weighted(mass,er)
    # Gradients of interior nodal potentials span the curl-free nullspace of the box.
    nodes = np.setdiff1d(np.arange(mesh.nvertices),mesh.boundary_nodes())
    edges = mesh.edges[:,free]
    D = coo_matrix((np.tile([-1.,1.],len(free)),
                    (np.arange(len(free)).repeat(2),edges.T.ravel())),
                   shape=(len(free),mesh.nvertices)).tocsc()[:,nodes]
    G = M@D
    system = splu(bmat([[K,G],[G.T,None]],format="csc"))
    def inverse(x):
        return system.solve(np.r_[x,np.zeros(len(nodes))])[:len(free)]
    vals,vectors = eigsh(K,k=count,M=M,sigma=0.,OPinv=LinearOperator(K.shape,matvec=inverse,dtype=float),
                         v0=np.random.default_rng(13).normal(size=len(free)),tol=1e-10)
    hz = np.sqrt(vals)*299792458/(2*np.pi)
    residuals = [np.linalg.norm(K@v-val*(M@v))/np.linalg.norm(K@v) for val,v in zip(vals,vectors.T)]
    if not np.isfinite(hz).all() or max(residuals)>1e-6:
        raise ValueError("Unresolved cavity eigenmodes")
    result = dict(headline=f"{hz[0]/1e9:.4g} GHz first resonance",frequency_Hz=hz.tolist(),
                  tetrahedra=mesh.nelements,free_edges=len(free),max_residual=float(max(residuals)),
                  warnings=["Closed PEC box with real isotropic material constants. Check eigenvalues on finer meshes."])
    lines = {"FEM":hz/1e9}
    if np.ptp(er)==0 and np.ptp(mu)==0:
        exact = []
        for indices in product(range(count+2),repeat=3):
            multiplicity = np.count_nonzero(indices)-1
            if multiplicity>0:
                f = 299792458*np.linalg.norm(indices/sizes)/(2*np.sqrt(er[0]*mu[0]))
                exact.extend([f]*multiplicity)
        ref = np.array(sorted(exact)[:count])
        result.update(reference_Hz=ref.tolist(),max_relative_error=float(max(abs(hz/ref-1))))
        lines["Analytic"] = ref/1e9
    if out:
        import meshio
        fields = {"er":[er],"mu_r":[mu]}
        charts = [dict(name="Cavity spectrum",x=list(range(1,count+1)),xunit="mode",yunit="GHz",lines=lines)]
        profiles = {}
        for i,v in enumerate(vectors.T,1):
            state = np.zeros(basis.N)
            state[free] = v
            field = basis.interpolate(state)
            E = field.mean(axis=2).T
            H = field.curl.mean(axis=2).T/mu[:,None]
            for key,values in [("E",E),("H",H)]:
                fields[f"{key}_{i}"] = [values/np.linalg.norm(values,axis=1).max()]
            weights = er*np.sum(E**2,axis=1)*basis.dx.sum(axis=1)
            bins = np.floor(centers[:,2]/sizes[2]*cells[2]).astype(int)
            profiles[str(i)] = np.bincount(bins,weights)/weights.sum()
        meshio.write_points_cells(out/"modes.vtu",mesh.p.T,[("tetra",mesh.t.T)],cell_data=fields)
        charts.append(dict(name="Electric energy fraction by depth",x=(np.arange(cells[2])+.5)*sizes[2]*1000/cells[2],
                           xunit="mm",yunit="fraction",lines=profiles))
        report.render(out/"report.html","Closed cavity modes",result,charts)
    return result
