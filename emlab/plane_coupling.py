"""Reciprocal series coupling of terminal currents into an external plane pair."""
import numpy as np
from . import planes


def impedance(config, f, n):
    if not isinstance(config,dict) or set(config)!={"plane","incidence"}:
        raise ValueError("plane_coupling needs plane settings and a signed incidence matrix.")
    p = config["plane"]
    m = np.asarray(config["incidence"],float)
    if m.shape != (len(p["ports"]),n) or not np.isfinite(m).all() or not m.any():
        raise ValueError("Supply a finite nonzero plane contact by terminal incidence matrix.")
    _,z,info = planes.solve(p,return_z=True,grid=f)
    if not np.isfinite(z).all() or info["residual"]>1e-7:
        raise ValueError("Unresolved cavity response.")
    series = m.T@z@m
    info.update(incidence=m.tolist(),peak_series_ohm=float(abs(series).max()))
    return series,info


def connect(s,z,z0):
    # Vext = Vlocal + Zseries I. Solve using waves to allow ideal throughs
    # and open terminals without inverting a singular I-S.
    eye = np.eye(s.shape[-1])
    drop = z@(eye-s)/(2*z0)
    result = np.linalg.solve((eye+drop).swapaxes(-1,-2),(s+drop).swapaxes(-1,-2))
    if not np.isfinite(result).all():
        raise ValueError("Nonfinite plane network connection.")
    return result.swapaxes(-1,-2)


def distributed(blocks, joins, series, z0):
    """Solve the internal incident waves at every coupled seam together.

    At each seam, left far and right near voltages differ by Z I. The
    forward current I is (b_left - a_left)/sqrt(z0). The left and right incident
    waves receive opposite corrections of plus and minus Z I/(2 sqrt(z0)).
    """
    from .bankio import cascade
    if not joins or joins!=sorted(set(joins)) or joins[0]<1 or joins[-1]>=len(blocks):
        raise ValueError("Specify sorted unique interior section boundaries.")
    groups=[]
    start=0
    for end in [*joins,len(blocks)]:
        s=blocks[start]
        for other in blocks[start+1:end]:
            s=cascade(s,other)
        groups.append(s)
        start=end
    nf,n,_=groups[0].shape
    m=n//2
    k=len(joins)*m
    if series.shape!=(nf,k,k) or not np.isfinite(series).all() or z0<=0:
        raise ValueError("Incompatible plane series matrix.")
    # Internal columns alternate left and right banks at each join.
    left=np.arange(2*k).reshape(-1,n)[:,:m].ravel()
    right=left+m
    swap=np.arange(2*k).reshape(-1,2,m)[:,::-1].ravel()
    eye=np.eye(2*k)
    output=np.empty_like(groups[0],dtype=complex)
    worst=0.
    for i in range(nf):
        # Response to internal and external incident waves respectively.
        a=np.zeros((2*k,2*k),complex)
        b=np.zeros((2*k,n),complex)
        a[:m,:m]=groups[0][i,m:,m:]
        b[:m,:m]=groups[0][i,m:,:m]
        a[-m:,-m:]=groups[-1][i,:m,:m]
        b[-m:,m:]=groups[-1][i,:m,m:]
        for j,block in enumerate(groups[1:-1]):
            sl=slice(m+n*j,m+n*(j+1))
            a[sl,sl]=block[i]
        z=series[i]/(2*z0)
        lhs=eye-a[swap]
        rhs=b[swap]
        drop=z@(a[left]-eye[left])
        load=z@b[left]
        lhs[left]-=drop
        rhs[left]+=load
        lhs[right]+=drop
        rhs[right]-=load
        try:
            waves=np.linalg.solve(lhs,rhs)
        except np.linalg.LinAlgError as exc:
            raise ValueError("Singular internal plane connection.") from exc
        residual=np.max(abs(lhs@waves-rhs))/max(1.,np.max(abs(rhs)))
        if not np.isfinite(residual) or residual>1e-8:
            raise ValueError("Internal plane connection failed residual check.")
        worst=max(worst,float(residual))
        output[i,:m]=groups[0][i,:m,m:]@waves[:m]
        output[i,:m,:m]+=groups[0][i,:m,:m]
        output[i,m:]=groups[-1][i,m:,:m]@waves[-m:]
        output[i,m:,m:]+=groups[-1][i,m:,m:]
    if not np.isfinite(output).all():
        raise ValueError("Nonfinite internal plane response.")
    return output,worst
