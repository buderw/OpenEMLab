"""SI-1 engineering checks. Passing checks alone never qualifies a build."""
import numpy as np


def check(name,value,limit,frequency=None):
    if not np.isfinite(value) or not np.isfinite(limit) or limit<0:
        raise ValueError("Expected finite score and nonnegative limit")
    row=dict(metric=name,value=float(value),limit=float(limit),
             status="PASS" if value<=limit else "FAIL")
    if frequency is not None:
        row["peak_hz"]=float(frequency)
    return row


def grid(f,*arrays):
    f=np.asarray(f,float)
    if (f.ndim!=1 or len(f)<3 or not np.isfinite(f).all() or f[0]<0 or
            np.any(np.diff(f)<=0) or any(np.shape(x)!=f.shape or
            not np.isfinite(x).all() for x in arrays)):
        raise ValueError("Require aligned finite traces on an increasing frequency grid")
    return f


def peak(name,values,limit,f):
    i=int(np.argmax(values))
    return check(name,values[i],limit,f[i])


def reflection(f,model,measured,label="S11"):
    f=grid(f,model,measured)
    e=np.abs(np.subtract(model,measured))
    return [check(label+" complex RMS",np.sqrt(np.mean(e**2)),.05),
            peak(label+" complex peak",e,.10,f)]


def transmission(f,model,measured,label="S21",floor_db=None):
    f=grid(f,model,measured)
    model,measured=map(np.asarray,(model,measured))
    if floor_db is not None and not np.isfinite(floor_db):
        raise ValueError("Invalid noise floor")
    threshold=max(-30,floor_db+10) if floor_db is not None else -30
    use=abs(measured)>=10**(threshold/20)
    rows=[check(label+" excluded samples",int((~use).sum()),0)]
    if np.count_nonzero(use)<3:
        return rows
    m,r=model[use],measured[use]
    err=abs(20*np.log10(np.maximum(abs(m),1e-15)/abs(r)))
    phase=np.angle(m*r.conj())
    degrees=np.abs(np.rad2deg(phase))
    rows.extend([check(label+" magnitude p95 dB",np.percentile(err,95),.50),
                 peak(label+" magnitude peak dB",err,1.,f[use]),
                 check(label+" phase p95 deg",np.percentile(degrees,95),5.),
                 peak(label+" phase peak deg",degrees,10.,f[use])])
    if use.all():
        omega=2*np.pi*(f-f.mean())
        delay=abs(omega@np.unwrap(phase)/(omega@omega))*1e12
        rows.append(check(label+" delay bias ps",delay,2.))
    return rows


def integrity(f,s,residual=None):
    s=np.asarray(s)
    if s.ndim!=3 or s.shape[1]!=s.shape[2] or not s.shape[1] or not np.isfinite(s).all():
        raise ValueError("Require finite square S matrices")
    f=grid(f,s[:,0,0])
    rows=[peak("Maximum singular value",np.linalg.norm(s,ord=2,axis=(1,2)),1.000001,f),
          peak("Reciprocity",np.max(abs(s-s.transpose(0,2,1)),axis=(1,2)),1e-6,f)]
    if residual is not None:
        rows.append(check("Relative residual",abs(residual),1e-8))
    return rows


def convergence(f,a,b):
    a,b=np.asarray(a),np.asarray(b)
    if a.shape!=b.shape or a.ndim!=3 or a.shape[1:] not in ((1,1),(2,2)):
        raise ValueError("Expected matched single-mode networks")
    results=[]
    for i,j in np.ndindex(a.shape[1:]):
        u,v=a[:,i,j],b[:,i,j]
        f=grid(f,u,v)
        name=f"S{i+1}{j+1} "
        results.append(peak(name+"complex change",abs(u-v),.02,f))
        if i!=j:
            delta=abs(20*np.log10(np.maximum(abs(u),1e-15)/np.maximum(abs(v),1e-15)))
            results.extend([peak(name+"change dB",delta,.1,f),
                            peak(name+"phase change deg",abs(np.angle(u*v.conj(),deg=True)),2.,f)])
    return results
