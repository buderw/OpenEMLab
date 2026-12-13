"""Four-port analysis. Matrix indices are output, input."""
from pathlib import Path
import numpy as np
import skrf as rf

# Near differential, far differential, near common, far common.
T = np.array([[1,-1,0,0],[0,0,1,-1],[1,1,0,0],[0,0,1,1]]) / np.sqrt(2)


def read(path, order=(1,2,3,4), z0=None):
    n = rf.Network(str(path))
    if n.nports != 4 or sorted(order) != [1,2,3,4]:
        raise ValueError("Specify all four ports in near+, near-, far+, far- order.")
    if any(str(x).upper() != "S" for x in n.port_modes):
        raise ValueError("Expected single-ended ports, received modal data.")
    if z0 is not None:
        if not np.isfinite(z0) or z0 <= 0:
            raise ValueError("Reference impedance must be positive.")
        n.renormalize(z0)
    if not np.allclose(n.z0, n.z0[0,0].real, rtol=1e-9):
        raise ValueError("Unequal or complex references. Specify --z0 for renormalization.")
    p = np.array(order)-1
    return n.f, n.s[:,p,:][:,:,p], float(n.z0[0,0].real)


def write(path, f, s, z0):
    path = Path(path)
    n = rf.Network(f=f, f_unit="hz", s=s, z0=z0)
    n.port_names = ["near+", "near-", "far+", "far-"]
    n.write_touchstone(filename=str(path), form="ri", write_z0=False)


def db(x):
    return 20*np.log10(np.maximum(np.abs(x), 1e-15))


def matrices(path,f,s,z0):
    """Write equal-reference S, Y and Z data. Never regularize singular DC points."""
    import csv
    eye=np.eye(4)
    with Path(path).open("w",newline="",encoding="utf8") as stream:
        writer=csv.writer(stream)
        writer.writerow(["frequency_Hz","output","input","z0_ohm","S_real","S_imag",
                         "Z_real_ohm","Z_imag_ohm","Y_real_S","Y_imag_S"])
        missing={"Z":0,"Y":0}
        names=["near+","near-","far+","far-"]
        for hz,a in zip(f,s):
            values=[a]
            for label,sign,scale in (("Z",1,z0),("Y",-1,1/z0)):
                divisor=eye-sign*a
                if np.linalg.svd(divisor,compute_uv=False)[-1]<1e-12:
                    missing[label]+=1
                    values.append(None)
                else:
                    values.append(scale*np.linalg.solve(divisor,eye+sign*a))
            for i,j in np.ndindex(4,4):
                row=[hz,names[i],names[j],z0]
                for mat in values:
                    row.extend(["",""] if mat is None else [mat[i,j].real,mat[i,j].imag])
                writer.writerow(row)
    return missing


def analyze(f, s, z0, rate=None, max_il=None, min_rl=None, mask=None):
    f, s = np.asarray(f, float), np.asarray(s, complex)
    if (len(f) < 2 or f[0] < 0 or np.any(np.diff(f)<=0) or
            s.shape != (len(f),4,4) or not np.isfinite(f).all() or
            not np.isfinite(s).all() or not np.isfinite(z0) or z0<=0):
        raise ValueError("Need increasing nonnegative frequencies and finite four-port data.")
    m = T @ s @ T.T
    phase = np.unwrap(np.angle(m[:,1,0]))
    delay = -np.gradient(phase, f)/(2*np.pi)*1e12
    traces = {"frequency_Hz":f, "group_delay_ps":delay}
    for i,a in enumerate(["d1","d2","c1","c2"]):
        for j,b in enumerate(["d1","d2","c1","c2"]):
            traces[f"S{a[0]}{b[0]}{a[1]}{b[1]}_dB"] = db(m[:,i,j])
    il, rl1, rl2 = -traces["Sdd21_dB"], -traces["Sdd11_dB"], -traces["Sdd22_dB"]
    traces.update(insertion_loss_dB=il, return_loss_near_dB=rl1, return_loss_far_dB=rl2)
    sigma = float(np.linalg.svd(s, compute_uv=False).max())
    reciprocal = float(np.abs(s-s.transpose(0,2,1)).max())
    warnings = []
    if sigma > 1.00001:
        warnings.append("Sampled network exceeds the passive singular-value bound.")
    if reciprocal > 1e-5:
        warnings.append("Nonreciprocal data or measurement asymmetry.")
    if np.max(np.abs(np.diff(phase))) > 0.8*np.pi or il.max()>60:
        warnings.append("Delay may be unreliable near a null or with coarse frequency steps.")
    result = dict(samples=len(f), single_ended_ohm=z0, differential_ohm=2*z0,
                  common_ohm=z0/2, max_singular_value=sigma, reciprocity_error=reciprocal,
                  worst_insertion_loss_dB=float(il.max()), min_return_loss_dB=float(min(rl1.min(),rl2.min())),
                  peak_Scd21_dB=float(traces["Scd21_dB"].max()), warnings=warnings)
    if rate is not None:
        ny = rate*1e6/2
        if not np.isfinite(rate) or rate<=0:
            raise ValueError("Data rate must be positive in MT/s.")
        if f[0]<=ny<=f[-1]:
            result["nyquist"] = {"frequency_Hz":ny, **{k:float(np.interp(ny,f,traces[k]))
                for k in ("insertion_loss_dB","return_loss_near_dB","return_loss_far_dB",
                          "Scd21_dB","group_delay_ps")}}
        else:
            warnings.append("Nyquist frequency lies outside the sweep.")
    if mask is not None:
        if max_il is not None or min_rl is not None:
            raise ValueError("Choose constant limits or a piecewise mask.")
        mf=np.asarray(mask["frequency_Hz"],float)
        if (mf.ndim!=1 or len(mf)<2 or not np.isfinite(mf).all() or np.any(np.diff(mf)<=0)
                or mf[0]>f[0] or mf[-1]<f[-1]):
            raise ValueError("Mask frequencies must increase and cover the full sweep.")
        max_il,min_rl=mask["max_il_dB"],mask["min_rl_dB"]
        grid=np.union1d(f,mf[(mf>=f[0])&(mf<=f[-1])])
    else:
        mf=grid=f
    for name,limit,measurements in [("insertion",max_il,{"forward":il}),
                                    ("return",min_rl,{"near":rl1,"far":rl2})]:
        if limit is None:
            continue
        limit=np.asarray(limit,float)
        if limit.ndim==0:
            limit=np.full_like(mf,limit)
        if limit.shape!=mf.shape or not np.isfinite(limit).all():
            raise ValueError("Supply a finite dB limit at every mask frequency.")
        traces[name+"_limit_dB"]=np.interp(f,mf,limit)
        bound=np.interp(grid,mf,limit)
        margins={key:(bound-np.interp(grid,f,a))*(1 if name=="insertion" else -1)
                 for key,a in measurements.items()}
        side=min(margins,key=lambda key:margins[key].min())
        k=int(margins[side].argmin())
        worst=float(margins[side][k])
        result[name+"_mask"]=dict(passed=worst>=-1e-10,margin_dB=worst,
                                  frequency_Hz=float(grid[k]),side=side)
    return result, traces, m
