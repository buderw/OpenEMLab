import numpy as np
import pytest

from benchmarks.lpddr5_multi import sections,admittance
from benchmarks.lpddr5_coupled import solve
from emlab import bundle,cutout


def test_joint_neighbors_and_branch_cut():
    groups=[]
    geometry={}
    for k,y,w,start,end in [("a",0,.1,0,4),("b",.25,.14,4,0),("c",.55,.1,1,3)]:
        groups.append((k,[],[],[(k+"1",k+"2",abs(end-start),"F",w)],[],0))
        geometry[k]=[((start,y),(end,y))]
    singles,spans=sections(groups,geometry)
    assert not singles and len(spans)==3
    assert spans[1][2]==("F",(.1,.14,.1),(.13,.18))
    assert spans[0][0][1]=="b2" and spans[-1][0][-1]=="b1"
    assert spans[0][0][2:]==spans[1][0][:2]
    assert sum(d*len(keys) for _,d,_,keys in spans)==10


def test_variable_width_reversal_and_stamp():
    f=np.array([2e8,1e9,4e9])
    spec=dict(width_mm=.1,gap_mm=.12,pair_gap_mm=.2,length_mm=4,
              height_mm=.11,thickness_mm=.035,er=4.29,tan_delta=.02,frequency_hz=f.tolist())
    def response(widths,gaps,per=False):
        return bundle.solve(spec,groups=[["a"],["b"],["c"]],widths_mm=widths,gaps_mm=gaps,per_length=per)
    w,g=[.1,.14,.09],[.13,.15]
    z,y=response(w,g,True)
    nodes=list("abcdef")
    matrix=np.array([bundle._wave(a,b,.004,50) for a,b in zip(z,y)])
    s,_=solve(f,nodes,[],[],[],{},{},[(nodes,admittance(matrix))])
    flip=[2,1,0,5,4,3]
    reversed_spec=response(w[::-1],g[::-1])
    expected=np.array(reversed_spec["s_real"])+1j*np.array(reversed_spec["s_imag"])
    np.testing.assert_allclose(s[:,flip][:,:,flip],expected,rtol=0,atol=1e-8)
    with pytest.raises(ValueError):
        response(w,[.1])
    with pytest.raises(ValueError):
        response(w,[.1,-1])


def test_equal_width_equivalence():
    spec=dict(width_mm=.1,gap_mm=.12,pair_gap_mm=.2,length_mm=4,lanes=2,
              height_mm=.11,thickness_mm=.035,er=4.29,tan_delta=.02,frequency_hz=[1e9,4e9])
    a=bundle.solve(spec)
    b=bundle.solve(spec,widths_mm=[.1]*4,gaps_mm=[.12,.2,.12])
    for key in ["s_real","s_imag"]:
        np.testing.assert_allclose(a[key],b[key],atol=1e-11,rtol=0)


def test_reject_invalid_reference_fault():
    import json
    from pathlib import Path
    spec=json.loads(Path("examples/cutout.json").read_text())
    with pytest.raises(ValueError,match="reference via"):
        cutout.solve(dict(spec,open_return_barrels=["missing"]))
