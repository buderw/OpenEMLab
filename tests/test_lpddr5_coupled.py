import numpy as np
import pytest

from benchmarks.lpddr5_coupled import partition,solve,modes
from emlab import bundle


def test_reversed_partial_overlap_and_neighbor_priority():
    groups=[]
    geometry={}
    for name,y,a,b in [("a",0,0,4),("b",.2,3,1),("c",.5,0,4)]:
        groups.append((name,[],[],[(name+"1",name+"2",abs(b-a),"F",.1)],[],0))
        geometry[name]=[((a,y),(b,y))]
    singles,pairs=partition(groups,geometry)
    assert len(pairs)==1
    nodes,d,layer,w,gap,a,b=pairs[0]
    assert (a,b,d,gap)==("a","b",2,.1)
    assert nodes[1::2]==["b2","b1"]
    assert sum(e[2] for e in singles)+2*d==pytest.approx(10)


def test_nearly_coincident_cut_preserves_lengths():
    groups=[("a",[],[],[("a1","a2",2,"F",.1)],[],0),
            ("b",[],[],[("b1","b2",1.999999,"F",.1)],[],0)]
    geometry={"a":[((0,0),(2,0))],"b":[((.000001,.2),(2,.2))]}
    singles,pairs=partition(groups,geometry)
    assert len(pairs)==1 and min(e[2] for e in singles)>=.001
    assert sum(e[2] for e in singles)+2*pairs[0][1]==pytest.approx(3.999999,abs=1e-12)


def test_modal_stamp_matches_direct_bundle():
    f=np.array([2e8,1e9,4e9,8e9])
    spec=dict(width_mm=.1,gap_mm=.12,pair_gap_mm=.2,length_mm=1,
              height_mm=.11,thickness_mm=.035,er=4.29,tan_delta=.02,
              frequency_hz=f.tolist(),lanes=1)
    params=list(modes(spec,.12))
    nodes=list("abcd")
    pair=(nodes,7,"F",.1,.12,"A","B")
    s,residual=solve(f,nodes,[],[pair],[],{},{("F",.1,.12):params})
    reference=bundle.solve(dict(spec,length_mm=7))
    expected=np.array(reference["s_real"])+1j*np.array(reference["s_imag"])
    np.testing.assert_allclose(s,expected,atol=1e-8,rtol=0)
    assert residual<1e-10
    assert np.max(abs(s[:,0,1]))>.001
