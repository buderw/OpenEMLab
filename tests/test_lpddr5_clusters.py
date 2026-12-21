import numpy as np
import pytest

from benchmarks.lpddr5_clusters import star,LAYERS
from emlab import cutout


def test_branch_star_order_and_clipping():
    edges=[]
    spans=[]
    for i,(end,l) in enumerate(reversed(LAYERS)):
        edges.append(("via1",str(i),2,l,.1))
        spans.append(((2,0),(2,-2 if end=="near" else 2)))
    cuts=star("DQ0","via1",edges,spans,-1,1)
    assert [c["index"] for c in cuts]==[3,2,1,0]
    assert [c["y"] for c in cuts]==[-1,1,1,1]
    with pytest.raises(ValueError,match="topology"):
        star("DQ0","via1",edges[:-1],spans[:-1],-1,1)
    spans[1]=((2,0),(3,2))
    with pytest.raises(ValueError,match="clearance"):
        star("DQ0","via1",edges,spans,-1,1)


def test_far_branch_controls():
    import json
    from pathlib import Path
    spec=json.loads(Path("examples/cutout.json").read_text())
    with pytest.raises(ValueError,match="bus API"):
        cutout.solve(dict(spec,far_branch_layers=[]))
    with pytest.raises(ValueError,match="distinct layers"):
        cutout.solve(dict(spec,far_branch_layers=[spec["far_layers"]]),bus=True)


def test_embed_preserves_external_endpoints(tmp_path):
    import json
    from benchmarks.lpddr5_clusters import embed
    keys=["A.DQ8","A.DQ9","A.DQ10"]
    nets=["/LPDDR5/LPDDR5_"+key for key in keys]
    vias=["via1","via2","via3"]
    groups=[]
    geometry={}
    cuts=[]
    for key,name in zip(keys,vias):
        edges=[(name,key+str(i),2,l,.1) for i,(_,l) in enumerate(LAYERS)]
        coords=[((1,0),(1,-2 if e=="near" else 2)) for e,_ in LAYERS]
        geometry[key]=coords
        groups.append((key,[],[],edges,[],1))
        cuts.append(star(key,name,edges,coords,-1,1))
    ordered=[c for row in zip(*cuts) for c in row]
    plan=dict(vias=vias,nets=nets,bounds=[0,-1,2,1],cuts=ordered)
    (tmp_path/"plans.json").write_text(json.dumps(dict(board="test",plans=[plan])))
    folder=tmp_path/vias[0]
    folder.mkdir()
    (folder/"window.kicad_pcb").write_text("test")
    ports=[dict(end=c["end"],signal=c["layer"],net=nets[keys.index(c["key"])],
                position_mm=[1+c["y"],1,0],width_mm=.1) for c in ordered]
    z=np.zeros((11,12,12)).tolist()
    field=dict(s_real=z,s_imag=z,ports=ports,frequency_hz=(np.arange(6,17)*5e8).tolist(),
               max_relative_residual=0,z0_ohm=50)
    (folder/"field.json").write_text(json.dumps(field))
    with pytest.raises(ValueError,match="revision"):
        embed("different",groups,geometry,folder.parent)
    updated,f,blocks,proof=embed("test",groups,geometry,folder.parent)
    assert len(proof)==1 and len(blocks)==1
    nodes,y=blocks[0]
    assert len(set(nodes))==12
    np.testing.assert_allclose(y[0],np.eye(12)/50)
    for key,_,_,edges,_,_ in updated:
        for i,(a,b,d,l,w) in enumerate(edges):
            assert a in nodes and b==key+str(i) and d==1
