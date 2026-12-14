import numpy as np
import pytest
from emlab import receiver


def test_dfe_known_postcursor():
    bits=receiver.sequence(7,32)
    v=2*bits-1
    y=v+.3*np.roll(v,1)
    margins,err=receiver.margins(y[:,None],bits,np.array([[0],[.3]]))
    np.testing.assert_allclose(margins.ravel(),[.7,1.])
    assert not err.any()
    with pytest.raises(ValueError):
        receiver.sequence(7,0)


def test_training(tmp_path):
    spec=dict(path=dict(delay_ps=200),rate_mtps=6400,rise_ps=30,
              taps=[[0,.1]],train=dict(order=5,seed=3),validate=dict(order=7,seed=45))
    r=receiver.solve(spec,tmp_path)
    assert r["validation_errors"]==0 and r["taps"]==[0]
    assert r["validation_bits"]==127
    with pytest.raises(ValueError):
        receiver.solve(dict(spec,validate=spec["train"]))
