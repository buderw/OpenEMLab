import json
import os
from pathlib import Path
import pytest
import numpy as np
from scipy.sparse import csc_matrix
from emlab import linear,planarwave,wavecell


def test_cpu():
    a=csc_matrix(np.array([[2,1j],[-1j,4]]))
    b=np.eye(2,dtype=complex)
    np.testing.assert_allclose(a@linear.solve(a,b),b,atol=1e-14)
    with pytest.raises(ValueError):
        linear.solve(a,b,"unknown")


@pytest.mark.skipif(os.getenv("EMLAB_TEST_CUDA")!="1",reason="Optional CUDA comparison")
@pytest.mark.parametrize("module",[planarwave,wavecell])
def test_gpu_sweep(module):
    name=module.__name__.split(".")[-1]
    spec=json.loads(Path(f"examples/{name}.json").read_text())
    spec["frequency_hz"]=spec["frequency_hz"][:2]
    a=module.solve(spec)
    b=module.solve(dict(spec,backend="cuda"))
    if module is wavecell:
        for cpu,gpu in zip(a["sweep"],b["sweep"]):
            assert gpu==pytest.approx(cpu,abs=1e-9,rel=1e-8)
    else:
        for key in ("s_real","s_imag"):
            np.testing.assert_allclose(a[key],b[key],atol=1e-9,rtol=1e-8)
