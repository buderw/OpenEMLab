import numpy as np
import pytest
import skrf as rf

from emlab import bankio, touchstone


def _random(n=32, seed=27):
    rng = np.random.default_rng(seed)
    return (rng.normal(size=(3, n, n)) + 1j*rng.normal(size=(3, n, n))) / 25


def test_legacy_s32p_skrf(tmp_path):
    path = tmp_path/"osfp.s32p"
    f = np.array([0., 2e9, 20e9])
    s = _random()
    bankio.write(path, f, s, 45)
    check = rf.Network(str(path))
    np.testing.assert_array_equal(check.f, f)
    np.testing.assert_array_equal(check.s, s)
    np.testing.assert_array_equal(check.z0, 45)
    order = list(range(1, 33))
    _, imported, info = bankio.read(dict(file=path, order=order), None, 45)
    np.testing.assert_array_equal(imported, s)
    assert info["port_names"][16:] == [f"far_{i}_{p}" for i in range(1, 9) for p in "PN"]
    assert not info["notices"] and not info["interpolated"]


def test_full_cascade_matches_skrf_connect():
    a, b = _random(), _random(seed=123)
    f = rf.Frequency(1, 3, 3, unit="ghz")
    expected = rf.network.connect(rf.Network(s=a, frequency=f), 16, rf.Network(s=b, frequency=f), 0, num=16)
    np.testing.assert_allclose(bankio.cascade(a, b), expected.s, atol=1e-14)


@pytest.mark.parametrize("storage", ["Lower", "Upper"])
def test_reciprocal_packed_32_port_export(tmp_path, storage):
    path = tmp_path/"bank.ts"
    idx = np.tril_indices(32) if storage == "Lower" else np.triu_indices(32)
    # Reciprocal complex S is symmetric without conjugation.
    matrix = _random()[0]
    matrix = matrix + matrix.T
    pairs = " ".join(f"{20*np.log10(abs(x))} {np.angle(x, deg=True)}" for x in matrix[idx])
    path.write_text(f"[Version] 2.0\n# MHz S DB R 50\n[Number of Ports] 32\n"
                    f"[Number of Frequencies] 1\n[Matrix Format] {storage}\n"
                    f"[Network Data]\n1000 {pairs}\n[End]\n", encoding="ascii")
    source = dict(file=path, order=list(range(32, 0, -1)))
    f, result, _ = bankio.read(source, None, 50)
    np.testing.assert_array_equal(f, [1e9])
    np.testing.assert_allclose(result[0], matrix[::-1, ::-1], atol=1e-14)


def test_selection_renormalization_interpolation_and_no_extrapolation(tmp_path):
    path = tmp_path/"connector.ts"
    f = [1e9, 3e9, 6e9]
    s = _random(40)
    refs = np.arange(40) + 35.
    touchstone.write_v2(path, f, s, refs)
    ports = np.random.default_rng(3).permutation(40)[:32]
    source = dict(file=path, order=(ports+1).tolist())
    expected = rf.network.renormalize_s(s[:, ports][:, :, ports], refs[ports], 50.)
    _, selected, info = bankio.read(source, [1e9, 2e9, 6e9], 50)
    np.testing.assert_allclose(selected, [expected[0], expected[:2].mean(axis=0), expected[-1]], atol=1e-14)
    assert info["matched_ports"] == sorted(set(range(1, 41)) - set(source["order"]))
    assert info["interpolated"] and info["renormalized"]
    _, selected, info = bankio.read(source, [1e9, 6e9], 50)
    np.testing.assert_allclose(selected, expected[::2], atol=1e-14)
    assert not info["interpolated"]
    for target in ([0, 2e9], [1e9, 6e9+1]):
        with pytest.raises(ValueError, match="extrapolate"):
            bankio.read(source, target, 50)


def test_hfss_comments(tmp_path):
    path = tmp_path/"data.S4P"
    source = dict(file=path, order=[3, 2, 1, 4])
    header = "\ufeff! Port [ 3 ] = X:Pin\n# GHZ S MA R 50\n"
    row = "1.0D+00 1 90 " + "0 0 " * 15 + "\n! Gamma 1 2 3 4 5 6 7 8\n"
    comments = "! Port Impedance 50 0 50 0\n! 50 0 50 0\n"
    path.write_text(header + row + comments, encoding="utf-8")
    f, s, info = bankio.read(source, None, 50)
    assert f[0] == 1e9 and s[0, 2, 2] == pytest.approx(1j)
    assert info["port_names"][0] == "X:Pin"
    assert info["verified_impedance_comments"]
    for bad in ("50 0 50 0", "50 0 50 0 60 0 50 0", "50 0 50 0 50 0 50 2"):
        path.write_text(header + row + "! Port Impedance " + bad, encoding="utf-8")
        with pytest.raises(ValueError, match="Re-export"):
            bankio.read(source, None, 50)


def test_invalid_inputs(tmp_path):
    path = tmp_path/"bad.s32p"
    for order in (None, [], [1, 2, 3], [1, 2, 3, 3], [True, 2, 3, 4]):
        with pytest.raises(ValueError, match="order"):
            bankio.read(dict(file=path, order=order), None, 50)
    with pytest.raises(ValueError, match="Singular"):
        bankio.cascade(np.eye(32)[None], np.eye(32)[None])
    with pytest.raises(ValueError, match="same shape"):
        bankio.cascade(_random(), _random(16))
    with pytest.raises(ValueError, match="s4p"):
        bankio.write(path, [1, 2, 3], _random(4), 50)
