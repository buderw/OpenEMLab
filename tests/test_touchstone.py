"""Pin four-port extraction, wave references and matching against independent cases."""
from pathlib import Path

import numpy as np
import pytest
import skrf as rf

from emlab import cascade, network, timing


EXAMPLE = Path(__file__).parents[1]/"examples/multiport.s8p"
PAIR = [1, 3, 5, 7]


def test_pair_and_cross_pair():
    f, s, z, data = network.read_info(EXAMPLE, PAIR)
    assert z == 50
    assert data == dict(nports=8, order=PAIR, version="2.0", matrix_format="lower",
                        original_reference_ohm=[50,60]*4, matched_ports=[2,4,6,8],
                        renormalized=False)
    metrics, _, _ = network.analyze(f, s, z, 6400)
    ny = metrics["nyquist"]
    assert ny["group_delay_ps"] == pytest.approx(50)
    assert ny["return_loss_near_dB"] == pytest.approx(20)
    assert ny["insertion_loss_dB"] == pytest.approx(-20*np.log10(.8))
    # Different references across chosen pairs require explicit normalization.
    order = [1,3,6,8]
    with pytest.raises(ValueError, match="--z0"):
        network.read(EXAMPLE, order)
    f, s, z, data = network.read_info(EXAMPLE, order, 50)
    assert data["renormalized"] and z == 50
    # Unused even ports must stay matched to 60 ohms. Renormalizing all
    # eight ports to 50 before reduction would induce extra reflections.
    src = np.zeros((len(f),4,4), complex)
    src[:,range(4),range(4)] = .1
    for i in (0,1):
        src[:,i,i+2] = src[:,i+2,i] = .04*np.exp(-2j*np.pi*f*50e-12)
    np.testing.assert_allclose(s, rf.network.renormalize_s(src, [50,50,60,60], 50), atol=1e-12)


@pytest.mark.parametrize("suffix", [".S8P", ".ts"])
def test_cascade_and_timing(tmp_path, suffix):
    path = tmp_path/("interconnect"+suffix)
    path.write_bytes(EXAMPLE.read_bytes())
    segment = dict(file=str(path), order=PAIR)
    expected = lambda f: .8*np.exp(-2j*np.pi*f*50e-12)
    result = cascade.solve(dict(segments=[segment, {"delay_ps":[0,0]}]))
    assert result["segments"][0]["touchstone"]["matched_ports"] == [2,4,6,8]
    assert any("matched" in w for w in result["warnings"])
    actual = np.array(result["s_real"])+1j*np.array(result["s_imag"])
    np.testing.assert_allclose(actual[:,2,0], expected(np.array(result["frequency_hz"])), atol=1e-12)
    f, h, _ = timing.transfer(segment)
    np.testing.assert_allclose(h, expected(f), atol=1e-12)
    with pytest.raises(ValueError, match="explicit"):
        cascade.solve(dict(segments=[dict(file=str(path))]))
    with pytest.raises(ValueError, match="explicit"):
        timing.transfer(dict(file=str(path)))


@pytest.mark.parametrize("matrix", ["lower", "upper", "full"])
@pytest.mark.parametrize("form", ["RI", "MA", "DB"])
def test_selection_and_storage(tmp_path, matrix, form):
    path = tmp_path/"fixture.ts"
    ports = 6
    order = [5,4,6,1]
    original = np.arange(1.,37).reshape(ports,ports)/100 + .03j
    if matrix == "upper":
        original = np.triu(original) + np.triu(original,1).T
        packed = original[np.triu_indices(ports)]
    elif matrix == "lower":
        original = np.tril(original) + np.tril(original,-1).T
        packed = original[np.tril_indices(ports)]
    else:
        packed = original.ravel()
    lines = ["[Version] 2.0", f"# {form} S R 45 kHz", "[Number of Ports] 6",
             f"[Matrix Format] {matrix}", "[Number of Frequencies] 1", "[Network Data]"]
    values = {"RI":(packed.real, packed.imag),
              "MA":(abs(packed), np.angle(packed, deg=True)),
              "DB":(20*np.log10(abs(packed)), np.angle(packed, deg=True))}[form]
    tokens = [str(v) for v in np.array(values).T.ravel()]
    lines.extend(["30 "+" ".join(tokens[:7])+" ! split pair", " ".join(tokens[7:]), "[End]"])
    path.write_text("\n".join(lines), encoding="utf-8-sig")
    f, s, z = network.read(path, order)
    p = np.array(order)-1
    assert z == 45 and f.tolist() == [30000]
    np.testing.assert_allclose(s[0], original[np.ix_(p,p)], atol=1e-15)


def test_legacy_multiport_and_reference_change(tmp_path):
    file = tmp_path/"fixture.s6p"
    values = np.arange(72).reshape(2,6,6)/1e3
    rf.Network(f=[0,1], f_unit="ghz", s=values, z0=45).write_touchstone(str(file))
    order = [2,5,3,6]
    f, s, z, data = network.read_info(file, order, 70)
    q = np.array(order)-1
    np.testing.assert_allclose(s, rf.network.renormalize_s(values[:,q,:][:,:,q], 45, 70), atol=1e-13)
    assert data["version"] == "1.0"
    assert z == 70 and f.tolist() == [0,1e9]


def test_no_singular_z_intermediate(tmp_path):
    path = tmp_path/"fixture.s4p"
    s = np.array([np.eye(4), np.eye(4)[[2,3,0,1]]])
    network.write(path,[0,1e9],s,50)
    _, actual, z = network.read(path,z0=75)
    np.testing.assert_allclose(actual, s, atol=1e-15)
    assert z == 75


@pytest.mark.parametrize("order", [None,[1,2,3,9],[1,2,3,3],[0,2,3,4],[True,2,3,4],
                                    [1,2,3,4.0], [1,2,3], "1234"])
def test_reject_ambiguous_order(order):
    with pytest.raises(ValueError):
        network.read(EXAMPLE, order)


@pytest.mark.parametrize("old,new", [
    ("[End]", ""), ("[End]", "[End]\n9"), ("2.0", "2.1"), ("# MHz S", "# MHz Z"),
    ("50 60 50 60", "50 60 50"), ("50 60 50 60", "0 60 50 60"),
    ("[Matrix Format] Lower", "[Mixed-Mode Order] D1,2 D3,4 D5,6 D7,8"),
    ("[Number of Frequencies] 17", "[Number of Frequencies] 16"),
    ("[Number of Ports] 8", "[Number of Ports] 9"), ("[Network Data]", ""),
    ("[Network Data]", "! Port Impedance 50 0\n[Network Data]"),
    ("400 0.1 0", "0 0.1 0"), ("400 0.1 0", "400 nan 0"),
    ("400 0.1 0", "400 0.1"),
])
def test_reject_malformed_or_unsupported(tmp_path, old, new):
    original = EXAMPLE.read_text()
    assert old in original
    path = tmp_path/"broken.s8p"
    path.write_text(original.replace(old,new,1))
    with pytest.raises(ValueError):
        network.read(path, PAIR)


def test_export_multiport(tmp_path):
    from emlab.touchstone import write_v2, read_info
    import numpy as np
    rng=np.random.default_rng(42)
    s=rng.normal(size=(3,7,7))*.1+1j*rng.normal(size=(3,7,7))*.1
    f=np.array([0,1e6,2e6])
    path=tmp_path/"check.ts"
    write_v2(path,f,s,[50,50,75,50,75,75,50])
    p=[6,3,1,0]
    hz,actual,z,info=read_info(path,[i+1 for i in p])
    np.testing.assert_array_equal(hz,f)
    np.testing.assert_array_equal(actual,s[:,p,:][:,:,p])
    assert z==50 and info["matched_ports"]==[3,5,6]
