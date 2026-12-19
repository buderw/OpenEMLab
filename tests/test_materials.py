"""Analytic checks for ply perturbations, surface models and unit validation."""

from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pytest

from emlab import materials, pair


def example(name="materials"):
    return json.loads((Path(__file__).parents[1]/"examples"/(name+".json")).read_text())


def test_material_order_and_loss_partition():
    result = pair.solve(example())
    json.dumps(result, allow_nan=False)
    layers = result["materials"]["layers_bottom_to_top"]
    assert [p["id"] for p in layers] == ["below_2","below_1","gap","above_1","above_2"]
    assert all(p["dielectric_model"]=="wideband" for p in layers)
    j = result["frequency_hz"].index(1e9)
    for mode in result["modes"].values():
        fractions = mode["layer_participation"]
        assert sum(fractions.values()) == pytest.approx(1)
        assert all(0<p<1 for p in fractions.values())
        df = sum(fractions[p["id"]] * p["tan_delta"] for p in layers)
        assert mode["g_s_per_m"][j] == pytest.approx(2*np.pi*1e9*mode["c_f_per_m"]*df)
        assert mode["c_at_frequency_f_per_m"][j] == pytest.approx(mode["c_f_per_m"],rel=1e-10,abs=0)
        assert np.all(np.diff(mode["c_at_frequency_f_per_m"]) < 0)
    s = np.array(result["s_real"])+1j*np.array(result["s_imag"])
    assert np.linalg.svd(s,compute_uv=False).max() < 1+1e-12


def test_energy_participation_matches_finite_difference():
    # Differentiating the capacitance after resolving the field is an
    # independent check of per-ply electric energy and dielectric loss weights.
    spec = dict(example(),cells_per_height=8,points=3)
    center = pair.solve(spec)["modes"]
    delta = 1e-4
    for label, side, index in [("below_2","below_layers",1), ("above_1","above_layers",0),
                               ("gap","gap_material",None)]:
        runs = []
        for sign in (1,-1):
            p = deepcopy(spec)
            layer = p[side] if index is None else p[side][index]
            layer["er"] *= 1 + sign*delta
            runs.append(pair.solve(p)["modes"])
        for mode in ("even","odd"):
            slope = (runs[0][mode]["c_f_per_m"]-runs[1][mode]["c_f_per_m"])/(2*delta)
            expected = slope/center[mode]["c_f_per_m"]
            assert center[mode]["layer_participation"][label] == pytest.approx(expected,rel=2e-6)


def test_split_uniform_ply_and_homogeneous_limit():
    p = example("pair_stripline")
    original = pair.solve(p)
    p["below_layers"] = [{"thickness_mm":0.06}]*2
    p["above_layers"] = [{"thickness_mm":0.06}]*2
    split = pair.solve(p)
    assert split["impedance_diff_ohm"] == pytest.approx(original["impedance_diff_ohm"],rel=0.003)
    for mode in split["modes"].values():
        assert mode["effective_er"] == pytest.approx(p["er"])
        assert mode["delay_s_per_m"] == pytest.approx(np.sqrt(p["er"])/299792458,rel=1e-12,abs=0)


def test_microstrip_mask_and_mixed_models():
    p = example("pair_wideband")
    air = pair.solve(p)
    p["above_layers"] = [dict(name="mask",thickness_mm=0.01,er=3.8,tan_delta=0.02,
                              dielectric_model="constant")]
    mask = pair.solve(p)
    assert mask["impedance_diff_ohm"] < air["impedance_diff_ohm"]
    assert 0 < mask["modes"]["odd"]["dielectric_participation"] < 1
    assert mask["materials"]["layers_bottom_to_top"][1]["name"] == "mask"
    assert any("Constant loss" in x for x in mask["warnings"])
    assert any("mask profile" in x for x in mask["warnings"])


def test_surface_impedance_at_one_skin_depth():
    # Choose frequency such that the skin depth equals one micrometre.
    rho = 1.724e-8
    f = np.array([0,rho/(np.pi*4e-7*np.pi*1e-12)])
    rs = rho/1e-6
    hammerstad = materials.surface_impedance(dict(model="hammerstad",rms_um=1),f,rho)
    huray = materials.surface_impedance(dict(model="huray",radius_um=1,surface_ratio=2),f,rho)
    assert hammerstad[0] == huray[0] == 0
    assert hammerstad[1]/rs == pytest.approx(1+1j+2/np.pi*np.arctan(1.4))
    assert huray[1]/rs == pytest.approx(1+1j+3*(1+2j)/2.5)


def test_roughness_corrections_are_additive_and_dc_is_unchanged():
    spec = example()
    trace = spec.pop("trace_roughness")
    plane = spec.pop("plane_roughness")
    base, traces, planes, both = [
        pair.solve(dict(spec,**option))["modes"]["odd"]
        for option in ({},dict(trace_roughness=trace),dict(plane_roughness=plane),
                       dict(trace_roughness=trace,plane_roughness=plane))
    ]
    assert all(x["r_ohm_per_m"][0] == base["r_ohm_per_m"][0] for x in (traces,planes,both))
    for data in (traces,planes):
        assert data["r_ohm_per_m"][-1] > base["r_ohm_per_m"][-1]
    assert traces["x_ohm_per_m"][-1] > base["x_ohm_per_m"][-1]
    assert planes["x_ohm_per_m"] == base["x_ohm_per_m"]
    np.testing.assert_allclose(np.add(traces["r_ohm_per_m"],planes["r_ohm_per_m"]),
                               np.add(base["r_ohm_per_m"],both["r_ohm_per_m"]))


@pytest.mark.parametrize("change", [
    dict(below_layers=[]), dict(below_layers=[dict(thickness_mm=0.05)]),
    dict(above_layers=[dict(er=4,thickness_um=30)]),
    dict(below_layers=[dict(er=4,thickness_mm=-1)]),
    dict(above_layers=[dict(er=float("nan"),thickness_mm=0.05)]),
    dict(above_layers=[dict(er=4,thickness_mm=0.05,tan_delta=-0.1)]),
    dict(gap_material=dict(er=4,thickness_mm=0.02)), dict(height_mm=0.121),
    dict(top_height_mm=0.099), dict(trace_roughness=dict(model="hammerstad",rms_mm=1)),
    dict(plane_roughness=dict(model="huray",radius_um=0,surface_ratio=2)),
    dict(plane_roughness=dict(model="huray",radius_um=1,surface_ratio=-1)),
    dict(plane_roughness=dict(model="huray",radius_um=True,surface_ratio=1)),
    dict(plane_roughness=dict(model="smooth",rms_um=1)), dict(rho_ohm_m=0),
])
def test_validation(change):
    with pytest.raises(ValueError):
        pair.solve(dict(example(),**change))


def test_library_and_dispersion(tmp_path):
    spec=example("library")
    data=pair.solve(spec)["materials"]
    layers=data["layers_bottom_to_top"]
    assert layers[0]["dielectric_model"]=="debye"
    assert layers[1]["dielectric_model"]=="tabulated"
    assert layers[1]["er"]==3.45
    assert len(materials.export_stack(tmp_path/"stackup.csv",data,spec))==2
    assert len((tmp_path/"stackup.csv").read_text().splitlines())==6
    spec["material_library"]={"demo_core":{"er":4.2,"tan_delta":.01}}
    assert pair.solve(spec)["materials"]["layers_bottom_to_top"][0]["er"]==4.2
    with pytest.raises(ValueError,match="cover"):
        pair.solve(dict(spec,stop_hz=30e9))


def test_single_debye():
    d=dict(dielectric_model="debye",epsilon_infinity=3,poles=[dict(delta_er=2,relaxation_hz=1e9)])
    eps=materials._dispersion(d,np.array([0,1e9,1e18]))
    np.testing.assert_allclose(eps,[5,4-1j,3])
    d["poles"][0]["delta_er"]=-1
    with pytest.raises(ValueError):
        materials._dispersion(d,np.array([0]))


@pytest.mark.parametrize("model",["groiss","gradient"])
def test_foil_on_differential_pair(model):
    spec=dict(example("pair"),points=21,cells_per_height=8)
    smooth=pair.solve(spec)
    settings=dict(model=model,rms_um=.7)
    rough=pair.solve(dict(spec,trace_roughness=settings,plane_roughness=settings))
    def transmission(r):
        s=np.array(r["s_real"])+1j*np.array(r["s_imag"])
        return s[:,2,0]-s[:,2,1]
    assert transmission(rough)[0]==pytest.approx(transmission(smooth)[0])
    assert abs(transmission(rough)[-1])<abs(transmission(smooth)[-1])
    assert materials.surface_impedance(settings,0.,1.724e-8)==0j
