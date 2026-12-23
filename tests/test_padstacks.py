"""Synthetic four-layer via imports and unsupported-solver guards."""
import json
from pathlib import Path

import pytest

from emlab import board, solid


LAYERS = ['F.Cu','In1.Cu','In2.Cu','B.Cu']


def coupon(tmp_path, options='', artwork='', **spec):
    path = tmp_path/'stack.kicad_pcb'
    path.write_text(f"""(kicad_pcb
      (layers (0 "F.Cu" signal) (1 "In1.Cu" signal) (2 "In2.Cu" signal) (31 "B.Cu" signal))
      (net 1 "N")
      (via (at 0 0) (size 1) (drill 0.3) (layers "F.Cu" "B.Cu") (net 1) {options})
      {artwork})""",encoding='utf8')
    return board.Board(dict(board=path,z_mm_by_layer=dict(zip(LAYERS,[0,.3,.6,.9])),**spec)).build({'N'})


def test_inner_and_back(tmp_path):
    pcb = coupon(tmp_path, '(padstack (mode front_inner_back) (layer "Inner" (size 0.6)) (layer "B.Cu" (size 0.8)))')
    via, = pcb.barrels
    assert list(via.pad_diameters_mm.values()) == [1,.6,.6,.8]
    assert via.land_layers == via.plated_layers == LAYERS
    for layer,diameter in via.pad_diameters_mm.items():
        shape = pcb.copper['N',layer]
        assert shape.bounds[2] == pytest.approx(diameter/2)
        assert len(shape.interiors) == 1


def test_removed_lands_keep_barrel(tmp_path):
    pcb = coupon(tmp_path,'(padstack (mode custom) (layer "In1.Cu" (size 0)))',
                 via_padstacks={'via1':{'pad_diameters_mm':{'In2.Cu':0,'F.Cu':.7}}})
    via, = pcb.barrels
    assert via.land_layers == ['F.Cu','B.Cu']
    assert via.plated_layers == LAYERS
    assert via.pad_diameters_mm['F.Cu'] == .7
    assert set(pcb.copper) == {('N','F.Cu'),('N','B.Cu')}
    assert all(pcb.holes[l] == [via.bore] for l in LAYERS)


@pytest.mark.parametrize('keep,expected',[('no',['In1.Cu','In2.Cu']),('yes',LAYERS)])
def test_remove_unused(tmp_path,keep,expected):
    pcb = coupon(tmp_path,f'(remove_unused_layers yes) (keep_end_layers {keep}) (zone_layer_connections "In2.Cu")',
                 '(segment (start 0 0) (end 1 0) (width 0.15) (layer "In1.Cu") (net 1))')
    assert pcb.barrels[0].land_layers == expected


def test_native_backdrill(tmp_path):
    pcb = coupon(tmp_path,'(backdrill (size 1.1) (layers "F.Cu" "In2.Cu"))')
    via, = pcb.barrels
    assert via.plated_layers == via.land_layers == LAYERS[2:]
    assert via.backdrill == dict(from_layer='F.Cu',stop_layer='In2.Cu',diameter_mm=1.1,stub_mm=0.)
    assert pcb.holes['In1.Cu'] == [via.backdrill_bore]
    assert via.backdrill_bore.bounds[2] == pytest.approx(.55)
    assert pcb.holes['In2.Cu'] == [via.bore]


def test_bottom_backdrill(tmp_path):
    data = dict(from_layer='B.Cu', stop_layer='In1.Cu', diameter_mm=1.1, stub_mm=.08)
    pcb = coupon(tmp_path,via_padstacks={'via1':dict(backdrill=data)})
    via, = pcb.barrels
    assert via.plated_layers == via.land_layers == LAYERS[:2]
    assert via.backdrill == data
    assert pcb.holes['B.Cu'] == [via.backdrill_bore]


@pytest.mark.parametrize('options,error',[
    ('(padstack (mode custom) (layer "In1.Cu" (size 0.3)))','diameter'),
    ('(padstack (mode custom) (layer "In1.Cu" (size 1 2)))','circular'),
    ('(padstack (mode custom) (layer "Other" (size 0.4)))','layer'),
    ('(remove_unused_layers maybe)','remove_unused'),
    ('(backdrill (size 0.2) (layers "F.Cu" "In1.Cu"))','diameter'),
    ('(backdrill (size 0.4) (layers "In2.Cu" "In1.Cu"))','board face'),
    ('(tertiary_drill (size 1))','additional drilling')])
def test_invalid_native(tmp_path,options,error):
    with pytest.raises(ValueError,match=error):
        coupon(tmp_path,options)


@pytest.mark.parametrize('override,error',[
    ({'via2':{}},'Unknown'),
    ({'via1':{'pad_diameters_mm':{'F.Cu':False}}},'diameter'),
    ({'via1':{'pad_diameters_mm':{'Other':.4}}},'span'),
    ({'via1':{'backdrill':dict(from_layer='B.Cu',stop_layer='In1.Cu',diameter_mm=.6,stub_mm=.5)}},'stub_mm')])
def test_invalid_override(tmp_path,override,error):
    with pytest.raises(ValueError,match=error):
        coupon(tmp_path,via_padstacks=override)


def test_bare_contact_rejected(tmp_path):
    with pytest.raises(ValueError,match='bare barrel'):
        coupon(tmp_path,'(start_end_only yes)',
               '(segment (start 0 0) (end 1 0) (width 0.15) (layer "In1.Cu") (net 1))')


@pytest.mark.parametrize('worker',[board.solve,solid.solve])
def test_dc_guard(tmp_path,worker):
    root = Path(__file__).resolve().parents[1]
    spec = json.loads((root/'examples/board_vias.json').read_text())
    spec['board'] = root/spec['board']
    # Add an unused inner layer to the two-layer synthetic example.
    target = tmp_path/'dc.kicad_pcb'
    target.write_text(spec['board'].read_text().replace('(31 "B.Cu" signal)','(1 "In1.Cu" signal) (31 "B.Cu" signal)'))
    spec.update(board=target,z_mm_by_layer={'F.Cu':0.,'In1.Cu':.75,'B.Cu':1.565},
                thickness_mm_by_layer={'In1.Cu':.035},
                via_padstacks={'via1':{'pad_diameters_mm':{'In1.Cu':0}}})
    if worker is solid.solve:
        with pytest.raises(ValueError,match='removed lands'):
            worker(spec)
    else:
        r=worker(spec)
        assert r["board"]["barrels"][0]["depth_mm"]==pytest.approx(1.565)


def test_dual_drill_order_and_conflicts(tmp_path):
    top = dict(from_layer="F.Cu", stop_layer="In1.Cu", diameter_mm=.45, stub_mm=.04)
    bottom = dict(from_layer="B.Cu", stop_layer="In2.Cu", diameter_mm=.55, stub_mm=.08)
    via, = coupon(tmp_path, via_padstacks={"via1": dict(backdrills=[bottom, top])}).barrels
    assert via.plated_layers == LAYERS[1:3]
    assert [via.hole_on(l).bounds[2] for l in LAYERS] == pytest.approx([.225, .15, .15, .275])
    for options in [dict(backdrills=[top, top]), dict(backdrills=[top, dict(bottom, stop_layer="In1.Cu")]),
                    dict(backdrills=[bottom], backdrill=top), dict(backdrills=[])]:
        with pytest.raises(ValueError):
            coupon(tmp_path, via_padstacks={"via1": options})
