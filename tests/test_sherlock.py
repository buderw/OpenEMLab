from types import SimpleNamespace
from unittest.mock import Mock
import pytest
from emlab import sherlock


def test_dispatch(tmp_path):
    types=SimpleNamespace(ThermalDerating=22,PTHFatigue=34)
    c=Mock()
    out=sherlock.run(c,"Demo","Board",{"Start":["Hot","Cold"]},["ThermalDerating","PTHFatigue"],
                     archive=tmp_path/"results.zip",analysis_types=types)
    assert list(out)==["ThermalDerating","PTHFatigue","export"]
    assert c.analysis.run_analysis.call_count==2
    c.analysis.run_analysis.assert_called_with(project="Demo",cca_name="Board",
                                               analyses=[(34,[("Start",["Hot","Cold"])])])
    opts=c.project.export_project.call_args.kwargs
    assert opts["export_result_files"] and not opts["export_design_files"]
    assert opts["export_file_name"]=="results.zip"


def test_error_stops_export(tmp_path):
    c=Mock()
    c.analysis.run_analysis.side_effect=RuntimeError("analysis failed")
    with pytest.raises(RuntimeError):
        sherlock.run(c,"Demo","A",{"Start":["Hot"]},["PTHFatigue"],
                     archive=tmp_path/"results.zip",analysis_types=SimpleNamespace(PTHFatigue=34))
    c.project.export_project.assert_not_called()


@pytest.mark.parametrize("phases,cases",[({},["PTHFatigue"]),({"A":[]},["PTHFatigue"]),({"A":["B"]},["Other"])])
def test_bad_request(phases,cases):
    c=Mock()
    with pytest.raises(ValueError):
        sherlock.run(c,"Test","A",phases,cases,analysis_types=SimpleNamespace())
    assert not c.mock_calls
