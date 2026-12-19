import json
from pathlib import Path
import pytest
from emlab import jobqueue


def example():
    return json.loads(Path("examples/jobqueue.json").read_text())


def test_interleaved_workers(tmp_path):
    queue=tmp_path/"q"
    jobqueue.stage(example(),queue)
    assert jobqueue.work(queue,1)==[1]
    assert jobqueue.status(queue)[1]=="complete"
    with pytest.raises(ValueError,match="pending"):
        jobqueue.collect(queue)
    assert jobqueue.work(queue)==[3,5,0,2,4]
    assert jobqueue.work(queue)==[]
    result=jobqueue.collect(queue,tmp_path)
    assert result==jobqueue.solve(example())
    assert result["rows"][1]["peak_drop_V"]==pytest.approx(2*result["rows"][0]["peak_drop_V"])
    assert (tmp_path/"cases.csv").exists()


def test_failed_job_and_exclusive_staging(tmp_path):
    queue=tmp_path/"q"
    jobqueue.stage(dict(example(),metrics=["missing"]),queue)
    with pytest.raises(FileExistsError):
        jobqueue.stage(example(),queue)
    jobqueue.work(queue)
    assert set(jobqueue.status(queue).values())=={"failed"}
    with pytest.raises(ValueError,match="missing"):
        jobqueue.collect(queue)


def test_no_arbitrary_worker():
    with pytest.raises(ValueError):
        jobqueue.solve(dict(example(),study="workflow"))
