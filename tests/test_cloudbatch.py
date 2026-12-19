from types import SimpleNamespace
import pytest
from emlab import cloudbatch


def test_request_and_monitor():
    jobs=[]
    cfg=dict(name="wavegrid",queue="q",definition="solver:1",mount="/share/set",workers=3)
    def create(**kw):
        jobs.append(kw)
        return dict(jobId="42")
    client=SimpleNamespace(submit_job=create,describe_jobs=lambda jobs:dict(jobs=[
        dict(jobId=jobs[0],status="RUNNING",arrayProperties=dict(statusSummary={"RUNNING":2}))]))
    assert "arrayProperties" not in cloudbatch.request(**dict(cfg,workers=1))
    assert not jobs
    assert cloudbatch.submit(client,**cfg)=="42"
    assert jobs[0]["arrayProperties"]["size"]==3
    assert jobs[0]["containerOverrides"]["command"]==["python","-m","emlab.jobqueue","work","/share/set"]
    assert cloudbatch.status(client,"42")["children"]=={"RUNNING":2}


@pytest.mark.parametrize("path",["/share/../private","relative","/"])
def test_mount(path):
    with pytest.raises(ValueError):
        cloudbatch.request("x","queue","definition",path,4)
