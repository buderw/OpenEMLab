"""Optional AWS Batch handoff for existing OpenEMLab shared-storage queues."""
from pathlib import PurePosixPath
import re


def request(name,queue,definition,mount,workers):
    """Build a submission without opening a connection or touching a filesystem."""
    path=PurePosixPath(mount)
    if not path.is_absolute() or ".." in path.parts or path==PurePosixPath("/"):
        raise ValueError("Supply an absolute container path for a staged case directory.")
    if type(workers)!=int or not 1<=workers<=256:
        raise ValueError("Use one to 256 workers.")
    if not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_-]{0,127}",name):
        raise ValueError("Invalid batch name.")
    if not all(isinstance(x,str) and x.strip() for x in (queue,definition)):
        raise ValueError("Supply a queue and job definition.")
    job=dict(jobName=name,jobQueue=queue,jobDefinition=definition,
             containerOverrides=dict(command=["python","-m","emlab.jobqueue","work",str(path)]),
             retryStrategy={"attempts":1})
    if workers>1:
        job["arrayProperties"]=dict(size=workers)
    return job


def submit(client,**settings):
    """Explicitly submit to a caller-configured Batch service. This can incur charges."""
    response=client.submit_job(**request(**settings))
    return response["jobId"]


def status(client,job_id):
    jobs=client.describe_jobs(jobs=[job_id])["jobs"]
    if len(jobs)!=1 or jobs[0]["jobId"]!=job_id:
        raise ValueError("Batch job unavailable.")
    job=jobs[0]
    return dict(state=job["status"],reason=job.get("statusReason",""),
                children=job.get("arrayProperties",{}).get("statusSummary",{}))
