# Optional AWS Batch workers

Stage a trusted [shared job queue](JOBQUEUE.md), for example a wavecell frequency or geometry campaign, on storage mounted by the Batch workers. Use the same OpenEMLab build on your workstation and in the job image. The image must accept a Python command override. The directory must support exclusive directory creation and atomic renames. Keep confidential data on approved systems.

```python
from emlab import cloudbatch

settings = dict(name="wavegrid", queue="my-queue", definition="solver:1",
                mount="/shared/wavegrid", workers=4)
print(cloudbatch.request(**settings))
```

Building the request is offline. With an authorized, configured Boto3 Batch client, the explicit Python call `cloudbatch.submit(client, **settings)` submits a job and returns its ID. This can incur charges. Use `cloudbatch.status(client, job_id)` to monitor. See [SubmitJob](https://docs.aws.amazon.com/boto3/latest/reference/services/batch/client/submit_job.html) for queue and job definition options.

Every array worker pulls independent cases from the shared directory. Check local queue status before collection even if Batch reports success. Individual solver failures are recorded in case files, and a crashed worker may leave a claim. There is no automatic restaging. This integration excludes infrastructure creation and cloud file upload. Tests use a client double. Live cloud execution remains unverified.
