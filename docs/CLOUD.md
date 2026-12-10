# Running on AWS Batch or Google Batch (not yet run)

`workflows/nextflow.config` has two profiles, `awsbatch` and `googlebatch`. **They have never been run**: no cloud account was available when
they were written. They follow Nextflow's documented executor settings and are a starting point; expect to adjust them once from a real run,
and record that run (profile, region, cost, wall time) here when it has happened.

What you provide:

1. **Images in a registry the cloud can read.** Build with `docker build -f containers/Dockerfile -t genosuv:0.1.0 .`, tag and push each image
   (`genosuv`, `genosuv-phylodyn`, `genosuv-denovo`, `genosuv-epitope`, `genosuv-quarto`) to the same registry path, then give the path:
   `--container_registry <path>` or `GENOSUV_REGISTRY`. The workflow stops at once with a plain message if it is missing.
2. **Cloud storage** for the work directory and results: `-work-dir s3://bucket/work --outdir s3://bucket/out` (or `gs://`).
3. **The scheduler half**: AWS: `GENOSUV_AWS_QUEUE` (the Batch job queue) and `AWS_REGION`. Google: `GOOGLE_CLOUD_PROJECT` and `GOOGLE_CLOUD_REGION`.
4. **Input data in cloud storage** (`--fastq_dir s3://...`) or a shared file system the batch nodes mount.

```bash
nextflow run workflows/main.nf -profile awsbatch -work-dir s3://my-bucket/work --outdir s3://my-bucket/out \
    --container_registry 123456789012.dkr.ecr.eu-west-1.amazonaws.com --fastq_dir s3://my-bucket/reads --refs auto
```

Notes and limits:
* The pre-flight image check is switched off for these profiles: it runs `docker` on the machine that launches Nextflow, which a cloud
  launch does not have. Keep the registry's image tags in step with the workflow yourself (`genosuv runtime` prints the expected tag).
* Patient-level data leaving the country is a governance decision, not a technical one: check the data-sharing terms before using a cloud region.
* The web page and `genosuv serve` do not start cloud runs; use the command line.
* Cost is not estimated. Set a budget alert in your cloud account before the first run.

## Setting names checked against the current Nextflow documentation (read 2026-12-10)

Pages read: https://docs.seqera.io/nextflow/reference/executor/aws-batch , https://docs.seqera.io/nextflow/reference/executor/google-batch ,
https://docs.seqera.io/nextflow/reference/config/aws , https://docs.seqera.io/nextflow/reference/config/google , https://docs.seqera.io/nextflow/executor
(the old www.nextflow.io/docs/latest/executor.html URL redirects there).

| Setting in the profile | Documentation says | Result |
|---|---|---|
| `process.executor = 'awsbatch'` | "set `process.executor = 'awsbatch'`" | correct |
| `process.queue` | an AWS Batch job queue bound to a compute environment, set with the `queue` directive | correct, required |
| `aws.region` | must match the Batch environment, else "JobQueue not found" | correct, required (empty if the env var is unset, which fails visibly) |
| `process.executor = 'google-batch'` | "set `process.executor = 'google-batch'`" | correct |
| `google.project` | the project ID, not its name | correct, required |
| `google.location` | a location where Batch is available; default `us-central1` | **fixed**: the profile used to set an empty string when `GOOGLE_CLOUD_REGION` was unset, overriding that default; it now falls back to `us-central1` |
| `process.container` (all processes) | "Every pipeline process must specify a container image" | correct: every process gets one from the registry |
| work directory | must be in S3 / a Cloud Storage bucket and must be a path with a subdirectory (`s3://<bucket>/work`, `gs://<bucket>/work`, not the bucket root) | cannot be set in a profile (it is a run argument): pass `-work-dir s3://bucket/work` / `gs://bucket/work` |

Optional settings the documentation lists and the profiles do not set (choose them for your account): `aws.batch.cliPath` (only if the AWS CLI is in a
custom AMI; not needed with Fusion), `aws.batch.jobRole`, `aws.batch.executionRole` (required for Fargate, with `aws.batch.platformType`),
`aws.batch.maxSpotAttempts` (default 0), `google.batch.spot` (default false), `google.batch.serviceAccountEmail`, `google.batch.network` /
`subnetwork`, `google.batch.usePrivateAddress` (default false), `google.batch.bootDiskSize`. Fusion: the docs say both executors support it
(S3 / Cloud Storage as a virtual file system; the AWS CLI is then not needed in the images or AMI); enabling it (`fusion.enabled`, normally with
Wave) was not read in enough detail to encode, so it is left off: unverified.

Not verifiable without a cloud account: IAM roles and permissions, that the image tags resolve in your registry, that `-work-dir` access works from
the batch nodes, quotas, cost, and that a whole run completes. The profiles are still unrun.
