# Assembling in the cloud, finishing on the PC

Assembly is about 70% of every pilot job. This folder moves it to a rented Linux machine: the
machine downloads the reads, assembles them with the same `bm-graph` code the PC uses, and
exports each graph. The PC takes the graphs and does binning, the eukaryote check, placement
and the report, about 1 hour per job. Costs and timings are in
[research/cloud-cost](../research/cloud-cost/README.md); the batches in
[research/pilot-batches](../research/pilot-batches/README.md).

**Status (2026-12-13): written and tested with stand-in tools, not yet run on a cloud machine.**
The runner's assemble-only mode and the import are covered by tests (`pilot_runner/tests/test_transfer.py`),
and `bm-graph` builds and assembles correctly on Linux. `setup_cloud.sh` and `run_batch.sh` have
only been syntax-checked: the first cloud session (one control, about $5) is their test.

## On the cloud machine (Ubuntu 24.04)

```sh
git clone https://github.com/mahlonslee/Algae /work/Algae      # or let setup_cloud.sh clone it
/work/Algae/cloud/setup_cloud.sh <branch>     # tools, build, scratch disk, cloud/cloud.toml: about 10 min
tmux new -s algae
/work/Algae/cloud/run_batch.sh only SRR37784535 s3://<bucket>/algae    # the first test: one control
/work/Algae/cloud/run_batch.sh 2 s3://<bucket>/algae                   # then whole batches
```

`run_batch.sh` runs `python -m pilot_runner run --until assemble` on the batch's jobs. Each job
is downloaded, assembled, exported to `<data>/graphs/<job>/` (the graph plus `graph.json`: what
it was made from, the read cap, timings, peak memory, and a SHA-256 of every file) and its
scratch freed. With a bucket named, finished graphs are copied there every ten minutes, so a
reclaimed spot machine loses at most the job it was on: start another machine, run the same two
commands, and jobs whose graphs are already in the bucket are skipped.

Stop the machine when the batch is done. A stopped machine still bills for its disk; terminate
it to stop all charges (the graphs are in the bucket by then).

## On the PC

Download the batch's graphs (1 to 4 GB per job) to any folder, with the runner stopped:

```powershell
aws s3 sync s3://<bucket>/algae/graphs D:\Algae_Data\cloud_graphs
& $PY -m pilot_runner import-graphs --config pilot.toml --from D:\Algae_Data\cloud_graphs
& $PY -m pilot_runner run --config pilot.toml --only <the batch's jobs>
```

`import-graphs` checks every file against the manifest, refuses a graph that is incomplete,
damaged, made from other runs or under another read cap, copies good ones to the job's results
folder on D: and marks download and assembly as done. `run` then starts those jobs at binning.
The cloud's assembly time and peak memory are kept and appear in `pilot_summary.tsv` as usual.
Jobs without an imported graph are assembled on the PC as before, so cloud and PC batches can
be mixed freely.

## Settings that must match

`cap_gbp` and the co-assembly sets in `cloud/cloud.toml` must equal the PC's `pilot.toml`.
`max_ram_gb` is 46 in both so that cloud and PC assemblies are made the same way. On a machine
with more memory it can be raised for the jobs forecast near or over the cap (batches 8 to 12),
which then assemble without spilling to disk; whether that changes the graph, not only the
speed, is one of the things the cross-system check ([cross_os](../cross_os/README.md)) measures
first.

## What you need to set up once

1. An AWS account, with a Spot quota of at least 32 vCPUs for "All Standard Spot Instance
   Requests" in us-east-1 (new accounts start lower; the increase is requested in Service
   Quotas and usually granted within a day).
2. An S3 bucket in us-east-1 for the graphs, and the AWS CLI on the PC (`aws configure`).
3. A machine: `c7a.8xlarge` (32 cores, 64 GiB), Ubuntu 24.04, spot, with a 300 GB gp3 disk, and
   an instance role or keys that can write to the bucket.
