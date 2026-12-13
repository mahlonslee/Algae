# Running the pilot with rented machines and the PC together

What the pilot (113 jobs, 13 batches from [the batch plan](../pilot-batches/README.md)) would cost and how long it would take if some or all of the work moves to rented machines, given that the PC can run about 6 hours a day. Prices were looked up on 2026-12-13 and are listed with their sources at the end. Written before any job has been timed on a cloud machine, so the hours are forecasts (see "Assumptions").

## Bottom line

| | Configuration | Cash | Calendar time | Cloud setup work |
|---|---|---|---|---|
| A | PC only, 6 h a day | about $40 of electricity | **about 74 days** | none |
| B | Cloud assembles every job, PC does binning, QC and placement | **$165 to $180** (spot) | about 20 days (the PC is the bottleneck) | small: bm-graph and sra-tools on Linux |
| C | Cloud runs every job end to end | **$215 to $245** (spot) | about 14 days on one machine, **7 days on two** | larger: the whole pipeline and its databases on Linux |
| D | PC runs batches 0 to 2, cloud runs batches 3 to 12 end to end | $195 to $220 (spot) | about 9 to 13 days | as C |

All three cloud configurations cost about the same, $165 to $250 on spot machines or $300 to $500 on regular (on-demand) ones. What separates them is calendar time and how much has to be set up in the cloud.

**Recommendation: B on an AWS `c7a.8xlarge` spot machine, about $180 in all.** It needs only the assembler and the SRA tools in the cloud, it moves 70% of the work off the PC, and the PC part (about 1 hour per job) fits your 6-hour days at about six jobs a day. If 20 days is too long, C on two of the same machines is about $245 and about a week, but it needs the whole pipeline moved to Linux first. Whichever you pick, start with one **$5 test session**: one positive control on the cloud machine, timed against the same job on the PC. That replaces the assumed speed below with a measured one.

## The machines

| Machine | Cores | RAM | On-demand $/h | Spot $/h | Speed vs. the PC (assumed) | Notes |
|---|---|---|---|---|---|---|
| AWS `c7a.8xlarge` | 32 (AMD Zen 4, no SMT) | 64 GiB | 1.64 | 0.58 to 0.70 | 1.7× faster | Enough RAM for every job as planned (46 GiB cap) |
| AWS `m7a.8xlarge` | 32 | 128 GiB | 1.85 | 0.72 to 1.11 | 1.7× faster | Room to raise the RAM cap: the 22 near-cap jobs would not spill |
| AWS `c7a.16xlarge` | 64 | 128 GiB | 3.28 | 0.93 to 1.25 | 2.5× faster | Fastest; costs more per job because 64 cores are not used as well as 32 |
| Google `c3d-standard-30` | 15 cores / 30 threads | 120 GB | 1.36 | 0.33 | about the same | Cheapest spot rate, slowest machine; egress about $0.12/GB |
| Google `c3d-highmem-30` | 15 / 30 | 240 GB | 1.84 | 0.44 | about the same | For raising the read cap above 10 Gbp |
| Hetzner AX102 (dedicated) | 16 cores / 32 threads (Ryzen 9 7950X3D) | 128 GB | 0.48 (€0.415) | none | 1.2× faster | One-off setup fee €129 (about $148), no minimum term, unlimited traffic, no interruptions. In Germany or Finland |

Spot machines cost a third to a quarter of the on-demand rate, but the provider can reclaim them at short notice (AWS lists 10 to 20% interruption rates for these). The runner already redoes an interrupted step from the start, so a cut costs at most one assembly (3 h or less on these machines). The figures below add 15% to spot hours for that.

The NCBI SRA is mirrored on AWS as open data, and downloading from that bucket is free, so on AWS the reads cost nothing to fetch and arrive much faster than over home Wi-Fi. Getting data *out* of AWS costs $0.09/GB after 100 GB free each month. In B that is the assembly graphs (about 190 GB in all, so about $8); in C it is only the results (about 70 GB, free).

## Configurations in full

Totals include the one-off setup (about 2 machine-hours for B, 10 for C and D, mostly building databases), disks ($0.08 to $0.10 per GB-month on AWS and Google) and egress. "Days" assumes the cloud runs day and night and the PC 6 hours a day, at the same time.

**B: cloud assembles, PC finishes.** The PC does 120 hours in all, about 1.1 h per job, so about 20 days at 6 h a day whatever the cloud machine. The cloud needs about 11 days of machine time, so one machine is enough and keeps ahead of the PC.

| Machine | Spot | Cloud hours | Cost |
|---|---|---|---|
| AWS `c7a.8xlarge` | yes | 255 | **$180** |
| AWS `c7a.8xlarge` | no | 222 | $378 |
| AWS `m7a.8xlarge` | yes | 255 | $206 |
| Google `c3d-standard-30` | yes | 383 | $163 |
| Hetzner AX102 | no | 301 | $292 (of which $148 is the setup fee) |

**C: cloud does everything.** The PC is free. Two machines at once cost the same as one and halve the time; on Hetzner each extra machine adds another setup fee.

| Machine | Spot | Cloud hours | Cost | Days, 1 machine | Days, 2 machines |
|---|---|---|---|---|---|
| AWS `c7a.8xlarge` | yes | 345 | **$245** | 14 | 7 |
| AWS `c7a.8xlarge` | no | 301 | $507 | 13 | 6 |
| AWS `c7a.16xlarge` | yes | 244 | $289 | 10 | 5 |
| Google `c3d-standard-30` | yes | 522 | $216 | 22 | 11 |
| Hetzner AX102 | no | 411 | $345 | 17 | 9 (about $500) |

**D: split by batch.** The PC runs the controls, the memory probe and the hot springs (53 h, about 9 days at 6 h a day), which also gives measured PC timings. The cloud runs the other ten batches at the same time: AWS `c7a.8xlarge` spot **$219** (about 13 days on one machine, 9 on two); Google `c3d-standard-30` spot $193; Hetzner $323.

## Price per batch (one cloud session per batch)

A "session" here is one batch on one machine, started and stopped as a unit. Each cell is the cost, then the machine-hours. "PC hours" is the PC's share of that batch under B.

| # | Batch | Jobs | B: AWS `c7a.8xlarge` spot | B: Hetzner AX102 | B: PC hours | C: AWS `c7a.8xlarge` spot | C: Hetzner AX102 |
|---|---|---|---|---|---|---|---|
| 0 | Positive controls | 3 | $4 (6 h) | $4 (8 h) | 2 | $6 (8 h) | $5 (10 h) |
| 1 | Memory probe | 2 | $4 (6 h) | $3 (7 h) | 3 | $5 (8 h) | $4 (9 h) |
| 2 | Acid hot springs | 9 | $12 (18 h) | $10 (21 h) | 7 | $16 (23 h) | $13 (27 h) |
| 3 | Marine plankton I | 16 | $28 (38 h) | $22 (45 h) | 17 | $35 (50 h) | $28 (59 h) |
| 4 | Marine plankton II | 16 | $27 (37 h) | $21 (44 h) | 16 | $34 (48 h) | $28 (58 h) |
| 5 | Freshwater | 12 | $19 (27 h) | $15 (32 h) | 12 | $24 (35 h) | $20 (42 h) |
| 6 | Hypersaline | 11 | $18 (25 h) | $14 (29 h) | 11 | $23 (32 h) | $19 (39 h) |
| 7 | Snow, ice, polar sea | 8 | $11 (16 h) | $9 (18 h) | 8 | $15 (21 h) | $12 (25 h) |
| 8 | Lichens, biocrusts, soil | 8 | $13 (17 h) | $10 (21 h) | 10 | $17 (24 h) | $14 (29 h) |
| 9 | Wastewater ponds | 11 | $22 (28 h) | $16 (34 h) | 15 | $27 (38 h) | $22 (46 h) |
| 10 | Symbiont hosts | 8 | $12 (15 h) | $9 (18 h) | 9 | $15 (22 h) | $12 (26 h) |
| 11 | *Emiliania* | 6 | $11 (15 h) | $9 (18 h) | 7 | $14 (20 h) | $12 (24 h) |
| 12 | Coral and jellyfish hosts (3 Gbp) | 3 | $3 (4 h) | $2 (4 h) | 3 | $4 (6 h) | $3 (7 h) |
| | **Total with setup** | **113** | **$180** | **$292** | **120** | **$245** | **$345** |

Batch costs on AWS include their egress before the 100 GB monthly credit, which the total takes off once. The Hetzner total includes its $148 setup fee, which is why its batches are cheaper than AWS spot but its total is not. Every machine and configuration is in [cloud_cost.csv](cloud_cost.csv).

## What each configuration needs

**B (cloud assembly):**
1. A cloud account. New AWS accounts start with low vCPU limits, so before the first session ask for a "Spot Instance Requests" quota of at least 32 vCPUs (64 for two machines); it is usually granted within a day.
2. A Linux build of bm-graph. Its source (mag-research) is only on the PC, so it needs to go into a private GitHub repository first.
3. A small runner change, which I can write: an `assemble-only` mode for the cloud machine, and an import on the PC that takes a finished graph and starts the job at binning.
4. Copying graphs back: 1 to 4 GB per job, a few minutes each.

**C and D (everything in the cloud):** as B, plus the solver, euk_qc, marker placement and host filter on Linux (the runner's tests already run on Linux in CI), and the databases rebuilt there: the DIAMOND protein set (12 to 25 GB), BUSCO lineages, PR2 and rbcL references, host sketches and the genome catalog. That is about 10 machine-hours and $10 to $15 once, plus a day or two of my work on scripts.

## Assumptions

- **Speed.** No job has run on these machines yet. The speed factors come from core counts and CPU generation: the PC's Threadripper 2970WX has 24 cores of a 2018 design, and its memory layout slows multi-threaded work; the cloud machines are 2023 to 2024 designs. Every cost scales with these factors, so the $5 test session is worth doing first. If cloud machines turn out only as fast as the PC, costs rise by about 70% on AWS.
- **Job hours** are the pilot forecast (447 h on the PC, range 275 to 796 h). Its own uncertainty applies here too.
- **Spot prices** change by the hour and differ between zones; the figures are the cheapest to typical zone on 2026-12-13. Spot hours carry 15% for redone work.
- **The exchange rate** for Hetzner is taken as $1.15 per euro, and VAT is not included.
- **Electricity** for the PC-only case assumes 300 W under load at $0.30/kWh.

To redo the numbers with measured speeds or new prices, edit `MACHINES` at the top of the script and run:

```
python research/cloud-cost/cloud_cost.py             # totals
python research/cloud-cost/cloud_cost.py --batches   # every batch on every machine
```

## Sources

- AWS EC2 on-demand and spot prices, us-east-1: DoiT spot pages for [c7a.8xlarge](https://www.doit.com/compute/spot/us-east-1/c7a.8xlarge), [c7a.16xlarge](https://www.doit.com/compute/spot/us-east-1/c7a.16xlarge), [m7a.8xlarge](https://www.doit.com/compute/spot/us-east-1/m7a.8xlarge), [r7a.4xlarge](https://www.doit.com/compute/spot/us-east-1/r7a.4xlarge); official list at [aws.amazon.com/ec2/pricing/on-demand](https://aws.amazon.com/ec2/pricing/on-demand/)
- Google Cloud C3D prices, us-central1: [c3d-standard-30](https://www.economize.cloud/resources/gcp/pricing/compute-engine/c3d-standard-30/), [c3d-highmem-30](https://www.economize.cloud/resources/gcp/pricing/compute-engine/c3d-highmem-30/); official [Spot VM pricing](https://cloud.google.com/spot-vms/pricing)
- Hetzner: [AX102](https://hetzner.com/dedicated-rootserver/ax102) and the [2026 price adjustment](https://docs.hetzner.com/general/infrastructure-and-availability/price-adjustment/)
- Free SRA downloads on AWS: [NCBI, SRA data on AWS](https://www.ncbi.nlm.nih.gov/sra/docs/sra-aws-download/) and the [AWS Open Data registry](https://registry.opendata.aws/ncbi-sra/)
- AWS egress, $0.09/GB after 100 GB a month: [egresscost.com](https://egresscost.com/aws/data-transfer-pricing) and the [AWS free tier announcement](https://aws.amazon.com/blogs/aws/aws-free-tier-data-transfer-expansion-100-gb-from-regions-and-1-tb-from-amazon-cloudfront-per-month); EBS gp3 at $0.08/GB-month: [AWS EBS pricing](https://aws.amazon.com/ebs/pricing)
