# Host genomes for the pilot

Which host reference genomes the host-DNA screen uses for each pilot run, and one script that downloads them, sketches them and fills `[host]` in `pilot.toml`.

| File | What it is |
|---|---|
| `hosts.csv` | Every genome: short name, NCBI accession, assembly folder, download size, MD5, and why it was picked. `role` is `host` (sketched and screened against) or `check` (an algal symbiont used only to clean a host reference, see below) |
| `job_hosts.csv` | One row per shortlist run: the hosts it is screened against on top of human, and the reason. Every one of the 111 pilot runs has a row, including the ones that get human only |
| `prepare_hosts.py` | Download, symbiont check, sketch, `pilot.toml` |

Accessions, sizes and MD5s were read from NCBI (Datasets API and the genomes FTP site) on 13 December 2026.

## Run it on the PC

PowerShell or cmd, from anywhere; quote paths with spaces:

```
cd "C:\LLM Projects\Algae_ID\host_filter\hosts"
python prepare_hosts.py plan --shortlist "C:\LLM Projects\Algae_ID\research\pilot-shortlist\algae_pilot_shortlist.csv"
python prepare_hosts.py run --db "D:\Algae_Data\db\host" --config "C:\LLM Projects\Algae_ID\pilot_runner\pilot.toml" --threads 24
```

- `plan` lists what will be downloaded and which runs use each host, and touches nothing.
- `run` downloads about 2.0 GB from `ftp.ncbi.nlm.nih.gov` over HTTPS (no NCBI account, e-mail or API key needed), then sketches. Expect roughly half an hour after the download on 24 threads; most of it is human (3.1 Gb) and the two large dinoflagellate genomes used for the symbiont check. Peak memory is about 4 GB.
- It is safe to stop (Ctrl+C, Wi-Fi drop, restart) and run the same command again: downloads resume where they stopped, every file is checked against its MD5, and finished sketches are skipped. A host that fails is reported at the end and the others carry on.
- `--only human acropora_millepora` prepares just those hosts. `config` rewrites the `pilot.toml` tables from whatever sketches are present, without downloading.

What ends up in `D:\Algae_Data\db\host\`:

| Path | Contents |
|---|---|
| `<host>.hsk` | The host sketch that the pilot runner uses |
| `<host>.exclude.txt` | Contigs of that host's reference that are really algal symbiont, left out of its sketch |
| `genomes\*_genomic.fna.gz` | The downloaded assemblies (keep them: a sketch is rebuilt from them if the exclude list changes) |
| `symbiont_check\` | Symbiont sketches and the per-contig tables of the check |

## What it writes to pilot.toml

The `[host]`, `[host.sketches]`, `[host.by_habitat]` and `[host.by_job]` tables are replaced as a whole (the old file is kept as `pilot.toml.<date-time>.bak`); the rest of the file is left as it is. Your own `min_containment`, `min_hits`, `by_habitat` entries and any sketches of your own are kept. A host is only listed once its `.hsk` exists, so the runner's own check never fails on a missing sketch. With all sketches built it looks like this:

```toml
[host]
default = ["human"]
min_containment = 0.3
min_hits = 3

[host.sketches]
"human" = 'D:\Algae_Data\db\host\human.hsk'
"acropora_millepora" = 'D:\Algae_Data\db\host\acropora_millepora.hsk'
...

[host.by_habitat]

[host.by_job]
"SRR40544579" = ["paramecium_bursaria_186b", "paramecium_bursaria_dd1"]
"SRR10571397" = ["acropora_millepora"]
...
```

Jobs are matched by name, so `by_job` is used rather than `by_habitat`: the `symbiont_host` habitat mixes Paramecium, coral tissue and reef seawater, which need different hosts.

## Which runs get which host

| Runs | Sample | Hosts besides human | Notes |
|---|---|---|---|
| SRR40544579, SRR40544585, SRR40544580 (USA), DRR345594 (Japan) | *Paramecium bursaria* cultures | `paramecium_bursaria_186b`, `paramecium_bursaria_dd1` | *P. bursaria* is a complex of divergent cryptic species, so two strains. The Tree of Life *P. bursaria* assemblies (53 to 148 Mb) are flagged by NCBI as too large for the 27 to 30 Mb macronucleus, so they are not used |
| SRR10571397 | *Acropora millepora* tissue | `acropora_millepora` | Amil_v2.1, chromosome level |
| SRR10386858, SRR10386857 | *Cassiopea andromeda* | `cassiopea_andromeda` | The reference was built in the same BioProject as these runs |
| ERR15610487 | Sponge *Phorbas* cf. *fictitius* | `phorbas_fictitius` | Tree of Life assembly of the species |
| SRR11456919 | Lichen *Solorina crocea* (run title) | `solorina_crocea` | The MAG binned from this very run (GCA_964257125.1) is not used |
| SRR28386224, SRR28386221, SRR11456920 | Lichens *Peltigera aphthosa*, *P. britannica*, *P. venosa* | `peltigera_leucophlebia` | No clean genome of those three species. *P. leucophlebia* is the sister of *P. aphthosa*; for *P. venosa* it will catch little beyond conserved regions. The 88.8 Mb *P. aphthosa* MAG is about twice a *Peltigera* genome and may carry the Coccomyxa photobiont, so it is not used |
| SRR41519542 | Sponge *Endectyon hyle* | none | No genome in the species, genus or family; host DNA is left to the protein votes |
| SRR10948652, SRR10948661 | Moss and biocrust | none | Host plant not named and plant reads at 0.02% |
| SRR10694906, SRR10694917, SRR5052276, SRR24739291 | Coral-reef seawater | none | Water, not host tissue |
| The other 92 runs | Free-living samples and the 4 positive controls | none | |

Human is T2T-CHM13v2.0 (GCF_009914755.1), the complete human genome, screened in every job.

## The symbiont check

A host reference assembled from whole animals or lichen thalli can contain contigs of its own alga, and screening against such a reference would delete the alga the pilot is looking for. `euk_qc` already keeps host-matching contigs whose genes vote algal, but that guard cannot see non-coding DNA. So before sketching a host that has `checks` in `hosts.csv`, the script sketches those algae (Chlorella variabilis and Micractinium conductrix for Paramecium, Coccomyxa for the lichens, Symbiodinium microadriaticum and Cladocopium goreaui for the cnidarians) and screens the host reference against them with the same thresholds as the real screen. Matching host contigs go to `<host>.exclude.txt` and are left out of the host sketch (`host_filter build --exclude`). The script prints how much was left out and warns when it is more than 5% of the assembly, which would mean the accession is not really the host.

The check is symmetric with the screen: an alga too divergent from the check genome to be found in the host reference (below about 95% identity) is also too divergent to be removed by a host sketch that contains it. A strain that is close to the check genome is what both catch.

## Adding runs or hosts

- New runs (for example the second-wave host-genome shortlist): add rows to `job_hosts.csv` with `source` set to that shortlist's name and `hosts` as `;`-separated names from `hosts.csv`, then run `prepare_hosts.py run` again. Only the new hosts are downloaded.
- A new host: add a row to `hosts.csv`. `assembly_dir` is the folder name on `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/xxx/xxx/xxx/` (accession, underscore, assembly name), `file_bytes` and `md5` come from that folder's listing and `md5checksums.txt`. Add `checks` if the assembly could hold an alga.
- `plan --shortlist <csv>` lists runs of a shortlist that have no row yet; those are screened against human only.
- If NCBI replaces a file, the script accepts it when it matches NCBI's current MD5 and says so; update the row.

## Tests

`host_filter/tests/test_prepare_hosts.py` (run with the rest of `python -m pytest` in `host_filter`): every pilot run has a row, the manifest is consistent, a download cut off midway resumes with a range request (and starts again when the server ignores it), a corrupt file is downloaded again, a removed assembly gives a clear error, a host reference with a symbiont contig gets that contig excluded so that the alga screens clean and the host does not, and the `pilot.toml` tables pass the pilot runner's own config check, keep the user's settings, survive Windows line endings and are unchanged on a second run. No test touches the network.
