# host_filter: remove host DNA from algal bins

Samples from corals, sponges, lichens, aquatic plants, hydra and other photosymbiotic hosts are mostly host DNA. Some of it ends up in the bins, and a bin that is part coral can be mistaken for a new alga. This package finds those host contigs by comparing them with the host's reference genome, so they are removed before the eukaryote check grades the bin.

It is the nucleotide half of the host veto in `research/algae-adaptation-plan.md` section 3.3. The protein half already exists in `euk_qc` (PR 1): a contig whose genes hit Metazoa, Embryophyta or Fungi at 70% identity or more is removed. That half has a blind spot. Most of a coral or plant genome is repeats, introns and intergenic DNA with no protein hit at all, so those contigs stay in the bin as "eukaryote" or "unknown". A direct match to the host genome catches them, and it also catches the host's mitochondrion, which `euk_qc` would otherwise keep as the alga's.

Pure Python standard library (3.9 or newer), so it runs on native Windows like the rest of the pipeline. No aligner or Linux tool is needed.

## How it works

1. **`build`** reads a host reference genome once and keeps a fixed 1-in-100 sample of its 21-letter words (k-mers), chosen by hash so that the same word is always kept or always skipped in every sequence (FracMinHash). Both strands count. Simple repeats such as `ATATAT` or `CAGCAG` are never kept, because unrelated genomes share them. The sample is saved as a `.hsk` sketch file.
2. **`screen`** samples each contig the same way and counts how many of its sampled words are in each host sketch. That share is the contig's containment in the host genome. A contig is **host** when at least 30% of its sampled words (and at least 3) come from one host. When several hosts are screened, a host that passes both thresholds is always reported over one that does not, even if a coarse sketch shows a higher share on a tiny sample.
3. **`euk_qc --host-screen`** reads the screen's table and classifies those contigs as host before anything else, including the organelle rules. They go to `<bin>.removed.fa`, count towards the bin-level host veto (a bin that is half host or more is rejected), and are reported as `removed_host_kmer_bp`.

Containment falls steeply with sequence divergence. At k = 21, a contig at 99% identity to the reference keeps about 80% of its words, at 97% about 53%, at 95% about 34% and at 90% about 11%. So this screen catches the host species itself, or a very close relative. A host from a different genus than the reference is left to the protein votes, which still catch its genes. The screen therefore works best when the sample's host species has a reference genome, and a sample can be screened against several hosts at once.

### Safety: the host reference may contain algae

Reference assemblies of corals, anemones, sponges and lichens sometimes contain contigs from their algal symbionts. Screening against such a reference would remove the very alga being looked for. Two guards:

- In `euk_qc`, a contig that matches a host genome but whose genes vote for an algal lineage (Chlorophyta, Dinophyceae, diatoms and the rest of `algal_clades`) is **kept**, and the bin gets a `host_reference_conflict` flag naming the host. Turn this off with `"host_kmer_algal_guard": false` in a `euk_qc` params file.
- `build --exclude ids.txt` leaves listed reference sequences out of the sketch. The list must name contigs of the **host reference** (one id per line, first word of the FASTA header), not contigs of a sample. `build` warns when ids name no reference sequence, and stops with exit code 2 if none of them does. When a conflict flag shows up, find the reference contigs like this:

  ```
  python -m host_filter build --fasta conflict_contigs.fa --name conflict --out conflict.hsk
  python -m host_filter screen --contigs host_reference.fna.gz --sketch conflict.hsk --min-containment 0 --out ref_vs_conflict.tsv
  ```

  `conflict_contigs.fa` holds the bin's contigs that matched the host (call `host` in `host_screen.tsv`). `--min-containment 0` matters: a reference scaffold is often much longer than the bin's pieces of it, so only a small share of its words is in `conflict.hsk` and the default 0.3 would call it `clean`. With it, a row has call `host` when `host_hits` is at least `--min-hits` (default 3). Those rows are the reference contigs to add to the exclude list. Then rebuild the host sketch. `hosts/prepare_hosts.py` runs the same two steps for its symbiont check (`symbiont_check`), with the normal thresholds, because there the check genome is a whole genome and covers the scaffold.

- `build --subtract alga.hsk` leaves out k-mers that the host shares with an alga. Without it, a plant sketch calls a green alga's 18S contig host: 38 to 56% of the sampled words of five green algal 18S genes are in *Arabidopsis* rDNA, and an rRNA contig has no protein votes for the guard above to work with. `hosts/prepare_hosts.py` does this with each host's symbiont-check algae; a plant host without any (such as `zostera_marina`) is not protected.

## Use

```
set PYTHONPATH=C:\LLM Projects\Algae_ID\host_filter\src      (or: pip install -e host_filter)

python -m host_filter build --fasta "D:\Algae_Data\db\host\GCF_coral_genomic.fna.gz" --name acropora --out "D:\Algae_Data\db\host\acropora.hsk" --threads 24
python -m host_filter info "D:\Algae_Data\db\host\acropora.hsk"
python -m host_filter screen --contigs bins\ --sketch human.hsk acropora.hsk --out host_screen.tsv --threads 24
python -m euk_qc run --bins bins\ --out qc_out --host-screen host_screen.tsv ...
```

`screen` options: `--min-containment` (default 0.3), `--min-hits` (default 3), and `--clean-dir DIR`, which writes each input file without its host contigs (headers kept whole, so `depth=` survives) plus `<name>.host.fa`. It refuses a folder that holds the inputs, and two inputs with the same file name. That makes it usable on its own, for example on an assembly before an outside binner.

`screen` writes two tables:

| File | Columns |
|---|---|
| `host_screen.tsv` | `contig`, `bin` (input file name), `length`, `sampled` (sampled words at the best host's scale), `host_hits`, `containment`, `host` (best host), `call` (`host`, `clean`, or `unassessed` when none of the contig's words was sampled: pieces of a few hundred bp at scale 100, but about one 2 kb contig in eight against a scale-1000 sketch alone), `all_hosts` (`name:hits/sampled` for every host with a hit) |
| `host_screen.bins.tsv` | Per input file: `contigs`, `bp`, `host_contigs`, `host_bp`, `host_fraction`, `top_host` |

In the pilot runner this all happens inside the `qc` step once `[host]` is set in `pilot.toml` (see `pilot_runner/README.md`).

## Which host genomes

For the pilot, `hosts/prepare_hosts.py` does all of this: it downloads the chosen reference for every host-associated pilot run, leaves algal symbiont contigs out of them, sketches them and fills `[host]` in `pilot.toml`. See `hosts/README.md` for the run-by-run choices. For other samples, download references with NCBI Datasets (`datasets download genome taxon "<species>" --reference --include genome`) or from the genome project's own site, and sketch each once.

| Samples | Host references worth sketching |
|---|---|
| All | Human (GRCh38 or T2T-CHM13): lab and handling contamination |
| Corals and reef samples | The coral species sampled, or the closest with a genome (for example *Acropora*, *Pocillopora*, *Stylophora*, *Porites* species); the anemone *Exaiptasia* for symbiosis studies |
| Sponges | The sponge species sampled where one exists, for example *Amphimedon queenslandica* |
| Lichens | The fungal partner (mycobiont) of the lichen sampled |
| Green hydra, ciliates, sea slugs, flatworms | The host species, for example *Hydra viridissima*, *Paramecium bursaria* |
| Aquatic plants and plant-associated samples | The plant species; note that land-plant genomes carry pieces of plastid DNA, and the protein votes' green-alga-versus-land-plant rule in `euk_qc` still applies |

Sketch size and time, measured here on random sequence (real genomes give the same sizes; build time scales with genome size and threads):

| Host genome | Sketch (scale 100) | Build, 24 threads (estimate) | RAM while building |
|---|---|---|---|
| 100 Mb (measured, 4 threads) | 8 MB, 1.0 million hashes | 9 s | under 1 GB |
| 500 Mb coral | 40 MB | about 30 s | about 1 GB |
| 3.1 Gb human | 250 MB | 1 to 2 minutes | about 4 GB |

For very large genomes (the 32 Gb axolotl-sized salamander genomes, conifers), use `--scaled 1000` to keep the sketch and memory ten times smaller; the screen still samples about 1 word per kb of contig, enough for contigs of 5 kb and up.

Screening is fast: 30 Mb of contigs against a 100 Mb host took 2.4 s on 4 threads.

## Tests

```
cd host_filter
python -m pytest
```

20 tests, about 6 seconds, on synthetic genomes with known truth: sketch format round trip, strand and letter case independence, N splits, simple repeats left out, parallel build equal to single-thread build with chunk cuts inside sequences, gzipped references and `--exclude` (also from a list with a BOM, with a warning for ids not in the reference and an error when none is), bad and truncated sketch files; host contigs at 100%, 99% and 97% identity found and at 90% not, reverse strand, 1 kb host pieces, contigs with N runs, algal contigs with zero hits, a 70/30 alga-host chimera, two hosts at different scales (including a coarse sketch that must not hide a qualifying fine one), mixed k and duplicate contig ids refused, parallel screen equal to single-thread; the command line including `--clean-dir`, which refuses to overwrite inputs or let two inputs write the same file and clears an old host file; and one run of the screen feeding the real `euk_qc`, where a coral repeat contig and the coral mitochondrion are removed and the alga is kept. CI runs them on Windows and Linux.

## Not validated yet

- Thresholds (30% containment, 3 words) are set from the identity arithmetic above and synthetic tests, not from real host-associated bins. Check them on the first coral or lichen sample: look at `host_screen.tsv` for contigs between 10% and 40% containment.
- Not run on a real host reference genome yet. The first build of the human and coral references on the PC gives real times and memory.
- It does not filter reads before assembly. For samples that are mostly host (the "host genome" datasets of the second shortlist wave), removing host reads first would save assembly time and RAM, but that needs the host's full k-mer set or an aligner, not a sample; it is a separate step if those samples turn out to be worth it.
