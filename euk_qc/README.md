# euk_qc: eukaryote contamination and quality check for algal bins

A standalone rebuild of the eukaryote confirmation step in Ryan Xu's genome-discovery pipeline (`ry-xu/mag-research`), which his repo describes in one line and does not publish: *Tiara, compleasm with `eukaryota_odb12`, two-stage animal/plant host-DNA veto*. It is written from that description and the plan in `research/algae-adaptation-plan.md` section 3.3, and adapted for algae.

Pure Python standard library (3.9 or newer), no compiled parts, so it runs the same on native Windows and Linux. It does not run the heavy tools itself. It reads their outputs, so each tool can come from wherever it runs (Tiara in its own Python 3.9 env, DIAMOND as the official Windows binary, compleasm or BUSCO on Linux, or the ported `bm-qc`/`bm-scg-m4` scanner on Windows).

It does not touch the solver or the marker scanner. It runs on the bins they produce.

## What it checks, per bin

| Step | Xu (as described) | Here |
|---|---|---|
| Contig domain labels | Tiara | Tiara labels and protein taxon votes (DIAMOND), combined per contig |
| Organelles | Not described | Plastid and mitochondrial contigs are found from Tiara's second stage, from hits to organelle-encoded proteins, or from cyanobacteria- or alphaproteobacteria-like votes on a contig that is circular or at least 3x nuclear depth. They are written to separate FASTA files and are **not** counted as bacterial contamination |
| Prokaryote decontamination | Not described | Contigs voted Bacteria or Archaea (at least 2 loci), or labelled prokaryote by Tiara without eukaryote votes, are removed |
| Host veto, stage 1 | "Two-stage animal/plant veto" | Contig level, two ways. By genes: a contig is host when at least half its vote weight lies in Metazoa, Embryophyta or Fungi **and** the median identity of those hits is at least 70%. By DNA (with `--host-screen` from `host_filter`): a contig is host when at least 30% of its sampled 21-mers occur in a host reference genome. The DNA match catches host repeats and non-coding DNA that have no protein hits, and the host's own mitochondrion, so it is applied before the organelle rules. A DNA match on a contig whose genes vote algal is kept and flagged `host_reference_conflict`, since host assemblies can contain symbiont contigs. Host contigs are removed from the bin |
| Host veto, stage 2 | | Bin level: rejected when host contigs were at least half the input, or the remaining contigs are still dominated by a host clade at high identity. At low identity it only flags, because that is what a streptophyte alga looks like |
| Green alga vs land plant | Not described | Each locus votes with the LCA of its hits within 10% of the best bitscore, so a gene that hits *Arabidopsis* and *Chlamydomonas* equally votes Viridiplantae, not Embryophyta. Low-identity land-plant hits never count as host |
| Completeness and duplication | compleasm, `eukaryota_odb12` | Any BUSCO-style table (BUSCO 5/6, compleasm, or a generic `marker contig start end` table from the Windows scanner), **recomputed after cleaning**, so markers on removed bacterial contigs do not count. Before and after are both reported |
| Diploids | Not described (handled in his solver) | Duplicated markers whose copies all sit at 70% of nuclear depth or less look like haplotigs of a heterozygous diploid. They are reported separately and, by default, not counted as contamination |
| Chimera (GUNC for eukaryotes) | None exists | On the cleaned contigs, the share of taxonomically assigned bp outside the dominant clade at domain, kingdom and phylum (fail above 5% and 50 kb), and class (warning above 10%). Unassigned contigs are neutral, so a novel alga with few database hits is "not assessable" rather than failed |
| Two algae in one bin | | Duplicated markers whose copies sit on contigs of different phyla raise `may_hold_two_eukaryotes` |
| Algal identity | Not described | `alga` (algal lineage and at least 20 kb of plastid), `algal_lineage_no_plastid`, `plastid_bearing_unplaced`, `not_algal`, or `undetermined` |
| Hold-out grading | Xu's discipline for prokaryotes | `--marker-subset` grades with only the hold-out half of a marker set, so the markers that guided binning do not grade it |

Tiers (all thresholds in `src/euk_qc/params.py`, overridable with `--config params.json`):

- **HQ**: completeness at least 90%, effective duplication under 5%, plus a nuclear 18S or 28S rRNA (as in Xu's `bm-qc` eukaryote HQ tier; switch off with `"hq_requires_rrna": false`).
- **MQ**: completeness at least 50%, effective duplication at most 10%.
- **LQ**: passes the checks but below MQ.
- **rejected**: host veto, chimera fail, or not a eukaryote bin (eukaryote-labelled bp under half of eukaryote plus prokaryote-labelled bp).
- Xu's "strict" score (completeness minus 5 times duplication) is reported as `strict_score`.

## Use

```
pip install -e euk_qc            # or: set PYTHONPATH=euk_qc\src  (Windows)  /  export PYTHONPATH=euk_qc/src

python -m euk_qc commands --bin bin.fa     # prints the Tiara, DIAMOND, compleasm/BUSCO and barrnap commands

python -m euk_qc run --bins bins/ --out qc_out \
    --tiara tiara_out.txt \
    --diamond bins.diamond.tsv --taxdump taxdump/ \
    --organelle-subjects organelle_proteins.tsv \
    --markers compleasm_out/ --rrna bins.rrna.gff
```

Inputs, all optional except `--bins`:

| Option | Format |
|---|---|
| `--bins` | FASTA files or folders (`.fa .fna .fasta`, gzipped too). Depth and circularity are read from headers (`depth=`, `cov=`, `multi=`, SPAdes `_cov_`, `circular=true`) unless `--depth` / `--circular` are given |
| `--tiara` | Tiara `out.txt` (one file for all bins is fine) |
| `--diamond` | DIAMOND `--outfmt 6 qseqid sseqid pident length qstart qend evalue bitscore staxids`. blastx on contigs (hits are grouped into loci by position) or blastp on predicted proteins (Prodigal `contig_N` or MetaEuk `T|contig|...` ids). Change the column list with `--diamond-columns` |
| `--taxdump` or `--lineages` | NCBI `nodes.dmp` + `names.dmp`, or a TSV `key <tab> d__...;k__...;p__...;Embryophyta;c__...` keyed by taxid or subject id |
| `--organelle-subjects` | TSV `subject <tab> plastid|mitochondrion` for organelle-encoded reference proteins |
| `--markers` | One table, or a folder holding `<bin>.full_table.tsv`, `<bin>.tsv` or `<bin>/**/full_table.tsv`. `--markers-format generic` with `--marker-list` for the Windows scanner's hit list |
| `--rrna` | barrnap GFF3 or `contig <tab> type` |
| `--host-screen` | `host_filter screen` per-contig TSV (see `host_filter/README.md`). Thresholds: `--host-kmer-min-containment` (0.3), `--host-kmer-min-hits` (3) |

Outputs in `--out`: `summary.tsv` (one row per bin), `<bin>.qc.json` (everything), `<bin>.contigs.tsv` (each contig's class and the reason), `<bin>.nuclear.fa`, `<bin>.plastid.fa`, `<bin>.mitochondrion.fa`, `<bin>.removed.fa`, and `params.json` with the exact thresholds used.

### Organelles outside the bins: `euk_qc organelles`

Plastids and mitochondria sit at 10 to 1,000 times nuclear depth, so a depth binner often puts them in small bins of their own or emits them as closed circles, away from their nucleus. `run` only sees organelle contigs that stayed inside a nuclear bin. `organelles` handles the rest of a sample:

```
python -m euk_qc organelles --seqs small_bins_and_circles/ --out org_out \
    --bins-summary qc_out/summary.tsv --circular-glob "ns1circ*" \
    --diamond hits.tsv --taxdump taxdump/ --organelle-subjects organelle_proteins.tsv --tiara tiara_out.txt
```

1. **Typing.** Each contig gets the same rules as inside a bin (host DNA first, then organelle-protein hits, Tiara, cyanobacteria- or alphaproteobacteria-like votes on a circular or deep contig). "Deep" here means at least 3x the deepest nuclear bin in the sample. A circular or deep contig whose DIAMOND votes say eukaryote (Tiara alone is not enough: deep nuclear repeats have no genes) but name no organelle is `organelle_untyped`: an organelle, type unknown. A linear file over 1 Mb is never untyped organelle. A file is a plastid, mitochondrion or untyped organelle when organelle contigs make up most of its length.
2. **Pairing with a nuclear bin.** By lineage first: the consensus of the organelle genes' *eukaryote* hits (cyanobacterial and alphaproteobacterial hits say nothing about which alga it is) against each non-rejected bin's lineage in `summary.tsv`, domain to class. The bin agreeing to the deepest rank, at least phylum, wins; a tie is left unpaired and the candidates listed. A bin naming a different taxon at a shared rank is never a candidate, so a coral mitochondrion is not paired with a green alga. An untyped organelle is paired only by lineage. A plastid or mitochondrion with no lineage to phylum or deeper is paired only when the sample has exactly one candidate (one algal bin for a plastid) and the organelle is deeper than that nucleus; that pairing is flagged when the only evidence is bacteria-like votes, since a bacterial plasmid looks the same.

Outputs: `organelles.tsv` (one row per file: type, size, depth, circular, lineage, paired bin and why), `organelle_contigs.tsv` (each contig's class and reason), `paired.tsv` (per nuclear bin: paired plastid, mitochondrion and untyped bp and files), `<bin>.paired_plastid.fa`, `<bin>.paired_mitochondrion.fa`, `<bin>.paired_untyped.fa`, and `unpaired.<type>.fa`.

Pairing across samples by co-occurrence is not done: it needs the same organelle in many samples.

**The organelle protein list.** Typing works best with `--organelle-subjects`, a list of the organelle-encoded proteins in the DIAMOND database. Without it, a plastid whose genes hit the alga itself is only `organelle_untyped` (the placement step can still call it a plastid from its rbcL or plastid 16S). To make one, add the RefSeq organelle proteins to the database and list them:

```
# from https://ftp.ncbi.nlm.nih.gov/refseq/release/plastid/ and .../mitochondrion/
python -m euk_qc organelle-subjects --plastid plastid.1.protein.faa.gz --mitochondrion mitochondrion.1.protein.faa.gz --out organelle_proteins.tsv
```

Memory: the full NCBI taxonomy takes about 1 GB in Python; DIAMOND hits are held only for contigs in the given bins. Well within 64 GB.

## Tests

```
cd euk_qc
python -m pytest
```

64 tests: every parser against its tool's real output format, and synthetic bins with known truth for each rule above (clean alga, bacterial contamination with shared markers, a deep cyanobacteria-like plastid, a circular mitochondrion, coral host contigs, a host-dominated bin, tied land-plant and green-alga hits, a divergent streptophyte, two algae from different phyla, a novel alga with few hits, a heterozygous diploid, a bacterial bin, short contigs), and six for the host-genome screen (non-coding coral contigs removed only with the screen, the host mitochondrion, the algal-genes guard and turning it off, a bin made mostly of sponge, host contigs left out of the nuclear depth, the table reader). Eighteen cover `organelles`: two algae each getting their own plastid circle and a linear mitochondrion, a same-class tie left unpaired, a diatom plastid never paired with a green alga, rejected bins left out, a lone algal bin with and without enough depth, untyped organelles from eukaryote votes on a circle or a deep fragment (and a shallow nuclear fragment left alone), a bacterial small bin, a coral mitochondrion, a sample with no nuclear bins, deep Tiara-only repeats and a 1.5 Mb deep bin not called organelles, a circle glob that includes `.fa`, a too-shallow lineage, a host mitochondrion with a kingdom-only lineage, a circle with no evidence still reported as a circle, and the protein-list helper. CI runs them on Windows and Linux.

## Not validated yet

The thresholds are first guesses from the plan, checked only on synthetic bins. Before the pilot they should be calibrated on real bins with known answers: the T1 (*O. tauri*), T2 (pond, *N. oceanica*), T4 (*Chlamydomonas*) and T5 (plant host) tiers of the solver test kit are the obvious set. Things to watch there: how many contigs DIAMOND can assign at all for each alga (this sets whether the chimera check is assessable), whether the 70% identity host rule is right for coral and lichen hosts, and the haplotig depth rule on the diploid diatom (T7).
