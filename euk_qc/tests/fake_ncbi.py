"""A tiny mirror of the NCBI and EukProt files that build-db downloads, laid out
under the same paths, served over HTTP from a thread. Real taxids and the real
file formats (taxdump, assembly_summary_refseq.txt, RefSeq protein FASTA,
EukProt metadata and archive) so the parsers meet what they will meet on the PC."""

from __future__ import annotations

import gzip
import hashlib
import http.server
import io
import os
import random
import tarfile
import threading
from functools import partial
from pathlib import Path

# taxid, parent, rank, name
NODES = [
    (1, 1, "no rank", "root"),
    (131567, 1, "no rank", "cellular organisms"),
    (2759, 131567, "domain", "Eukaryota"),
    (33090, 2759, "kingdom", "Viridiplantae"),
    (3041, 33090, "phylum", "Chlorophyta"),
    (3166, 3041, "class", "Chlorophyceae"),
    (3042, 3166, "order", "Chlamydomonadales"),
    (3051, 3042, "family", "Chlamydomonadaceae"),
    (3052, 3051, "genus", "Chlamydomonas"),
    (3055, 3052, "species", "Chlamydomonas reinhardtii"),
    (35493, 33090, "phylum", "Streptophyta"),
    (3193, 35493, "clade", "Embryophyta"),
    (3398, 3193, "class", "Magnoliopsida"),
    (3699, 3398, "order", "Brassicales"),
    (3700, 3699, "family", "Brassicaceae"),
    (3701, 3700, "genus", "Arabidopsis"),
    (3702, 3701, "species", "Arabidopsis thaliana"),
    (3705, 3700, "genus", "Brassica"),
    (3708, 3705, "species", "Brassica napus"),
    (2696291, 2759, "phylum", "Bacillariophyta"),
    (2849, 2696291, "genus", "Phaeodactylum"),
    (2850, 2849, "species", "Phaeodactylum tricornutum"),
    (543769, 2759, "clade", "Rhizaria"),
    (227085, 543769, "genus", "Bigelowiella"),
    (227086, 227085, "species", "Bigelowiella natans"),
    (33154, 2759, "clade", "Opisthokonta"),
    (33208, 33154, "kingdom", "Metazoa"),
    (7711, 33208, "phylum", "Chordata"),
    (7742, 7711, "clade", "Vertebrata"),
    (40674, 7742, "class", "Mammalia"),
    (9443, 40674, "order", "Primates"),
    (9606, 9443, "species", "Homo sapiens"),
    (6073, 33208, "phylum", "Cnidaria"),
    (6127, 6073, "genus", "Acropora"),
    (45264, 6127, "species", "Acropora millepora"),
    (4751, 33154, "kingdom", "Fungi"),
    (4890, 4751, "phylum", "Ascomycota"),
    (4892, 4890, "order", "Saccharomycetales"),
    (4932, 4892, "species", "Saccharomyces cerevisiae"),
    (2, 131567, "domain", "Bacteria"),
    (1224, 2, "phylum", "Pseudomonadota"),
    (543, 1224, "family", "Enterobacteriaceae"),
    (561, 543, "genus", "Escherichia"),
    (562, 561, "species", "Escherichia coli"),
    (620, 543, "genus", "Shigella"),
    (623, 620, "species", "Shigella flexneri"),
    (999001, 1224, "genus", "Candidatus Nofamilia"),          # no family or order in its lineage
    (999002, 999001, "species", "Candidatus Nofamilia alpha"),
    (999003, 999001, "species", "Candidatus Nofamilia beta"),
    (999010, 6073, "genus", "Homonyma"),                       # a cnidarian genus ...
    (999011, 3041, "genus", "Homonyma"),                       # ... and a green-algal one of the same name
    (1117, 2, "phylum", "Cyanobacteriota"),
    (10239, 1, "superkingdom", "Viruses"),
    (10292, 10239, "family", "Herpesviridae"),
    (10298, 10292, "species", "Human alphaherpesvirus 1"),
    (181082, 10239, "species", "Chlorella virus PBCV1"),
    (1142, 1117, "genus", "Synechocystis"),
    (1148, 1142, "species", "Synechocystis sp. PCC 6803"),
]
MERGED = {99999: 562}           # an assembly row still carries a merged taxid
SYNONYMS = {"Chlamydomonas smithii": 3055}

AA = "ACDEFGHIKLMNPQRSTVWY"

# accession, taxid, species_taxid, organism, category, level, date, version_status, has_file, n_proteins
ASSEMBLIES = [
    ("GCF_000002595.2", 3055, 3055, "Chlamydomonas reinhardtii", "reference genome", "Chromosome", "2017/12/01", "latest", True, 30),
    ("GCF_000150955.2", 2850, 2850, "Phaeodactylum tricornutum", "reference genome", "Chromosome", "2010/01/01", "latest", True, 30),
    ("GCF_000001735.4", 3702, 3702, "Arabidopsis thaliana", "reference genome", "Chromosome", "2018/03/01", "latest", True, 30),
    # same family as Arabidopsis: must not be picked
    ("GCF_020379485.1", 3708, 3708, "Brassica napus", "na", "Chromosome", "2021/10/01", "latest", True, 30),
    # an unannotated assembly (protein_coding_gene_count 0) is never a candidate
    ("GCF_900000001.1", 3708, 3708, "Brassica napus", "reference genome", "Complete Genome", "2024/01/01", "latest", False, 0),
    ("GCF_000001405.40", 9606, 9606, "Homo sapiens", "reference genome", "Chromosome", "2022/02/03", "latest", True, 30),
    # coral: best candidate has no protein file on the server -> falls back to the second
    ("GCF_004143615.1", 45264, 45264, "Acropora millepora", "reference genome", "Chromosome", "2019/01/01", "latest", False, 30),
    ("GCF_013753865.1", 45264, 45264, "Acropora millepora", "na", "Scaffold", "2020/07/01", "latest", True, 30),
    ("GCF_000146045.2", 4932, 4932, "Saccharomyces cerevisiae S288C", "reference genome", "Complete Genome", "2014/12/17", "latest", True, 30),
    # E. coli (merged taxid) and Shigella share Enterobacteriaceae: one pick, the complete reference
    ("GCF_000005845.2", 99999, 562, "Escherichia coli str. K-12", "reference genome", "Complete Genome", "2013/09/26", "latest", True, 30),
    ("GCF_000006925.2", 623, 623, "Shigella flexneri 2a", "na", "Complete Genome", "2003/01/01", "latest", True, 30),
    # no family: grouped at the next rank up (phylum), so one of the two
    ("GCF_900000002.1", 999002, 999002, "Candidatus Nofamilia alpha", "na", "Contig", "2020/01/01", "latest", True, 5),
    ("GCF_900000003.1", 999003, 999003, "Candidatus Nofamilia beta", "na", "Complete Genome", "2019/01/01", "latest", True, 5),
    ("GCF_000009725.1", 1148, 1148, "Synechocystis sp. PCC 6803", "reference genome", "Complete Genome", "2003/05/01", "latest", True, 30),
    # a viral assembly: viruses come from the RefSeq release viral division instead
    ("GCF_000859985.2", 10298, 10298, "Human alphaherpesvirus 1", "reference genome", "Complete Genome", "2009/01/01", "latest", False, 0),
    # replaced version: ignored
    ("GCF_000001405.39", 9606, 9606, "Homo sapiens", "na", "Chromosome", "2019/02/28", "replaced", True, 30),
]

SUMMARY_COLUMNS = ["assembly_accession", "bioproject", "biosample", "wgs_master", "refseq_category", "taxid",
                   "species_taxid", "organism_name", "infraspecific_name", "isolate", "version_status",
                   "assembly_level", "release_type", "genome_rep", "seq_rel_date", "asm_name", "asm_submitter",
                   "gbrs_paired_asm", "paired_asm_comp", "ftp_path", "excluded_from_refseq",
                   "relation_to_type_material", "asm_not_live_date", "assembly_type", "group", "genome_size",
                   "genome_size_ungapped", "gc_percent", "replicon_count", "scaffold_count", "contig_count",
                   "annotation_provider", "annotation_name", "annotation_date", "total_gene_count",
                   "protein_coding_gene_count", "non_coding_gene_count", "pubmed_id"]

EUKPROT = [
    # EukProt_ID, Name_to_Use, Genus_UniEuk, Taxonomy_UniEuk
    ("EP00001", "Chlamydomonas_reinhardtii", "Chlamydomonas", "Eukaryota;Archaeplastida;Chloroplastida;Chlorophyta;Chlorophyceae;Chlamydomonas"),
    ("EP00002", "Bigelowiella_natans", "Bigelowiella", "Eukaryota;TSAR;Rhizaria;Cercozoa;Chlorarachnea;Bigelowiella"),
    ("EP00003", "Homo_sapiens", "Homo", "Eukaryota;Amorphea;Obazoa;Opisthokonta;Holozoa;Metazoa;Homo"),
    ("EP00004", "Chlorophyta_sp_XYZ", "N/A", "Eukaryota;Archaeplastida;Chloroplastida;Chlorophyta"),
    ("EP00005", "Homonyma_sp_A1", "Homonyma", "Eukaryota;Archaeplastida;Chloroplastida;Chlorophyta;Homonyma"),
    # really a diatom's proteins (params.MISLABELLED_EUKPROT_SETS)
    ("EP00970", "Alexandrium_tamarense", "Alexandrium", "Eukaryota;Diaphoretickes;Sar;Alveolata;Dinophyceae;Alexandrium"),
]


def protein(rng: random.Random, n: int = 250) -> str:
    return "M" + "".join(rng.choice(AA) for _ in range(n - 1))


def _gz(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="ascii") as fh:
        fh.write(text)


def _dir_of(acc: str, asm_name: str) -> str:
    digits = acc.split("_")[1].split(".")[0]
    return f"genomes/all/GCF/{digits[0:3]}/{digits[3:6]}/{digits[6:9]}/{acc}_{asm_name}"


def build_mirror(root: Path, base_url: str, seed: int = 7) -> dict:
    """Writes the mirror; returns the protein sequences per source, for checks."""
    rng = random.Random(seed)
    root = Path(root)
    truth: dict = {"proteins": {}, "organelle": {}}

    # taxdump
    nodes = "".join(f"{t}\t|\t{p}\t|\t{r}\t|\t\t|\t0\t|\t0\t|\t1\t|\t0\t|\t1\t|\t0\t|\t0\t|\t0\t|\t\t|\n"
                    for t, p, r, _ in NODES)
    names = "".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, _, _, n in NODES)
    names += "".join(f"{t}\t|\t{n}\t|\t\t|\tsynonym\t|\n" for n, t in SYNONYMS.items())
    merged = "".join(f"{a}\t|\t{b}\t|\n" for a, b in MERGED.items())
    tax = root / "pub" / "taxonomy"
    tax.mkdir(parents=True, exist_ok=True)
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tar:
        for fname, text in (("nodes.dmp", nodes), ("names.dmp", names), ("merged.dmp", merged),
                            ("delnodes.dmp", ""), ("division.dmp", "")):
            data = text.encode()
            info = tarfile.TarInfo(fname)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    (tax / "taxdump.tar.gz").write_bytes(buf.getvalue())
    (tax / "taxdump.tar.gz.md5").write_text(f"{hashlib.md5(buf.getvalue()).hexdigest()}  taxdump.tar.gz\n")

    # assembly summary + protein files
    lines = ["#   See ftp://ftp.ncbi.nlm.nih.gov/genomes/README_assembly_summary.txt for a description of the columns",
             "#" + "\t".join(SUMMARY_COLUMNS)]
    for acc, taxid, sp, org, cat, level, date, status, has_file, n in ASSEMBLIES:
        asm_name = "ASM" + acc.split("_")[1].split(".")[0][-4:] + "v1"
        d = _dir_of(acc, asm_name)
        row = dict.fromkeys(SUMMARY_COLUMNS, "na")
        row.update(assembly_accession=acc, refseq_category=cat, taxid=str(taxid), species_taxid=str(sp),
                   organism_name=org, version_status=status, assembly_level=level, seq_rel_date=date,
                   asm_name=asm_name, ftp_path=f"https://ftp.ncbi.nlm.nih.gov/{d}" + ("/" if taxid == 2850 else ""), excluded_from_refseq="",
                   protein_coding_gene_count=str(n))
        lines.append("\t".join(row[c] for c in SUMMARY_COLUMNS))
        if has_file:
            seqs = {f"{'WP' if taxid in (562, 99999, 623, 1148) else 'XP'}_{rng.randrange(10**9):09d}.1": protein(rng)
                    for i in range(n)}
            if acc == "GCF_000002595.2":       # a plastid protein also annotated in the nuclear assembly
                seqs["YP_000000001.1"] = protein(rng)
                truth["shared_organelle"] = "YP_000000001.1"
            truth["proteins"][acc] = seqs
            _gz(root / d / f"{acc}_{asm_name}_protein.faa.gz",
                "".join(f">{k} hypothetical protein [{org}]\n{v}*\n" for k, v in seqs.items()))
    (root / "genomes" / "ASSEMBLY_REPORTS").mkdir(parents=True, exist_ok=True)
    (root / "genomes" / "ASSEMBLY_REPORTS" / "assembly_summary_refseq.txt").write_text("\n".join(lines) + "\n")

    # RefSeq release organelle divisions
    shared = truth["proteins"]["GCF_000002595.2"]["YP_000000001.1"]
    pl = {"YP_000000001.1": ("Chlamydomonas reinhardtii", shared),
          "YP_000000002.1": ("Bigelowiella natans", protein(rng)),
          "YP_000000003.1": ("Chlamydomonas smithii", protein(rng)),       # synonym
          "YP_000000004.1": ("Notareal organismus", protein(rng))}          # unresolved
    mt = {"YP_000000101.1": ("Homo sapiens", protein(rng)),
          "YP_000000102.1": ("Acropora millepora", protein(rng))}
    vir = {"YP_000000201.1": ("Human alphaherpesvirus 1", protein(rng)),
           "YP_000000202.1": ("Chlorella virus PBCV1", protein(rng)),
           "YP_000000203.1": ("Unnamed phage X", protein(rng)),
           # the same accession as a mitochondrial protein, a later version: must go in once
           "YP_000000101.2": ("Homo sapiens", protein(rng))}
    truth["viral"] = vir
    for div, prots, k in (("plastid", pl, 1), ("mitochondrion", mt, 1), ("viral", vir, 1)):
        _gz(root / "refseq" / "release" / div / f"{div}.{k}.protein.faa.gz",
            "".join(f">{sid} photosystem protein ({div}) [{org}]\n{s}\n" for sid, (org, s) in prots.items()))
        (root / "refseq" / "release" / div / f"{div}.{k}.1.genomic.fna.gz").write_bytes(b"")
        if div != "viral":
            truth["organelle"].update({sid: (div, org, s) for sid, (org, s) in prots.items()})

    # EukProt
    ep = root / "eukprot"
    ep.mkdir(parents=True, exist_ok=True)
    cols = ["EukProt_ID", "Name_to_Use", "Strain", "Previous_Names", "Replaces_EukProt_ID", "Genus_UniEuk",
            "Epithet_UniEuk", "Supergroup_UniEuk", "Taxogroup1_UniEuk", "Taxogroup2_UniEuk", "Taxonomy_UniEuk",
            "Merged_Strains", "Data_Source_URL", "Data_Source_Name", "Paper_DOI", "Actions_Prior_to_Use",
            "Data_Source_Type", "Notes"]
    rows = ["\t".join(cols)]
    buf = io.BytesIO()
    truth["eukprot"] = {}
    with tarfile.open(fileobj=buf, mode="w:gz") as tar:
        info = tarfile.TarInfo("proteins")
        info.type = tarfile.DIRTYPE
        tar.addfile(info)
        for eid, name, genus, lin in EUKPROT:
            r = dict.fromkeys(cols, "N/A")
            r.update(EukProt_ID=eid, Name_to_Use=name, Genus_UniEuk=genus, Taxonomy_UniEuk=lin)
            rows.append("\t".join(r[c] for c in cols))
            seqs = {f"{eid}_P{i:06d}": protein(rng) for i in range(1, 11)}
            if eid == "EP00002":       # TransDecoder-style isoforms: DIAMOND's own id parsing would merge them
                seqs.update({f"{eid}_g1.t1": protein(rng), f"{eid}_g1.t2": protein(rng)})
            truth["eukprot"][eid] = seqs
            data = "".join(f">{k} {eid} {name}\n{v}*\n" for k, v in seqs.items()).encode()
            info = tarfile.TarInfo(f"proteins/{eid}_{name}.fasta")
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    (ep / "metadata.txt").write_text("\n".join(rows) + "\n")
    (ep / "proteins.tgz").write_bytes(buf.getvalue())
    truth["eukprot_size"] = len(buf.getvalue())
    return truth


class RangeHandler(http.server.SimpleHTTPRequestHandler):
    """Static files with byte-range support (as NCBI and figshare's S3 have)."""

    def log_message(self, *a):
        pass

    def send_head(self):
        rng = self.headers.get("Range")
        path = self.translate_path(self.path)
        if not rng or not os.path.isfile(path):
            return super().send_head()
        start = int(rng.split("=")[1].split("-")[0])
        size = os.path.getsize(path)
        if start >= size:
            self.send_error(416)
            return None
        f = open(path, "rb")
        f.seek(start)
        self.send_response(206)
        self.send_header("Content-Type", "application/octet-stream")
        self.send_header("Content-Range", f"bytes {start}-{size - 1}/{size}")
        self.send_header("Content-Length", str(size - start))
        self.end_headers()
        return f


def serve(root: Path):
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), partial(RangeHandler, directory=str(root)))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, f"http://127.0.0.1:{srv.server_address[1]}"


def ps_check() -> int:
    """Runs scripts/build_qc_db.ps1 against this mirror (CI, Windows PowerShell)."""
    import shutil
    import subprocess
    import sys
    import tempfile
    work = Path(tempfile.mkdtemp())
    srv, url = serve(work / "mirror")
    truth = build_mirror(work / "mirror", url)
    script = Path(__file__).resolve().parents[1] / "scripts" / "build_qc_db.ps1"
    shell = shutil.which("powershell") or shutil.which("pwsh")
    diamond = os.environ.get("DIAMOND") or shutil.which("diamond")
    cmd = [shell, "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", str(script),
           "-DbDir", str(work / "db"), "-Diamond", diamond, "-Python", sys.executable, "-Threads", "2",
           "--ncbi-base", url, "--eukprot-proteins-url", f"{url}/eukprot/proteins.tgz",
           "--eukprot-metadata-url", f"{url}/eukprot/metadata.txt", "--eukprot-size", str(truth["eukprot_size"])]
    print(" ".join(cmd), flush=True)
    code = subprocess.run(cmd).returncode
    srv.shutdown()
    ok = code == 0 and (work / "db" / "algae_ref.dmnd").is_file() and \
        (work / "db" / "organelle_subjects.tsv").is_file() and (work / "db" / "taxdump" / "names.dmp").is_file()
    print("build_qc_db.ps1:", "ok" if ok else f"FAILED (exit {code})")
    return 0 if ok else 1


if __name__ == "__main__":
    import sys
    if "--ps-check" in sys.argv:
        sys.exit(ps_check())
