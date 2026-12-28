"""Synthetic genomes with known divergence, and a stand-in for the NCBI Datasets API."""

from __future__ import annotations

import io
import json
import random
import threading
import urllib.parse
import zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import pytest


def rand_seq(rng: random.Random, n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate(rng: random.Random, s: str, d: float) -> str:
    """Substitutions only, at rate d: the true identity is 1 - d."""
    out = list(s)
    for i in range(len(out)):
        if rng.random() < d:
            out[i] = rng.choice([c for c in "ACGT" if c != out[i]])
    return "".join(out)


def fragment(rng: random.Random, s: str, lo: int = 3000, hi: int = 40000) -> list[str]:
    out, i = [], 0
    while i < len(s):
        n = rng.randint(lo, hi)
        out.append(s[i:i + n])
        i += n
    return out


def write_fasta(path: Path, contigs, prefix: str = "c") -> Path:
    path = Path(path)
    with open(path, "w") as fh:
        for j, c in enumerate(contigs):
            fh.write(f">{prefix}{j} len={len(c)}\n")
            for i in range(0, len(c), 80):
                fh.write(c[i:i + 80] + "\n")
    return path


def ncbi_zip(acc: str, contigs) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("README.md", "NCBI Datasets")
        zf.writestr(f"ncbi_dataset/data/{acc}/{acc}_asm_genomic.fna",
                    "".join(f">{acc}_{j}\n{c}\n" for j, c in enumerate(contigs)))
        zf.writestr("ncbi_dataset/data/assembly_data_report.jsonl", "{}")
    return buf.getvalue()


class FakeNCBI:
    """Answers /genome/taxon/<t>/dataset_report (paged), /genome/accession/<a,b>/dataset_report
    and /genome/accession/<a>/download."""

    def __init__(self):
        self.reports: dict[str, list[dict]] = {}
        self.assemblies: list[dict] = []        # reports answered by accession only
        self.genomes: dict[str, list[str]] = {}
        self.fail: dict[str, int] = {}          # accession -> HTTP status to answer
        self.truncate: dict[str, int] = {}      # accession -> downloads still to cut short
        self.calls: list[str] = []
        self.page_size = 2
        fake = self

        class H(BaseHTTPRequestHandler):
            def log_message(self, *a):
                pass

            def do_GET(self):
                u = urllib.parse.urlparse(self.path)
                q = dict(urllib.parse.parse_qsl(u.query))
                parts = [urllib.parse.unquote(p) for p in u.path.split("/") if p]
                fake.calls.append(self.path)
                if parts[-1] == "dataset_report" and parts[-3] == "accession":
                    want = parts[-2].split(",")
                    known = fake.assemblies + [r for reps in fake.reports.values() for r in reps]
                    page = [r for r in known if r["accession"] in want]
                    data = json.dumps({"reports": page, "total_count": len(page)} if page else {}).encode()
                    self.send_response(200)
                    self.send_header("Content-Type", "application/json")
                elif parts[-1] == "dataset_report":
                    taxon = parts[-2]
                    reps = fake.reports.get(taxon)
                    if reps is None:
                        self.send_response(400 if taxon.startswith("Ambig") else 404)
                        self.end_headers()
                        return
                    start = int(q.get("page_token") or 0)
                    page = reps[start:start + fake.page_size]
                    body = {"reports": page, "total_count": len(reps)}
                    if start + fake.page_size < len(reps):
                        body["next_page_token"] = str(start + fake.page_size)
                    data = json.dumps(body).encode()
                    self.send_response(200)
                    self.send_header("Content-Type", "application/json")
                elif parts[-1] == "download":
                    acc = parts[-2]
                    if acc in fake.fail:
                        self.send_response(fake.fail[acc])
                        self.end_headers()
                        return
                    if acc not in fake.genomes:
                        self.send_response(404)
                        self.end_headers()
                        return
                    data = ncbi_zip(acc, fake.genomes[acc])
                    if fake.truncate.get(acc, 0) > 0:
                        fake.truncate[acc] -= 1
                        data = data[:len(data) // 2]
                    self.send_response(200)
                    self.send_header("Content-Type", "application/zip")
                else:
                    self.send_response(400)
                    self.end_headers()
                    return
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)

        self.server = ThreadingHTTPServer(("127.0.0.1", 0), H)
        self.url = f"http://127.0.0.1:{self.server.server_address[1]}/datasets/v2"
        self.thread = threading.Thread(target=self.server.serve_forever, daemon=True)
        self.thread.start()

    def close(self):
        self.server.shutdown()
        self.server.server_close()


def report(acc, organism, *, level="Scaffold", category="", bp=100000, n50=10000, paired="", strain="",
           camel=False, date="2020-01-01"):
    r = {"accession": acc, "current_accession": acc,
         "organism": {"organism_name": organism, "tax_id": 1234,
                      **({"infraspecific_names": {"strain": strain}} if strain else {})},
         "assembly_info": {"assembly_level": level, "assembly_name": "asm", "release_date": date,
                           **({"refseq_category": category} if category else {}),
                           **({"paired_assembly": {"accession": paired}} if paired else {})},
         "assembly_stats": {"total_sequence_length": str(bp), "contig_n50": n50}}
    if camel:
        r = {"accession": acc, "currentAccession": acc,
             "organism": {"organismName": organism, "taxId": 1234},
             "assemblyInfo": {"assemblyLevel": level, "assemblyName": "asm", "releaseDate": date},
             "assemblyStats": {"totalSequenceLength": str(bp), "contigN50": n50}}
    return r


@pytest.fixture
def fake_ncbi():
    f = FakeNCBI()
    yield f
    f.close()


@pytest.fixture(scope="session")
def genomes(tmp_path_factory):
    """Two unrelated 600 kb references, and bins derived from reference A."""
    rng = random.Random(11)
    d = tmp_path_factory.mktemp("genomes")
    a = rand_seq(rng, 600_000)
    b = rand_seq(rng, 600_000)
    out = {"dir": d, "A": a, "B": b}
    out["refA"] = write_fasta(d / "refA.fa", fragment(rng, a, 50_000, 200_000))
    out["refB"] = write_fasta(d / "refB.fa", fragment(rng, b, 50_000, 200_000))
    bins = d / "bins"
    bins.mkdir()
    for pct in (1, 3, 5, 8):
        write_fasta(bins / f"div{pct}.fa", fragment(rng, mutate(rng, a, pct / 100)))
    # 40% of A at 99%, the rest unrelated: a fragmentary match
    write_fasta(bins / "part40.fa", fragment(rng, mutate(rng, a[:240_000], 0.01) + rand_seq(rng, 360_000)))
    # 10% of A at 99%: a shared fragment, not the same species
    write_fasta(bins / "part10.fa", fragment(rng, mutate(rng, a[:60_000], 0.01) + rand_seq(rng, 540_000)))
    write_fasta(bins / "unrelated.fa", fragment(rng, rand_seq(rng, 500_000)))
    write_fasta(bins / "tiny.fa", [rand_seq(rng, 3000)])
    out["bins"] = bins
    return out
