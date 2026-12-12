"""Build the rbcL reference set from NCBI GenBank through E-utilities.

There is no curated pan-algal rbcL database comparable to PR2 for 18S, so the
reference is assembled from GenBank: every nucleotide record annotated with
an rbcL gene in the algal groups below, reduced to the rbcL coding sequence
(rettype=fasta_cds_na, so whole plastid genomes cost only their rbcL), with
each record's lineage taken from the NCBI Taxonomy and mapped onto the nine
PR2 ranks.

Runs anywhere NCBI is reachable, including native Windows; it needs only the
Python standard library. NCBI asks callers to identify themselves with an
e-mail address, and allows 3 requests a second without an API key or 10 with
one. Expect tens of thousands of sequences and a few minutes.
"""

from __future__ import annotations

import json
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterator

from .taxonomy import Lineage, normalise_lineage

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

ALGAL_GROUPS = [
    "Chlorophyta",
    "Prasinodermophyta",
    "Rhodophyta",
    "Glaucocystophyceae",
    "Stramenopiles",
    "Haptophyta",
    "Cryptophyceae",
    "Euglenida",
    "Chlorarachniophyceae",
    "Dinophyceae",
    "Streptophyta",
]
DEFAULT_QUERY = (
    "rbcL[Gene] AND ("
    + " OR ".join(f"{g}[Organism]" for g in ALGAL_GROUPS)
    + ") NOT Embryophyta[Organism]"
)

# NCBI clade names -> PR2 supergroups (NCBI has no 'supergroup' rank).
SUPERGROUP_BY_CLADE = {
    "Sar": "TSAR",
    "Stramenopiles": "TSAR",
    "Alveolata": "TSAR",
    "Rhizaria": "TSAR",
    "Viridiplantae": "Archaeplastida",
    "Rhodophyta": "Archaeplastida",
    "Glaucocystophyceae": "Archaeplastida",
    "Haptista": "Haptista",
    "Haptophyta": "Haptista",
    "Cryptophyceae": "Cryptista",
    "Discoba": "Excavata",
    "Euglenozoa": "Excavata",
    "Opisthokonta": "Obazoa",
    "Amoebozoa": "Amoebozoa",
}


@dataclass
class NcbiClient:
    email: str
    api_key: str | None = None
    tool: str = "algae_markers"
    fetch: Callable[[str, dict], bytes] | None = None  # injectable for tests
    retries: int = 4

    @property
    def delay(self) -> float:
        return 0.11 if self.api_key else 0.34

    def get(self, endpoint: str, params: dict) -> bytes:
        params = dict(params, tool=self.tool, email=self.email)
        if self.api_key:
            params["api_key"] = self.api_key
        if self.fetch is not None:
            return self.fetch(endpoint, params)
        data = urllib.parse.urlencode(params).encode()
        last: Exception | None = None
        for attempt in range(self.retries):
            time.sleep(self.delay * (1 + 3 * attempt))
            try:
                with urllib.request.urlopen(EUTILS + endpoint, data=data, timeout=120) as resp:
                    return resp.read()
            except Exception as exc:  # network errors, 429s, 5xx
                last = exc
        raise RuntimeError(f"NCBI {endpoint} failed after {self.retries} tries: {last}")


def parse_cds_fasta_header(header: str) -> tuple[str, dict[str, str]]:
    """'lcl|AB123.1_cds_BAC1.1_1 [gene=rbcL] [protein=...]' -> ('AB123.1', tags)."""
    first = header.split(None, 1)[0]
    acc = first.split("|", 1)[1] if "|" in first else first
    acc = acc.split("_cds_", 1)[0]
    tags: dict[str, str] = {}
    rest = header[len(first):]
    i = 0
    while True:
        s = rest.find("[", i)
        if s < 0:
            break
        e = rest.find("]", s)
        if e < 0:
            break
        key, _, val = rest[s + 1 : e].partition("=")
        tags[key.strip()] = val.strip()
        i = e + 1
    return acc, tags


def is_rbcl(tags: dict[str, str]) -> bool:
    gene = tags.get("gene", "").lower()
    if gene == "rbcl":
        return True
    prot = tags.get("protein", "").lower()
    return "ribulose" in prot and "large" in prot and "small" not in prot


def lineage_from_taxon_xml(taxon: ET.Element) -> Lineage:
    """Map one <Taxon> element of efetch db=taxonomy onto the PR2 ranks."""
    ranks: dict[str, str] = {}
    supergroup = ""
    entries = [(t.findtext("Rank") or "", t.findtext("ScientificName") or "") for t in taxon.findall("LineageEx/Taxon")]
    entries.append((taxon.findtext("Rank") or "", taxon.findtext("ScientificName") or ""))
    for rank, name in entries:
        if name in SUPERGROUP_BY_CLADE and not supergroup:
            supergroup = SUPERGROUP_BY_CLADE[name]
        if rank in ("superkingdom", "domain"):
            ranks["domain"] = name
        elif rank in ("phylum", "subphylum", "class", "order", "family", "genus", "species"):
            ranks.setdefault(rank, name)
    names = [
        ranks.get("domain", ""),
        supergroup,
        ranks.get("phylum", ""),
        ranks.get("subphylum", ""),
        ranks.get("class", ""),
        ranks.get("order", ""),
        ranks.get("family", ""),
        ranks.get("genus", ""),
        ranks.get("species", "").replace(" ", "_"),
    ]
    return normalise_lineage(names)


def parse_taxonomy_xml(xml_bytes: bytes) -> dict[str, Lineage]:
    root = ET.fromstring(xml_bytes)
    out = {}
    for taxon in root.findall("Taxon"):
        tid = taxon.findtext("TaxId")
        if tid:
            out[tid] = lineage_from_taxon_xml(taxon)
    return out


def _iter_fasta_text(text: str) -> Iterator[tuple[str, str]]:
    header, chunks = None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(chunks)
            header, chunks = line[1:].strip(), []
        elif header is not None:
            chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks)


def fetch_rbcl(
    client: NcbiClient,
    query: str = DEFAULT_QUERY,
    batch: int = 200,
    max_records: int | None = None,
    min_length: int = 500,
    log=print,
) -> list[tuple[str, str, Lineage]]:
    """Return (id, sequence, lineage) for every rbcL CDS matching `query`."""
    es = json.loads(client.get("esearch.fcgi", {"db": "nuccore", "term": query, "usehistory": "y",
                                                  "retmode": "json", "retmax": 0}))["esearchresult"]
    count = int(es["count"])
    if max_records:
        count = min(count, max_records)
    webenv, qk = es["webenv"], es["querykey"]
    log(f"NCBI: {es['count']} nucleotide records match; fetching {count}")

    acc_taxid: dict[str, str] = {}
    cds: list[tuple[str, str, str]] = []  # (acc, id, seq)
    for start in range(0, count, batch):
        n = min(batch, count - start)
        summ = json.loads(client.get("esummary.fcgi", {"db": "nuccore", "query_key": qk, "WebEnv": webenv,
                                                       "retstart": start, "retmax": n, "retmode": "json"}))
        res = summ.get("result", {})
        for uid in res.get("uids", []):
            doc = res.get(uid, {})
            acc = doc.get("accessionversion")
            if acc and doc.get("taxid"):
                acc_taxid[acc] = str(doc["taxid"])
        text = client.get("efetch.fcgi", {"db": "nuccore", "query_key": qk, "WebEnv": webenv,
                                          "retstart": start, "retmax": n, "rettype": "fasta_cds_na",
                                          "retmode": "text"}).decode("utf-8", "replace")
        per_acc: dict[str, int] = {}
        for header, seq in _iter_fasta_text(text):
            acc, tags = parse_cds_fasta_header(header)
            if not is_rbcl(tags) or len(seq) < min_length:
                continue
            per_acc[acc] = per_acc.get(acc, 0) + 1
            cds.append((acc, f"{acc}_rbcL{per_acc[acc]}", seq.upper()))
        log(f"NCBI: {min(start + n, count)}/{count} records, {len(cds)} rbcL sequences so far")

    taxids = sorted({acc_taxid[a] for a, _, _ in cds if a in acc_taxid})
    lineages: dict[str, Lineage] = {}
    for i in range(0, len(taxids), batch):
        xml_bytes = client.get("efetch.fcgi", {"db": "taxonomy", "id": ",".join(taxids[i : i + batch]),
                                               "retmode": "xml"})
        lineages.update(parse_taxonomy_xml(xml_bytes))

    out = []
    seen: set[tuple[str, str]] = set()
    for acc, rid, seq in cds:
        lin = lineages.get(acc_taxid.get(acc, ""))
        if lin is None:
            continue
        key = (lin[-1], seq)
        if key in seen:  # identical sequence from the same species
            continue
        seen.add(key)
        out.append((rid, seq, lin))
    log(f"NCBI: {len(out)} rbcL references after removing exact duplicates within species")
    return out


def write_lineage_fasta(path: Path, records: list[tuple[str, str, Lineage]]) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for rid, seq, lin in records:
            fh.write(f">{rid} {';'.join(lin)}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")
