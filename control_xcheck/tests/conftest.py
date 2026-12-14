"""Stand-ins for datasets, skani, Tiara, compleasm and EukCC, so the whole run is tested offline.

They write their real tools' output formats (checked against compleasm 0.2.10, EukCC 2.3.1,
Tiara 1.0.3 and skani 0.4.0). Sequences are random but fixed per accession, and every contig of
a genome starts with the accession, which is how the fake skani tells a match."""

from __future__ import annotations

import stat
import sys
import textwrap

import pytest

COMMON = textwrap.dedent('''
    import json, os, random, sys, zipfile
    from pathlib import Path
    def genome(acc, n=3, L=60000):
        rnd = random.Random(acc)
        return [(f"{acc}_c{i}", "".join(rnd.choice("ACGT") for _ in range(L))) for i in range(n)]
    def first_header(path):
        with open(path) as fh:
            for line in fh:
                if line.startswith(">"):
                    return line[1:].split()[0]
    def headers(path):
        with open(path) as fh:
            return [l[1:].split()[0] for l in fh if l.startswith(">")]
    def opt(flag, default=None):
        a = sys.argv
        return a[a.index(flag) + 1] if flag in a else default
''')

FAKES = {
    "datasets": '''
        a = sys.argv[1:]
        ORGS = {"GCF_000150955.2": "Phaeodactylum tricornutum", "GCF_000002595.2": "Chlamydomonas reinhardtii",
                "GCF_000005845.2": "Escherichia coli"}
        TAXA = {"72520": [("GCA_000240725.1", "Nannochloropsis gaditana", "Scaffold", 20000),
                          ("GCA_000569095.1", "Nannochloropsis gaditana", "Chromosome", 90000)],
                "145522": [("GCA_004519485.1", "Nannochloropsis oceanica", "Chromosome", 50000)]}
        if a[0] == "summary":
            if a[2] == "accession":
                recs = [(a[3], ORGS.get(a[3], "x"), "Chromosome", 1)]
            else:
                recs = TAXA[a[3]]
            for acc, org, lvl, n50 in recs:
                print(json.dumps({"accession": acc, "organism": {"organism_name": org},
                                  "assembly_info": {"assembly_level": lvl, "refseq_category": ""},
                                  "assembly_stats": {"contig_n50": n50}}))
        elif a[0] == "download":
            acc = a[3]
            with zipfile.ZipFile(opt("--filename"), "w") as zf:
                zf.writestr(f"ncbi_dataset/data/{acc}/{acc}_genomic.fna",
                            "".join(f">{n} test\\n{s}\\n" for n, s in genome(acc)))
                zf.writestr("README.md", "x")
    ''',
    "skani": '''
        q, refs, out = opt("-q"), [], opt("-o")
        a = sys.argv
        i = a.index("-r") + 1
        while i < len(a) and not a[i].startswith("-"):
            refs.append(a[i]); i += 1
        qh = headers(q)
        with open(out, "w") as fh:
            fh.write("Ref_file\\tQuery_file\\tANI\\tAlign_fraction_ref\\tAlign_fraction_query\\tRef_name\\tQuery_name\\n")
            for r in refs:
                acc = first_header(r).rsplit("_c", 1)[0]
                share = sum(1 for h in qh if h.startswith(acc)) / max(1, len(qh))
                if share:
                    fh.write(f"{r}\\t{q}\\t99.9\\t{95 * share:.2f}\\t{100 * share:.2f}\\tref\\tq\\n")
    ''',
    "tiara": '''
        inp, out = opt("-i"), opt("-o")
        with open(out, "w") as fh:
            fh.write("sequence_id\\tclass_fst_stage\\tclass_snd_stage\\n")
            for h in headers(inp):
                fh.write(f"{h}\\t{'bacteria' if h.startswith('spike') else 'eukarya'}\\tn/a\\n")
    ''',
    "compleasm": '''
        fa, out, lin, odb = opt("-a"), opt("-o"), opt("-l"), opt("--odb")
        os.makedirs(out, exist_ok=True)
        s = Path(out) / "summary.txt"
        with open(s, "w") as fh:     # the real compleasm deletes summary.txt when it starts
            fh.write("# compleasm version is: 0.2.10\\n# The lineage dataset is: x\\n")
            comp = float(os.environ.get("FAKE_COMPLEASM", "85"))
            fh.write(f"## lineage: {lin}_{odb}\\nS:{comp - 2:.2f}%, 10\\nD:2.00%, 1\\nF:1.00%, 1\\nI:0.00%, 0\\nM:{100 - comp - 1:.2f}%, 2\\nN:100\\n")
    ''',
    "eukcc": '''
        out = opt("--out")
        os.makedirs(out, exist_ok=True)
        fa = sys.argv[-1]
        with open(Path(out) / "eukcc.tsv", "w") as fh:
            fh.write("fasta\\tcompleteness\\tcontamination\\tncbi_lng\\tncbi_lng_names\\n")
            fh.write(f"{fa}\\t88.5\\t1.2\\t1-2759\\troot-Eukaryota\\n")
    ''',
}


@pytest.fixture
def fakebin(tmp_path, monkeypatch):
    d = tmp_path / "fakebin"
    d.mkdir()
    for name, body in FAKES.items():
        p = d / name
        p.write_text(f"#!{sys.executable}\n" + COMMON + textwrap.dedent(body))
        p.chmod(p.stat().st_mode | stat.S_IEXEC)
        monkeypatch.setenv(f"XC_{name.upper()}", str(p))
    db = tmp_path / "eukcc_db"
    db.mkdir()
    monkeypatch.setenv("EUKCC2_DB", str(db))
    monkeypatch.delenv("XC_BUSCO_LIB", raising=False)
    monkeypatch.delenv("FAKE_COMPLEASM", raising=False)
    return d
