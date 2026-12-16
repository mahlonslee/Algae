"""`euk-qc scan-markers` with a stand-in for the bm-scg-m4 scanner (tests/fake_bm_scg.py),
then `euk-qc run` on its tables, so the hand-over between the two is checked end to end."""

from __future__ import annotations

import csv
import gzip
import json
import random
from pathlib import Path

import pytest

from euk_qc.cli import main
from euk_qc.readers import read_busco_table

FAKE = Path(__file__).with_name("fake_bm_scg.py")
RNG = random.Random(7)


def dna(n):
    return "".join(RNG.choice("ACGT") for _ in range(n))


MOTIFS = {f"m{i}": dna(30) for i in range(10)}


def stub_hmm(name: str) -> str:
    return f"HMMER3/f [3.4 | stub]\nNAME  {name}\nLENG  100\nALPH  amino\n//\n"


def make_lineage(root: Path, name: str, markers, cutoffs=None, kept=None, hmm_text=None) -> Path:
    lin = root / name
    (lin / "hmms").mkdir(parents=True)
    for m in markers:
        text = hmm_text[m] if hmm_text else stub_hmm(m)
        (lin / "hmms" / f"{m}.hmm").write_text(text)
    (lin / "scores_cutoff").write_text("".join(f"{m}\t{(cutoffs or {}).get(m, 50.0)}\n" for m in markers))
    if kept is not None:
        (lin / "bacteria_blind.txt").write_text("\n".join(kept) + "\n")
    return lin


def contig_with(markers, length=6000):
    seq = dna(length)
    for j, m in enumerate(markers):
        pos = 200 + j * 400
        seq = seq[:pos] + MOTIFS[m] + seq[pos + 30:]
    return seq


def write_bins(folder: Path):
    folder.mkdir()
    # bin1: m0..m7 with m3 twice (on two contigs); bin2 reuses contig id c1 and is gzipped
    (folder / "bin1.fa").write_text(
        f">c1 depth=30\n{contig_with(['m0', 'm1', 'm2', 'm3'])}\n"
        f">c2 depth=30\n{contig_with(['m3', 'm4', 'm5', 'm6', 'm7'])}\n"
        f">tiny\n{MOTIFS['m8']}\n")              # shorter than --min-len: not scanned
    with gzip.open(folder / "bin2.fa.gz", "wt") as fh:
        fh.write(f">c1 depth=12\n{contig_with(['m0', 'm1'])}\n")


@pytest.fixture
def env(tmp_path, monkeypatch):
    plan = {MOTIFS[m]: {"marker": m, "protein": "M", "bits": 100} for m in MOTIFS}
    (tmp_path / "plan.json").write_text(json.dumps(plan))
    monkeypatch.setenv("FAKE_SCG_PLAN", str(tmp_path / "plan.json"))
    monkeypatch.setenv("FAKE_SCG_CALLS", str(tmp_path / "calls.jsonl"))
    monkeypatch.delenv("FAKE_SCG_NO_EMIT", raising=False)
    monkeypatch.setenv("BM_BM_SCG_M4", str(FAKE))
    write_bins(tmp_path / "bins")
    return tmp_path


def scan(env, *lineages, extra=()):
    out = env / "markers"
    args = ["scan-markers", "--bins", str(env / "bins"), "--out", str(out), "--threads", "2",
            "--lineage", *map(str, lineages), "--rescore", "off", *extra]
    return main(args), out


def calls(env):
    return [json.loads(x) for x in (env / "calls.jsonl").read_text().splitlines()]


def test_tables_hold_every_marker_and_map_back_to_bins(env):
    lin = make_lineage(env / "busco", "chlorophyta_odb12", [f"m{i}" for i in range(10)])
    rc, out = scan(env, lin)
    assert rc == 0
    t1 = read_busco_table(out / "bin1.tsv")
    assert t1.markers == {f"m{i}" for i in range(10)}
    found = sorted({h.marker for h in t1.hits})
    assert found == [f"m{i}" for i in range(8)]                   # m8 only on the short contig
    assert sorted(h.contig for h in t1.hits if h.marker == "m3") == ["c1", "c2"]
    t2 = read_busco_table(out / "bin2.tsv")
    assert sorted(h.marker for h in t2.hits) == ["m0", "m1"]      # its own c1, not bin1's
    assert {h.contig for h in t2.hits} == {"c1"}
    rows = list(csv.DictReader(open(out / "lineages.tsv"), delimiter="\t"))
    assert [(r["bin"], r["lineage"], r["completeness"]) for r in rows] == [
        ("bin1", "chlorophyta_odb12", "80.00"), ("bin2", "chlorophyta_odb12", "20.00")]
    assert not (out / "work").exists()
    # one scanner run for all bins, from the lineage folder, with relative bank paths
    (c,) = calls(env)
    assert Path(c["cwd"]).resolve() == lin.resolve()
    assert c["args"][c["args"].index("--bank") + 1] == "euk:hmms"


def test_euk_qc_run_scores_the_tables(env):
    lin = make_lineage(env / "busco", "chlorophyta_odb12", [f"m{i}" for i in range(10)])
    rc, out = scan(env, lin)
    assert rc == 0
    qc = env / "qc"
    # (bin2 reuses a contig id of bin1, which euk_qc run refuses within one call)
    for b in ("bin1.fa", "bin2.fa.gz"):
        assert main(["run", "--bins", str(env / "bins" / b), "--out", str(qc / b), "--markers", str(out),
                     "--no-fasta"]) == 0
    r1, = csv.DictReader(open(qc / "bin1.fa" / "summary.tsv"), delimiter="\t")
    r2, = csv.DictReader(open(qc / "bin2.fa.gz" / "summary.tsv"), delimiter="\t")
    assert float(r1["completeness"]) == pytest.approx(80.0)
    assert float(r1["duplication"]) == pytest.approx(10.0)
    assert int(r1["markers_total"]) == 10
    assert float(r2["completeness"]) == pytest.approx(20.0)


def test_kept_list_limits_the_set_and_reaches_the_scanner(env):
    lin = make_lineage(env / "busco", "chlorophyta_odb12", [f"m{i}" for i in range(10)],
                       kept=[f"m{i}" for i in range(1, 10)])
    rc, out = scan(env, lin)
    assert rc == 0
    t1 = read_busco_table(out / "bin1.tsv")
    assert "m0" not in t1.markers and len(t1.markers) == 9
    assert c_bank(env) == "euk:hmms:bacteria_blind.txt"
    # and --all-markers ignores it
    rc, out = scan(env, lin, extra=["--all-markers"])
    assert len(read_busco_table(out / "bin1.tsv").markers) == 10


def c_bank(env):
    c = calls(env)[-1]
    return c["args"][c["args"].index("--bank") + 1]


def test_best_lineage_per_bin(env):
    # bin1: 67% (m0, m1 of m0, m1, m9) against 80%; bin2: 67% against 20%
    small = make_lineage(env / "busco", "stramenopiles_odb12", ["m0", "m1", "m9"])
    big = make_lineage(env / "busco", "chlorophyta_odb12", [f"m{i}" for i in range(10)])
    rc, out = scan(env, small, big)
    assert rc == 0
    rows = {r["bin"]: r for r in csv.DictReader(open(out / "lineages.tsv"), delimiter="\t")}
    assert rows["bin1"]["lineage"] == "chlorophyta_odb12"
    assert rows["bin2"]["lineage"] == "stramenopiles_odb12"
    assert len(read_busco_table(out / "bin2.tsv").markers) == 3


def test_missing_scanner_is_a_clear_error(env, monkeypatch):
    monkeypatch.delenv("BM_BM_SCG_M4")
    monkeypatch.setenv("PATH", "")
    lin = make_lineage(env / "busco", "eukaryota_odb12", ["m0"])
    with pytest.raises(SystemExit, match="BM_BM_SCG_M4"):
        scan(env, lin)


# --------------------------------------------------------------------------- HMMER rescoring

def _real_hmms(names):
    pyhmmer = pytest.importorskip("pyhmmer")
    alphabet = pyhmmer.easel.Alphabet.amino()
    builder, bg = pyhmmer.plan7.Builder(alphabet), pyhmmer.plan7.Background(alphabet)
    aa = "ACDEFGHIKLMNPQRSTVWY"
    texts, cons = {}, {}
    for n in names:
        base = "".join(RNG.choice(aa) for _ in range(120))
        seqs = []
        for k in range(6):
            s = "".join(c if RNG.random() > 0.1 else RNG.choice(aa) for c in base)
            seqs.append(pyhmmer.easel.TextSequence(name=f"s{k}", sequence=s))
        try:
            msa = pyhmmer.easel.TextMSA(name=n, sequences=seqs)
        except TypeError:
            msa = pyhmmer.easel.TextMSA(name=n.encode(), sequences=seqs)
        hmm, _, _ = builder.build_msa(msa.digitize(alphabet), bg)
        import io
        buf = io.BytesIO()
        hmm.write(buf)
        texts[n] = buf.getvalue().decode()
        cons[n] = base
    return texts, cons


def test_rescoring_drops_hits_hmmer_does_not_confirm(env):
    names = [f"m{i}" for i in range(10)]
    texts, cons = _real_hmms(names)
    lin = make_lineage(env / "busco", "chlorophyta_odb12", names, cutoffs={m: 60.0 for m in names},
                       hmm_text=texts)
    # m2's "protein" is unrelated sequence, so HMMER rejects that hit
    plan = {MOTIFS[m]: {"marker": m, "protein": cons[m] + "*", "bits": 100} for m in names}
    plan[MOTIFS["m2"]]["protein"] = "".join(RNG.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(120))
    (env / "plan.json").write_text(json.dumps(plan))
    out = env / "markers"
    assert main(["scan-markers", "--bins", str(env / "bins"), "--out", str(out), "--lineage", str(lin),
                 "--rescore", "on"]) == 0
    t1 = read_busco_table(out / "bin1.tsv")
    assert sorted({h.marker for h in t1.hits}) == ["m0", "m1", "m3", "m4", "m5", "m6", "m7"]
    assert "confirmed 10, rejected 1" in (out / "scan_markers.log").read_text()


def test_rescoring_keeps_a_hit_too_long_for_hmmer(env):
    """HMMER refuses targets over 100,000 residues. bm-scg can join exons across hundreds of kb
    (seen on a Trebouxia genome: one 115,186-residue hit), which crashed the whole scan."""
    names = [f"m{i}" for i in range(10)]
    texts, cons = _real_hmms(names)
    lin = make_lineage(env / "busco", "chlorophyta_odb12", names, cutoffs={m: 60.0 for m in names},
                       hmm_text=texts)
    plan = {MOTIFS[m]: {"marker": m, "protein": cons[m] + "*", "bits": 100} for m in names}
    plan[MOTIFS["m4"]]["protein"] = "A" * 100_001
    (env / "plan.json").write_text(json.dumps(plan))
    out = env / "markers"
    assert main(["scan-markers", "--bins", str(env / "bins"), "--out", str(out), "--lineage", str(lin),
                 "--rescore", "on"]) == 0
    assert "m4" in {h.marker for h in read_busco_table(out / "bin1.tsv").hits}   # the scanner's call stands
    assert "left unchecked" in (out / "scan_markers.log").read_text()


def test_scanner_without_emit_aa(env, monkeypatch):
    pytest.importorskip("pyhmmer")
    monkeypatch.setenv("FAKE_SCG_NO_EMIT", "1")
    lin = make_lineage(env / "busco", "chlorophyta_odb12", [f"m{i}" for i in range(10)])
    out = env / "markers"
    base = ["scan-markers", "--bins", str(env / "bins"), "--out", str(out), "--lineage", str(lin)]
    assert main(base) == 0                                  # auto: falls back, unconfirmed
    assert len({h.marker for h in read_busco_table(out / "bin1.tsv").hits}) == 8
    assert "no --emit-aa" in (out / "scan_markers.log").read_text()
    assert main(base + ["--rescore", "on"]) == 2


def test_relative_scanner_path(env, monkeypatch):
    lin = make_lineage(env / "busco", "chlorophyta_odb12", [f"m{i}" for i in range(10)])
    monkeypatch.delenv("BM_BM_SCG_M4")
    monkeypatch.chdir(FAKE.parent)
    rc, out = scan(env, lin, extra=["--scanner", FAKE.name])
    assert rc == 0
    assert len(read_busco_table(out / "bin1.tsv").markers) == 10


def test_kept_list_with_versions(env):
    lin = make_lineage(env / "busco", "chlorophyta_odb12", [f"m{i}" for i in range(10)],
                       kept=[f"m{i}.1" for i in range(1, 10)])
    rc, out = scan(env, lin)
    assert rc == 0
    assert len(read_busco_table(out / "bin1.tsv").markers) == 9
