import gzip
import random

import pytest


from conftest import mutate, rand_seq
from mag_submit.cli import main
from mag_submit.config import load_config
from mag_submit.build import build
from mag_submit.pilot import load_pilot
from mag_submit.tables import read_tsv, write_tsv


def run_build(cfg_path, **kw):
    cfg = load_config(cfg_path)
    pilot = load_pilot(cfg.path("pilot_config"))
    return build(cfg, pilot, log=lambda *a: None, **kw)


def by_bin(res):
    return {m.bin: m for m in res.mags}


def standard(p):
    """A: HQ new alga with a plastid circle and a mitochondrial fragment. B: same species as A, other
    sample, same habitat, lower quality. C: MQ other species (ENA only). D: flagged for review.
    E: species with a published genome. F: host. G: positive control. H: LQ."""
    p.run("SRR1000001")
    p.run("SRR1000002")
    p.run("SRR1000003", habitat="freshwater")
    p.run("SRR1000004", slice_="E_positive_control")
    a = p.genome("A")
    rng = random.Random(3)
    plastid = rand_seq(30_000, rng, 0.35)
    p.add_bin("SRR1000001", "bin.1", a, plastid=[("ptg1 circular=true depth=900", plastid)],
              mito=[("mt1 depth=300", rand_seq(15_000, rng))])
    p.add_bin("SRR1000002", "bin.4", mutate(a, 0.01, rng), completeness="92.0", contamination="2.0")
    p.add_bin("SRR1000003", "bin.2", p.genome("C"), tier="MQ", completeness="70.0", contamination="3.0")
    p.add_bin("SRR1000001", "bin.3", p.genome("D"), needs_review="nuclear_plastid_disagree")
    p.add_bin("SRR1000002", "bin.5", p.genome("E"), ani_call="known_species", ani="99.1",
              ani_organism="Chlorella vulgaris NIES-227", ani_ref="GCA_1", call="known_species", first_genome="")
    p.add_bin("SRR1000003", "bin.6", p.genome("F", 150_000), call="host", algal="")
    p.add_bin("SRR1000004", "bin.1", p.genome("G", 150_000))
    p.add_bin("SRR1000003", "bin.9", p.genome("H", 150_000), tier="LQ", completeness="20")


def test_selection_and_archives(pilot):
    standard(pilot)
    res = run_build(pilot.write())
    b = {m.key: m for m in res.mags}
    assert b["SRR1000001:bin.1"].status == "include"
    assert b["SRR1000002:bin.4"].status == "skip" and "same species as" in b["SRR1000002:bin.4"].reason
    assert b["SRR1000002:bin.4"].same_as == b["SRR1000001:bin.1"].isolate
    assert b["SRR1000003:bin.2"].status == "include"
    assert b["SRR1000001:bin.3"].status == "hold"
    assert "published genome" in b["SRR1000002:bin.5"].reason
    assert b["SRR1000003:bin.6"].reason == "call is host"
    assert "positive controls" in b["SRR1000004:bin.1"].reason
    assert "SRR1000003:bin.9" not in b                      # LQ: not considered
    assert [m.bin for m in res.ncbi] == ["bin.1"]            # MQ at 70% is below NCBI's 90%
    assert sorted(m.key for m in res.ena) == ["SRR1000001:bin.1", "SRR1000003:bin.2"]
    rows = {r["bin"] + r["job"]: r for r in read_tsv(res.out / "mags.tsv")}
    assert rows["bin.2SRR1000003"]["ncbi"].startswith("no: completeness")
    assert rows["bin.2SRR1000003"]["ena"] == "yes"
    assert (res.out / "SUMMARY.md").read_text().count("Ready for **NCBI**: 1") == 1


def test_ncbi_files(pilot):
    standard(pilot)
    res = run_build(pilot.write())
    iso = next(m.isolate for m in res.mags if m.key == "SRR1000001:bin.1")
    assert iso == "ALGMAG0001"
    bs = read_tsv(res.out / "ncbi" / "biosample_MIMAG.6.0.tsv")
    assert len(bs) == 1
    r = bs[0]
    assert r["sample_name"] == r["isolate"] == iso
    assert r["organism"] == "Chlorella sp."
    assert r["derived_from"] == "SRR1000001"
    assert r["sample_type"] == "metagenomic assembly"
    assert r["metagenome_source"] == "marine metagenome"
    assert r["lat_lon"] == "44.7986 N 110.7207 W"
    assert r["geo_loc_name"] == "USA"
    assert r["collection_date"] == "missing"          # nothing fetched yet
    assert r["bioproject_accession"] == "PRJNA999"
    assert r["env_medium"].startswith("sea water")
    text = (res.out / "ncbi" / "fasta" / f"{iso}.fsa").read_text()
    heads = [l for l in text.splitlines() if l.startswith(">")]
    assert all("[SRA=SRR1000001]" in h for h in heads)
    assert all(len(h[1:].split()[0]) <= 50 for h in heads)
    pt = [h for h in heads if "[location=chloroplast]" in h]
    mt = [h for h in heads if "[location=mitochondrion]" in h]
    assert len(pt) == 1 and "[topology=circular]" in pt[0]
    assert len(mt) == 1 and "topology" not in mt[0]
    assert heads[0].startswith(f">{iso}_00001 ")
    tax = read_tsv(res.out / "ncbi" / "taxonomy_request.tsv")
    assert tax[0]["lineage"].endswith("Chlorellaceae;Chlorella")
    cmap = read_tsv(res.out / "contig_map.tsv")
    assert {r["original"] for r in cmap if r["isolate"] == iso} >= {"ptg1", "mt1"}


def test_ena_files(pilot):
    standard(pilot)
    res = run_build(pilot.write())
    iso = next(m.isolate for m in res.mags if m.key == "SRR1000001:bin.1")
    with gzip.open(res.out / "ena" / "fasta" / f"{iso}.fasta.gz", "rt") as fh:
        heads = [l.strip()[1:] for l in fh if l.startswith(">")]
    assert len(heads) == 16                              # 15 nuclear + plastid circle; mito fragment left out
    man = dict(l.split("\t", 1) for l in (res.out / "ena" / "manifests" / f"{iso}.manifest").read_text().splitlines())
    assert man["ASSEMBLY_TYPE"] == "Metagenome-Assembled Genome (MAG)"
    assert man["STUDY"] == "PRJEB999" and man["SAMPLE"] == iso
    assert man["COVERAGE"] == "42.5" and man["RUN_REF"] == "SRR1000001"
    assert man["TPA"] == "true"
    with gzip.open(man["CHROMOSOME_LIST"].strip(), "rt") as fh:
        cl = fh.read().strip().split("\t")
    assert cl[1:] == ["PT", "circular-chromosome", "Chloroplast"]
    assert cl[0] in heads
    up = {r["genome_name"]: r for r in read_tsv(res.out / "ena" / "genome_uploader.tsv")}
    assert up[iso]["chromosome_level"] == "True" and up[iso]["rRNA_presence"] == "True"
    assert up[iso]["metagenome"] == "marine metagenome"
    sheet = (res.out / "ena" / "samples_ERC000047.tsv").read_text().splitlines()
    assert sheet[0] == "#checklist_accession\tERC000047"
    cols = sheet[2].split("\t")
    data = [dict(zip(cols, l.split("\t"))) for l in sheet[4:]]
    assert len(data) == 2
    d = {x["sample_alias"]: x for x in data}[iso]
    assert d["geographic location (latitude)"] == "44.7986"
    assert d["geographic location (longitude)"] == "-110.7207"
    assert d["scientific_name"] == "uncultured Chlorella sp."
    assert d["assembly quality"].startswith("Multiple fragments")
    assert d["sample derived from"] == "SAMN1000001"
    checks = read_tsv(res.out / "checks.tsv")
    assert any(c["check"] == "organelle_fragments_left_out" and c["isolate"] == iso for c in checks)


def test_isolates_stay_stable(pilot):
    standard(pilot)
    cfg = pilot.write()
    first = {m.key: m.isolate for m in run_build(cfg).mags if m.isolate}
    pilot.run("SRR1000005", habitat="hypersaline")
    pilot.add_bin("SRR1000005", "bin.1", pilot.genome("I"))
    cfg = pilot.write()
    second = {m.key: m.isolate for m in run_build(cfg).mags if m.isolate}
    assert all(second[k] == v for k, v in first.items())
    assert second["SRR1000005:bin.1"] == f"ALGMAG{len(first) + 1:04d}"


def test_overrides(pilot):
    standard(pilot)
    cfg = pilot.write()
    res = run_build(cfg)
    ov = read_tsv(res.out / "overrides.tsv")
    for r in ov:
        if r["job"] == "SRR1000001" and r["bin"] == "bin.1":
            r.update(organism_ncbi="Chlorella sp. ALGMAG0001", ena_taxid="2836555", collection_date="2021-07-14",
                     env_local_scale="hot spring [ENVO:00000051]")
        if r["bin"] == "bin.3":
            r["status"] = "include"
    write_tsv(res.out / "overrides.tsv", list(ov[0].keys()), ov)
    res = run_build(cfg)
    b = {m.key: m for m in res.mags}
    assert b["SRR1000001:bin.3"].status == "include"
    m = b["SRR1000001:bin.1"]
    names = {c["check"]: c["level"] for c in m.checks if c["archive"] == "ncbi"}
    assert names["organism"] == "PASS"
    bs = {r["isolate"]: r for r in read_tsv(res.out / "ncbi" / "biosample_MIMAG.6.0.tsv")}
    assert bs[m.isolate]["organism"] == "Chlorella sp. ALGMAG0001"
    assert bs[m.isolate]["collection_date"] == "2021-07-14"
    assert "overrides.tsv" in m.prov["env_local_scale"]
    up = {r["genome_name"]: r for r in read_tsv(res.out / "ena" / "genome_uploader.tsv")}
    assert up[m.isolate]["NCBI_lineage"] == "2836555"


def test_bad_values_block(pilot):
    pilot.run("SRR1000001", lat_lon="91 N 10 E")
    pilot.add_bin("SRR1000001", "bin.1", pilot.genome("A"))
    pilot.add_bin("SRR1000001", "bin.2", pilot.genome("B", 60_000))
    res = run_build(pilot.write())
    b = by_bin(res)
    assert any(c["check"] == "metadata_lat_lon" and c["level"] == "FAIL" for c in b["bin.1"].checks)
    assert any(c["check"] == "genome_size" and c["level"] == "FAIL" for c in b["bin.2"].checks)
    assert not res.ncbi and not res.ena


def test_dereplicate_options(pilot):
    standard(pilot)
    rng = random.Random(9)
    pilot.run("SRR1000006", habitat="freshwater")
    pilot.add_bin("SRR1000006", "bin.1", mutate(pilot.genome("A"), 0.01, rng))
    res = run_build(pilot.write())
    b = {m.key: m for m in res.mags}
    assert b["SRR1000006:bin.1"].status == "include"         # same species, other habitat
    assert b["SRR1000002:bin.4"].status == "skip"
    res = run_build(pilot.write(dereplicate="all"))
    b = {m.key: m for m in res.mags}
    assert b["SRR1000006:bin.1"].status == "skip"
    res = run_build(pilot.write(dereplicate="none"))
    b = {m.key: m for m in res.mags}
    assert b["SRR1000002:bin.4"].status == "include"


def test_derep_reported_at_95_and_98(pilot):
    # two copies of genome A about 97% identical: one species at 95%, two genomes at 98%
    rng = random.Random(13)
    pilot.run("SRR7000001")
    pilot.run("SRR7000002")
    pilot.add_bin("SRR7000001", "bin.1", pilot.genome("A"))
    pilot.add_bin("SRR7000002", "bin.1", mutate(pilot.genome("A"), 0.03, rng), completeness="91.0")
    res = run_build(pilot.write())
    b = {m.job: m for m in res.mags}
    a, c = b["SRR7000001"], b["SRR7000002"]
    assert {a.status, c.status} == {"include", "skip"}            # selection at 95%
    assert a.derep_report[95.0] == [c.isolate] and a.derep_report[98.0] == []
    row = {r["isolate"]: r for r in read_tsv(res.out / "mags.tsv")}[a.isolate]
    assert row["derep_report"] == f"95%: {c.isolate}; 98%: alone"
    text = (res.out / "SUMMARY.md").read_text(encoding="utf-8") if (res.out / "SUMMARY.md").exists() else ""
    if text:
        assert "1 groups at 95%, 2 groups at 98%" in text


def test_derep_report_ani_validated(tmp_path):
    from mag_submit.config import ConfigError, load_config
    p = tmp_path / "s.toml"
    p.write_text("[select]\nderep_report_ani = 98\n")
    with pytest.raises(ConfigError):
        load_config(p)


def test_derep_ignores_a_not_assessed_bin(tmp_path):
    """A MAG mostly in 1-2 kb contigs is not_assessed in genome_ani (under 50% of it in assessable
    windows): its own hits do not make a pair. The other MAG's search still finds it."""
    from conftest import GENOME_ANI_SRC, write_fasta
    from mag_submit.derep import pairwise
    rng = random.Random(31)
    g = rand_seq(400_000, rng)
    frag, i = [], 0
    while i < len(g):
        n = rng.randint(1000, 2000)
        frag.append((f"f{len(frag)}", g[i:i + n]))
        i += n
    write_fasta(tmp_path / "frag.fa", frag)
    write_fasta(tmp_path / "whole.fa", [(f"w{j}", g[j:j + 50_000]) for j in range(0, len(g), 50_000)])
    pairs = pairwise({"frag": tmp_path / "frag.fa", "whole": tmp_path / "whole.fa"}, min_ani=95, min_af=25,
                     genome_ani_src=GENOME_ANI_SRC, log=lambda *_: None)
    assert [p[:2] for p in pairs] == [("whole", "frag")], pairs


def test_not_assessed_ani_warns(pilot):
    """A not_assessed genome_ani result gets a warning naming the best hit (only when there is one)."""
    pilot.run("SRR1000001")
    pilot.add_bin("SRR1000001", "bin.1", pilot.genome("A"), ani_call="not_assessed", ani="99.0",
                  ani_organism="Chlorella vulgaris NIES-227", ani_ref="GCA_1")
    pilot.add_bin("SRR1000001", "bin.2", pilot.genome("C"), ani_call="not_assessed")
    b = by_bin(run_build(pilot.write()))
    w1 = [c["detail"] for c in b["bin.1"].checks if c["check"] == "genome_ani" and c["level"] == "WARN"]
    w2 = [c["detail"] for c in b["bin.2"].checks if c["check"] == "genome_ani" and c["level"] == "WARN"]
    assert len(w1) == 1 and "could not assess" in w1[0] and "Chlorella vulgaris NIES-227 at 99.0%" in w1[0]
    assert len(w2) == 1 and "could not assess" in w2[0] and "best hit" not in w2[0]


def test_dereplicate_without_genome_ani(pilot, monkeypatch):
    import mag_submit.derep as d
    monkeypatch.setattr(d, "import_genome_ani", lambda src=None: None)
    standard(pilot)
    res = run_build(pilot.write())
    b = {m.key: m for m in res.mags}
    assert b["SRR1000002:bin.4"].status == "include"
    assert any(c["check"] == "dereplication" for c in b["SRR1000002:bin.4"].checks)


def test_coassembly(pilot):
    pilot.run("SRR2000001", lat_lon="10 N 20 E")
    pilot.run("SRR2000002", lat_lon="11 N 20 E")
    pilot.coassembly.append(("PRJNA9_lake", ["SRR2000001", "SRR2000002"]))
    pilot.add_bin("co_PRJNA9_lake", "bin.1", pilot.genome("A"))
    res = run_build(pilot.write())
    m = res.mags[0]
    assert m.jobinfo.runs == ["SRR2000001", "SRR2000002"]
    bs = read_tsv(res.out / "ncbi" / "biosample_MIMAG.6.0.tsv")[0]
    assert bs["derived_from"] == "SRR2000001,SRR2000002"
    assert any(c["check"] == "co-assembly_lat_lon" for c in m.checks)
    up = read_tsv(res.out / "ena" / "genome_uploader.tsv")[0]
    assert up["co-assembly"] == "True"


def test_dry_run_and_cli(pilot, capsys):
    standard(pilot)
    cfg = pilot.write()
    assert main(["build", "--config", str(cfg), "--dry-run"]) == 0
    out = pilot.data / "submission"
    assert (out / "mags.tsv").exists() and not (out / "ncbi" / "fasta").exists()
    assert "ready for NCBI: 1" in capsys.readouterr().out
    (pilot.data / "report" / "pilot_bins.tsv").unlink()
    assert main(["build", "--config", str(cfg)]) == 2
    assert "pilot_runner report" in capsys.readouterr().err


def test_bad_config(tmp_path, capsys):
    p = tmp_path / "s.toml"
    p.write_text("[select]\nderep = 1\n")
    assert main(["build", "--config", str(p)]) == 2
    assert "unknown setting" in capsys.readouterr().err


def test_review_fixes(pilot):
    # metagenome fixed in overrides.tsv clears the block; a dropped MAG's files go on rebuild
    pilot.run("SRR3000001", organism="Chlamydomonas reinhardtii", habitat="other")
    pilot.add_bin("SRR3000001", "bin.1", pilot.genome("A"))
    pilot.run("SRR3000002")
    pilot.add_bin("SRR3000002", "bin.1", pilot.genome("B"))
    cfg = pilot.write()
    res = run_build(cfg)
    a = next(m for m in res.mags if m.job == "SRR3000001")
    assert any(c["check"] == "metagenome_source" and c["level"] == "FAIL" for c in a.checks)
    b = next(m for m in res.mags if m.job == "SRR3000002")
    assert (res.out / "ncbi" / "fasta" / f"{b.isolate}.fsa").exists()
    ov = read_tsv(res.out / "overrides.tsv")
    for r in ov:
        if r["job"] == "SRR3000001":
            r["metagenome"] = "algae metagenome"
        else:
            r["status"] = "skip"
    write_tsv(res.out / "overrides.tsv", list(ov[0].keys()), ov)
    res = run_build(cfg)
    a = next(m for m in res.mags if m.job == "SRR3000001")
    assert not any(c["check"] == "metagenome_source" and c["level"] == "FAIL" for c in a.checks)
    assert [m.job for m in res.ena] == ["SRR3000001"]
    assert not (res.out / "ncbi" / "fasta" / f"{b.isolate}.fsa").exists()
    assert not (res.out / "ena" / "manifests" / f"{b.isolate}.manifest").exists()
    # a single run never gets 'runs differ' from shortlist vs BioSample
    assert not any(c["check"].startswith("co-assembly") for m in res.mags for c in m.checks)


def test_derep_keeps_the_copy_an_archive_takes(pilot):
    rng = random.Random(5)
    pilot.run("SRR4000001")
    pilot.run("SRR4000002")
    pilot.add_bin("SRR4000001", "bin.1", pilot.genome("A"), depth="")        # no coverage: ENA fails it
    pilot.add_bin("SRR4000002", "bin.1", mutate(pilot.genome("A"), 0.01, rng), completeness="91.0")
    res = run_build(pilot.write())
    b = {m.job: m for m in res.mags}
    assert b["SRR4000002"].status == "include" and b["SRR4000001"].status == "skip"
    assert [m.job for m in res.ena] == ["SRR4000002"]


def test_mixed_habitat_coassembly(pilot):
    pilot.run("SRR5000001", habitat="freshwater")
    pilot.run("SRR5000002", habitat="pond_wastewater")
    pilot.coassembly.append(("mix", ["SRR5000001", "SRR5000002"]))
    pilot.add_bin("co_mix", "bin.1", pilot.genome("A"))
    res = run_build(pilot.write())
    m = res.mags[0]
    assert m.jobinfo.habitat == ""
    assert any(c["check"] == "co-assembly_habitat" for c in m.checks)
    assert not m.meta["env_medium"]


def test_ena_size_without_organelle_fragments(pilot):
    rng = random.Random(4)
    pilot.run("SRR6000001")
    pilot.add_bin("SRR6000001", "bin.1", pilot.genome("A", 95_000),
                  plastid=[("pt1 depth=900", rand_seq(10_000, rng))])
    res = run_build(pilot.write(ncbi_min_completeness=0.0))
    m = res.mags[0]
    assert any(c["check"] == "genome_size" and c["archive"] == "ena" and c["level"] == "FAIL" for c in m.checks)
    assert res.ncbi and not res.ena


def test_solver_circ_suffix_is_a_closed_circle(pilot):
    """MS-1: the solver names closed circles <bin>_c<j>_len<N>_circ, with no circular= tag."""
    rng = random.Random(5)
    pilot.run("SRR7000001")
    pilot.add_bin("SRR7000001", "bin.1", pilot.genome("A"),
                  plastid=[("ns1circ0001_c0_len30000_circ", rand_seq(30_000, rng, 0.35))])
    res = run_build(pilot.write())
    iso = res.mags[0].isolate
    with gzip.open(res.out / "ena" / "fasta" / f"{iso}.fasta.gz", "rt") as fh:
        heads = [l.strip()[1:] for l in fh if l.startswith(">")]
    man = dict(l.split("\t", 1) for l in (res.out / "ena" / "manifests" / f"{iso}.manifest").read_text().splitlines())
    with gzip.open(man["CHROMOSOME_LIST"].strip(), "rt") as fh:
        cl = fh.read().strip().split("\t")
    assert cl[1:] == ["PT", "circular-chromosome", "Chloroplast"] and cl[0] in heads
    pt = [l for l in (res.out / "ncbi" / "fasta" / f"{iso}.fsa").read_text().splitlines()
          if "[location=chloroplast]" in l]
    assert len(pt) == 1 and "[topology=circular]" in pt[0]


def test_assembly_quality_is_a_checklist_value(pilot):
    """ERC000047 'assembly quality' takes fixed values only: HQ and MQ MAGs get the checklist texts verbatim."""
    from mag_submit.build import HQ_TEXT, MQ_TEXT
    pilot.run("SRR7000002")
    pilot.add_bin("SRR7000002", "bin.1", pilot.genome("A"), completeness="95.5", contamination="1.2")
    pilot.add_bin("SRR7000002", "bin.2", pilot.genome("C"), rrna="")
    res = run_build(pilot.write())
    sheet = (res.out / "ena" / "samples_ERC000047.tsv").read_text(encoding="utf-8").splitlines()
    cols = sheet[2].split("\t")
    d = {x["sample_alias"]: x for x in (dict(zip(cols, l.split("\t"))) for l in sheet[4:])}
    assert d, "no ENA samples written"
    for iso, row in d.items():
        assert row["assembly quality"] in (HQ_TEXT, MQ_TEXT), (iso, row["assembly quality"])
    assert HQ_TEXT == ("Multiple fragments where gaps span repetitive regions. Presence of the 23S, 16S, and 5S "
                       "rRNA genes and at least 18 tRNAs")


def test_cli_paths_relative_to_current_folder(pilot, tmp_path, monkeypatch):
    standard(pilot)
    cfg = pilot.write()
    work = tmp_path / "work"
    work.mkdir()
    monkeypatch.chdir(work)
    assert main(["build", "--config", str(cfg), "--dry-run", "--out", "pkg"]) == 0
    assert (work / "pkg" / "mags.tsv").exists()


def _hq_by_placement(pilot):
    # euk_qc graded the bin MQ (no rRNA finder in QC, nuclear_rrna empty); the report raised its
    # `tier` to HQ because placement found a nuclear 18S
    pilot.run("SRR5000001")
    pilot.add_bin("SRR5000001", "bin.1", pilot.genome("A"), tier="HQ", qc_tier="MQ", rrna="",
                  reasons="HQ markers, but no nuclear 18S/28S found | HQ: nuclear 18S found at placement")


def _uploader_and_sheet(res, iso):
    up = {r["genome_name"]: r for r in read_tsv(res.out / "ena" / "genome_uploader.tsv")}[iso]
    sheet = (res.out / "ena" / "samples_ERC000047.tsv").read_text().splitlines()
    cols = sheet[2].split("\t")
    d = {x["sample_alias"]: x for x in (dict(zip(cols, l.split("\t"))) for l in sheet[4:])}[iso]
    return up, d


def test_report_hq_from_placement_is_filed_at_euk_qc_tier(pilot):
    _hq_by_placement(pilot)
    res = run_build(pilot.write())
    m = next(m for m in res.mags if m.job == "SRR5000001")
    bs = {r["isolate"]: r for r in read_tsv(res.out / "ncbi" / "biosample_MIMAG.6.0.tsv")}
    assert bs[m.isolate]["assembly_qual"] == "Medium-quality draft genome"
    up, d = _uploader_and_sheet(res, m.isolate)
    assert up["rRNA_presence"] == "False"
    assert d["assembly quality"].startswith("Many fragments")
    rows = {r["job"]: r for r in read_tsv(res.out / "mags.tsv")}
    assert rows["SRR5000001"]["tier"] == "MQ"


def test_report_lowered_tier_is_filed_lowered(pilot):
    # [report] mix_caps_hq: euk_qc said HQ, but 12% or more of the bin is closer to a second
    # species, so the report grades it MQ; the deposit must not claim HQ
    pilot.run("SRR5000001")
    pilot.add_bin("SRR5000001", "bin.1", pilot.genome("A"), tier="MQ", qc_tier="HQ",
                  reasons="HQ | two_species_mix_caps_hq")
    res = run_build(pilot.write())
    m = next(m for m in res.mags if m.job == "SRR5000001")
    bs = {r["isolate"]: r for r in read_tsv(res.out / "ncbi" / "biosample_MIMAG.6.0.tsv")}
    assert bs[m.isolate]["assembly_qual"] == "Medium-quality draft genome"
    rows = {r["job"]: r for r in read_tsv(res.out / "mags.tsv")}
    assert rows["SRR5000001"]["tier"] == "MQ"


def test_qc_tier_takes_the_lower_of_the_two():
    from mag_submit.pilot import qc_tier
    assert qc_tier({"tier": "HQ", "qc_tier": "MQ"}) == "MQ"      # placement raise: not taken
    assert qc_tier({"tier": "MQ", "qc_tier": "HQ"}) == "MQ"      # mix cap: taken
    assert qc_tier({"tier": "HQ", "qc_tier": "HQ"}) == "HQ"
    assert qc_tier({"tier": "HQ"}) == "HQ" and qc_tier({"tier": "MQ", "qc_tier": ""}) == "MQ"


def test_report_without_qc_tier_column_uses_tier(pilot):
    # a pilot_bins.tsv written before the qc_tier column existed
    pilot.run("SRR5000002")
    pilot.add_bin("SRR5000002", "bin.1", pilot.genome("A"))
    pilot.add_bin("SRR5000002", "bin.2", pilot.genome("B"), tier="LQ", completeness="20")
    cfg = pilot.write()
    rep = pilot.data / "report" / "pilot_bins.tsv"
    rows = read_tsv(rep)
    cols = [c for c in rows[0] if c != "qc_tier"]
    write_tsv(rep, cols, [{c: r[c] for c in cols} for r in rows])
    assert "qc_tier" not in rep.read_text(encoding="utf-8-sig").splitlines()[0]
    res = run_build(cfg)
    assert [m.bin for m in res.mags] == ["bin.1"]
    bs = read_tsv(res.out / "ncbi" / "biosample_MIMAG.6.0.tsv")
    assert [r["assembly_qual"] for r in bs] == ["High-quality draft genome"]
