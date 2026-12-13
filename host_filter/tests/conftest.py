import random

import pytest

COMP = str.maketrans("ACGT", "TGCA")


def rand_seq(n, seed):
    return "".join(random.Random(seed).choices("ACGT", k=n))


def revcomp(s):
    return s.translate(COMP)[::-1]


def mutate(s, rate, seed):
    """Substitutions at `rate`, i.e. about (1 - rate) identity."""
    r = random.Random(seed)
    out = list(s)
    for i in range(len(out)):
        if r.random() < rate:
            out[i] = r.choice([b for b in "ACGT" if b != out[i]])
    return "".join(out)


def write_fasta(path, records):
    with open(path, "w", newline="\n") as fh:
        for header, seq in records:
            fh.write(f">{header}\n")
            for i in range(0, len(seq), 70):
                fh.write(seq[i:i + 70] + "\n")
    return path


@pytest.fixture(scope="session")
def host_genome():
    return rand_seq(600_000, 11)


@pytest.fixture
def host_fasta(tmp_path, host_genome):
    return write_fasta(tmp_path / "host.fa", [("chr1 coral", host_genome[:400_000]),
                                              ("chr2", host_genome[400_000:])])
