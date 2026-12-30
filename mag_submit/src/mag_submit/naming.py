"""Proposed organism names for the MAG BioSamples.

Neither archive takes a name on trust. NCBI asks for a table of isolates and lineages by email
(genomes@ncbi.nlm.nih.gov) and replies with the names to use; ENA needs a taxon at species rank
or below, usually an environmental one such as "uncultured Chlorella sp.", requested through its
taxonomy service when missing. The names here are the starting point for those requests.
"""

from __future__ import annotations

import re

# euk_qc writes its own lineage with rank prefixes ("d__Eukaryota;p__Chlorophyta;c__Mamiellophyceae")
PREFIX_RANKS = {"d": "domain", "k": "kingdom", "p": "division", "c": "class", "o": "order", "f": "family",
                "g": "genus", "s": "species"}
PR2_RANKS = ["domain", "supergroup", "division", "subdivision", "class", "order", "family", "genus", "species"]


def _clean(x: str) -> str:
    return x.replace("_", " ").strip()


def named_ranks(lineage: str) -> list[tuple[str, str]]:
    """(rank, name) for the named levels of a PR2 lineage, leaving out '_X' placeholders and
    unnamed species ('Chlorella_sp.')."""
    parts = [p for p in (lineage or "").split(";")]
    out = []
    for i, p in enumerate(parts):
        p = p.strip()
        if not p or re.search(r"_X+$", p) or p.lower() in ("unknown", "unclassified"):
            continue
        rank = PR2_RANKS[i] if i < len(PR2_RANKS) else f"rank{i}"
        if m := re.match(r"^([dkpcofgs])__(.*)$", p):
            rank, p = PREFIX_RANKS[m.group(1)], m.group(2).strip()
            if not p:
                continue
        if rank == "species" and re.search(r"(_|\s)(sp\.?|spp\.?|cf\.?|aff\.?)(_|\s|$)", p):
            continue
        out.append((rank, _clean(p)))
    return out


def readable_lineage(lineage: str) -> str:
    return ";".join(n for _, n in named_ranks(lineage))


def binomial(organism: str) -> str:
    """'Chlorella sorokiniana UTEX 1230' -> 'Chlorella sorokiniana'; '' for 'Chlorella sp. A99'."""
    w = (organism or "").split()
    if len(w) >= 2 and w[0][:1].isupper() and w[1][:1].islower() and w[1].rstrip(".") not in ("sp", "spp", "cf", "aff"):
        return f"{w[0]} {w[1]}"
    return ""


def genus_of(organism: str) -> str:
    """The genus of an unnamed species: 'Ostreococcus sp. Co_Eukbin6' and 'uncultured Bathycoccus' ->
    'Ostreococcus' and 'Bathycoccus'; '' when no genus is given ('uncultured alga')."""
    w = [x for x in (organism or "").split() if x.lower() != "uncultured"]
    if w and re.search(r"(phyta|phytina|phyceae|phycidae|ales|aceae)$", w[0]):
        return ""       # 'Trebouxiophyceae sp. KSI-1' names a class, not a genus
    if w and re.match(r"^[A-Z][a-z]+$", w[0]) and (len(w) == 1 or w[1].startswith(("sp", "cf", "aff"))):
        return w[0]
    return ""


def propose(bin_row: dict, placement: dict) -> dict:
    """Proposed names and the evidence for them."""
    lin = placement.get("nuclear_lineage") or ""
    source = "18S"
    if not named_ranks(lin):
        lin = placement.get("plastid_lineage") or ""
        source = "plastid marker"
    if not named_ranks(lin):
        lin = bin_row.get("qc_lineage") or ""
        source = "euk_qc protein votes"
    ranks = named_ranks(lin)
    ani_species = binomial(bin_row.get("ani_organism", "")) if bin_row.get("ani_call") == "known_species" else ""
    ani_genus = genus_of(bin_row.get("ani_organism", "")) if bin_row.get("ani_call") == "known_species" else ""
    by = dict(ranks)
    if ani_species:
        name, rank, basis = ani_species, "species", f"genome ANI {bin_row.get('ani', '')}% to {bin_row.get('ani_organism', '')}"
    elif ani_genus:
        name, rank, basis = f"{ani_genus} sp.", "genus", f"genome ANI {bin_row.get('ani', '')}% to {bin_row.get('ani_organism', '')}"
    elif "genus" in by:
        name, rank, basis = f"{by['genus']} sp.", "genus", source
    else:
        rank, taxon = next(((r, n) for r, n in reversed(ranks) if r in ("family", "order", "class", "subdivision",
                                                                         "division")), ("", ""))
        name, basis = (f"{taxon} sp.", source) if taxon else ("", "no named lineage")
    ena = ""
    if name:
        ena = name if rank == "species" else f"uncultured {name}"
    return {"organism_proposed": name, "organism_ena_proposed": ena, "name_rank": rank,
            "name_basis": basis, "lineage": readable_lineage(lin)}
