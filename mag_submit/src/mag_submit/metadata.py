"""Metadata of the source samples (the public SRA runs a MAG was assembled from).

The MAG's own BioSample inherits where and when the reads were collected from the source
BioSample. `fetch` reads those from NCBI E-utilities (SRA run info, then BioSample XML) and
writes one row per run to source_metadata.tsv, which a person can then correct by hand.
Habitat defaults fill the environment terms that the source BioSample does not carry; they are
marked "suggested" so the checks ask for a look.
"""

from __future__ import annotations

import csv
import io
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from importlib import resources

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

SOURCE_COLUMNS = ["run", "biosample", "bioproject", "source_organism", "platform", "instrument_model",
                  "library_layout", "collection_date", "geo_loc_name", "lat_lon", "depth",
                  "isolation_source", "env_broad_scale", "env_local_scale", "env_medium", "host",
                  "fetched", "notes"]
FIELDS_FROM_BIOSAMPLE = ["collection_date", "geo_loc_name", "lat_lon", "depth", "isolation_source",
                         "env_broad_scale", "env_local_scale", "env_medium", "host"]
# older MIxS names still on many BioSamples
_ALIASES = {"env_biome": "env_broad_scale", "env_feature": "env_local_scale", "env_material": "env_medium",
            "country": "geo_loc_name", "lat_lon": "lat_lon", "isolation source": "isolation_source",
            "collection date": "collection_date", "geographic location": "geo_loc_name"}

# Values both archives accept for a field that cannot be filled (INSDC missing-value terms)
MISSING_VALUES = ("missing", "not applicable", "not collected", "not provided", "restricted access",
                  "missing: third party data", "missing: control sample", "missing: sample group",
                  "missing: lab stock", "missing: data agreement established pre-2023")
_JUNK = {"", "na", "n/a", "none", "null", "unknown", "uncalculated", "-", "?"}


def is_missing(v: str) -> bool:
    v = (v or "").strip().lower()
    return v in _JUNK or v in MISSING_VALUES


# --------------------------------------------------------------------------- habitat defaults

# Suggestions for the environment terms and the metagenome name, by the shortlist's habitat.
# ENVO ids only where well established; a person should confirm each against the source study.
HABITAT_DEFAULTS: dict[str, dict[str, str]] = {
    "marine_plankton": {"env_broad_scale": "marine biome [ENVO:00000447]", "env_local_scale": "marine photic zone",
                        "env_medium": "sea water [ENVO:00002149]", "metagenome": "marine metagenome"},
    "polar_marine": {"env_broad_scale": "marine biome [ENVO:00000447]", "env_local_scale": "polar sea",
                     "env_medium": "sea water [ENVO:00002149]", "metagenome": "marine metagenome"},
    "freshwater": {"env_broad_scale": "freshwater biome [ENVO:00000873]", "env_local_scale": "lake [ENVO:00000020]",
                   "env_medium": "fresh water [ENVO:00002011]", "metagenome": "freshwater metagenome"},
    "bloom": {"env_broad_scale": "freshwater biome [ENVO:00000873]", "env_local_scale": "algal bloom",
              "env_medium": "fresh water [ENVO:00002011]", "metagenome": "freshwater metagenome"},
    "pond_wastewater": {"env_broad_scale": "freshwater biome [ENVO:00000873]", "env_local_scale": "pond [ENVO:00000033]",
                        "env_medium": "fresh water [ENVO:00002011]", "metagenome": "pond metagenome"},
    "hypersaline": {"env_broad_scale": "saline lake biome", "env_local_scale": "hypersaline lake",
                    "env_medium": "saline water [ENVO:00002010]", "metagenome": "hypersaline lake metagenome"},
    "acid_hot": {"env_broad_scale": "terrestrial biome [ENVO:00000446]", "env_local_scale": "hot spring [ENVO:00000051]",
                 "env_medium": "hot spring water", "metagenome": "hot springs metagenome"},
    "snow_ice": {"env_broad_scale": "polar biome", "env_local_scale": "snow field",
                 "env_medium": "snow [ENVO:01000406]", "metagenome": "snow metagenome"},
    "soil_sediment": {"env_broad_scale": "terrestrial biome [ENVO:00000446]", "env_local_scale": "soil",
                      "env_medium": "soil [ENVO:00001998]", "metagenome": "soil metagenome"},
    "biocrust": {"env_broad_scale": "terrestrial biome [ENVO:00000446]", "env_local_scale": "biological soil crust",
                 "env_medium": "soil [ENVO:00001998]", "metagenome": "soil crust metagenome"},
    "lichen": {"env_broad_scale": "terrestrial biome [ENVO:00000446]", "env_local_scale": "lichen thallus",
               "env_medium": "lichen", "metagenome": "lichen metagenome"},
    "symbiont_host": {"env_broad_scale": "marine biome [ENVO:00000447]", "env_local_scale": "host organism",
                      "env_medium": "host tissue", "metagenome": "invertebrate metagenome"},
    "other": {},
}

# Source organisms of "host genome" datasets that are not metagenome names: the metagenome to use.
HOST_METAGENOME = [
    (re.compile(r"^(Paramecium|Tetrahymena|Euplotes|Stentor)\b"), "ciliate metagenome"),
    (re.compile(r"^(Cassiopea|Aurelia)\b"), "jellyfish metagenome"),
    (re.compile(r"^(Acropora|Porites|Pocillopora|Montipora|Stylophora|Galaxea|Orbicella)\b"), "coral metagenome"),
    (re.compile(r"^(Aiptasia|Exaiptasia|Anemonia|Nematostella)\b"), "sea anemone metagenome"),
    (re.compile(r"^(Endectyon|Phorbas|Amphimedon|Cliona|Xestospongia|Aplysina|Haliclona)\b"), "sponge metagenome"),
    (re.compile(r"^(Hydra)\b"), "invertebrate metagenome"),
]


def ena_metagenomes() -> set[str]:
    text = resources.files("mag_submit").joinpath("data/metagenomes.txt").read_text(encoding="utf-8")
    return {ln.strip() for ln in text.splitlines() if ln.strip() and not ln.startswith("#")}


def metagenome_for(source_organism: str, habitat: str, accepted: set[str],
                   origin: str = "source BioSample") -> tuple[str, str]:
    """(metagenome name, provenance) for a MAG's 'metagenome_source' / 'metagenomic source'."""
    org = (source_organism or "").strip()
    if org in accepted:
        return org, origin
    for pat, name in HOST_METAGENOME:
        if pat.search(org):
            return name, f"suggested from host {org}"
    if org.endswith("metagenome") and org not in accepted:
        alt = HABITAT_DEFAULTS.get(habitat, {}).get("metagenome", "")
        return alt, f"suggested from habitat ({org!r} is not on ENA's list)"
    alt = HABITAT_DEFAULTS.get(habitat, {}).get("metagenome", "")
    return alt, "suggested from habitat" if alt else ""


# --------------------------------------------------------------------------- formats

_MONTHS = "Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec"
_DATE_ONE = (rf"(?:\d{{4}}(?:-\d{{2}}(?:-\d{{2}}(?:T\d{{2}}(?::\d{{2}}(?::\d{{2}})?)?Z?)?)?)?"
             rf"|(?:\d{{1,2}}-)?(?:{_MONTHS})-\d{{4}})")
_DATE = re.compile(rf"^{_DATE_ONE}(?:/{_DATE_ONE})?$")
_LATLON = re.compile(r"^(\d{1,2}(?:\.\d+)?) ([NS]) (\d{1,3}(?:\.\d+)?) ([EW])$")


def valid_date(v: str) -> bool:
    v = (v or "").strip()
    if is_missing(v) and v.lower() not in _JUNK:
        return True
    if not _DATE.match(v):
        return False
    m = re.match(r"^(\d{4})(?:-(\d{2})(?:-(\d{2}))?)?", v)
    if m:
        y, mo, d = int(m.group(1)), int(m.group(2) or 1), int(m.group(3) or 1)
        return 1800 <= y <= 2100 and 1 <= mo <= 12 and 1 <= d <= 31
    return True


_MONTH_NO = {m: f"{i:02d}" for i, m in enumerate(_MONTHS.split("|"), 1)}


def ena_date(v: str) -> str:
    """ENA's checklist takes ISO dates only: '14-Jul-2021' -> '2021-07-14', 'Jul-2021/Aug-2021' ->
    '2021-07/2021-08'. Anything else is returned as it is."""
    def one(x: str) -> str:
        m = re.match(rf"^(?:(\d{{1,2}})-)?({_MONTHS})-(\d{{4}})$", x)
        if not m:
            return x
        d, mon, y = m.groups()
        return f"{y}-{_MONTH_NO[mon]}" + (f"-{int(d):02d}" if d else "")
    return "/".join(one(x) for x in (v or "").strip().split("/"))


def parse_latlon(v: str) -> tuple[float, float] | None:
    """'44.7986 N 110.7207 W' (NCBI style) or '44.7986, -110.7207' -> (lat, lon) in signed degrees."""
    v = (v or "").strip()
    m = _LATLON.match(v)
    if m:
        lat, lon = float(m.group(1)), float(m.group(3))
        lat = -lat if m.group(2) == "S" else lat
        lon = -lon if m.group(4) == "W" else lon
    else:
        m = re.match(r"^(-?\d{1,2}(?:\.\d+)?)[,\s]+(-?\d{1,3}(?:\.\d+)?)$", v)
        if not m:
            return None
        lat, lon = float(m.group(1)), float(m.group(2))
    if not (-90 <= lat <= 90 and -180 <= lon <= 180):
        return None
    return lat, lon


def deg(x: float) -> str:
    """Degrees without rounding away precision: 110.7207 stays 110.7207."""
    return f"{x:.6f}".rstrip("0").rstrip(".")


def ncbi_latlon(v: str) -> str:
    p = parse_latlon(v)
    if p is None:
        return ""
    lat, lon = p
    return f"{deg(abs(lat))} {'S' if lat < 0 else 'N'} {deg(abs(lon))} {'W' if lon < 0 else 'E'}"


def split_geo(geo: str) -> tuple[str, str]:
    """'USA: Yellowstone' -> ('USA', 'Yellowstone')."""
    country, _, region = (geo or "").partition(":")
    return country.strip(), region.strip()


# --------------------------------------------------------------------------- fetching from NCBI


class FetchError(RuntimeError):
    pass


class Eutils:
    def __init__(self, base: str = EUTILS, api_key: str | None = None, retries: int = 4, pause: float | None = None,
                 timeout: float = 60):
        self.base = base.rstrip("/")
        self.api_key = api_key
        self.retries = retries
        self.pause = (0.12 if api_key else 0.4) if pause is None else pause
        self.timeout = timeout

    def get(self, tool: str, **params) -> bytes:
        params = {k: v for k, v in params.items() if v is not None}
        params.setdefault("tool", "mag_submit")
        if self.api_key:
            params["api_key"] = self.api_key
        data = urllib.parse.urlencode(params).encode()
        url = f"{self.base}/{tool}.fcgi"
        last = None
        wait = 0.0
        for attempt in range(self.retries + 1):
            time.sleep(max(wait, self.pause * (1 + 2 * attempt)))
            wait = 0.0
            try:
                with urllib.request.urlopen(urllib.request.Request(url, data=data), timeout=self.timeout) as r:
                    return r.read()
            except urllib.error.HTTPError as exc:
                last = exc
                if exc.code in (429, 503):      # NCBI busy: its Retry-After, else 10, 20, 40, 80 s
                    wait = 10.0 * 2 ** attempt
                    try:
                        wait = min(300.0, float(exc.headers.get("Retry-After") or wait))
                    except ValueError:
                        pass
                elif exc.code < 500:
                    break                       # a bad request stays bad: do not repeat it
            except (urllib.error.URLError, TimeoutError, ConnectionError) as exc:
                last = exc
        raise FetchError(f"{url}: {last}")

    def search_fetch(self, db: str, term: str, **fetch) -> bytes:
        j = json.loads(self.get("esearch", db=db, term=term, usehistory="y", retmode="json", retmax="0"))
        r = j.get("esearchresult", {})
        if "ERROR" in r or "count" not in r:    # a failed search is not "no such sample"
            raise FetchError(f"esearch {db}: {r.get('ERROR') or j}")
        n = int(r["count"] or 0)
        if n == 0:
            return b""
        # without retmax a history fetch can return only the first 20 records
        return self.get("efetch", db=db, WebEnv=r["webenv"], query_key=r["querykey"], retstart="0",
                        retmax=str(n), **fetch)


def _chunks(xs: list[str], n: int):
    for i in range(0, len(xs), n):
        yield xs[i:i + n]


def fetch_runinfo(eu: Eutils, runs: list[str]) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for part in _chunks(sorted(set(runs)), 100):
        text = eu.search_fetch("sra", " OR ".join(f"{r}[Accession]" for r in part),
                               rettype="runinfo", retmode="text").decode("utf-8", "replace")
        for row in csv.DictReader(io.StringIO(text)):
            if row.get("Run") in part:
                out[row["Run"]] = row
    return out


def parse_biosamples(xml: bytes) -> dict[str, dict]:
    out: dict[str, dict] = {}
    if not xml.strip():
        return out
    root = ET.fromstring(xml)
    for bs in root.iter("BioSample"):
        acc = bs.get("accession", "")
        rec: dict[str, str] = {}
        org = bs.find("Description/Organism")
        if org is not None:
            rec["source_organism"] = org.get("taxonomy_name") or (org.findtext("OrganismName") or "")
        for a in bs.iter("Attribute"):
            name = a.get("harmonized_name") or a.get("attribute_name") or ""
            name = _ALIASES.get(name, name)
            val = (a.text or "").strip()
            if name in FIELDS_FROM_BIOSAMPLE and val and not rec.get(name):
                rec[name] = val
        out[acc] = rec
    return out


def fetch_biosamples(eu: Eutils, accs: list[str]) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for part in _chunks(sorted({a for a in accs if a}), 100):
        xml = eu.search_fetch("biosample", " OR ".join(f"{a}[accn]" for a in part), retmode="xml")
        out.update(parse_biosamples(xml))
    return out


def merge_sources(existing: list[dict], fetched: list[dict], refresh: bool = False) -> list[dict]:
    """Keep what a person typed into source_metadata.tsv: fetched values only fill empty cells
    (or, with refresh, replace every cell NCBI has a value for)."""
    by = {r["run"]: dict(r) for r in existing if r.get("run")}
    for f in fetched:
        cur = by.get(f["run"])
        if cur is None:
            by[f["run"]] = f
            continue
        if refresh:         # a lookup that found nothing must not wipe what is there
            by[f["run"]] = {**cur, **{k: v for k, v in f.items() if v or k == "notes"}}
            continue
        for k, v in f.items():
            if v and not (cur.get(k) or "").strip():
                cur[k] = v
    return [by[k] for k in sorted(by)]
