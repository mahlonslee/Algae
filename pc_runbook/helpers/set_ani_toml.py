"""Point pilot.toml at the genome ANI database: [paths] genome_ani_src and [ani] db.

    python set_ani_toml.py PILOT_TOML GENOME_ANI_SRC DB_DIR

Edits only those two lines (adding them, and the [ani] section, when missing), keeps a
timestamped .bak copy, and checks the result still parses; a comment at the end of a rewritten line is dropped. Prints what it changed.
"""
import datetime
import re
import shutil
import sys
import tomllib
from pathlib import Path

path, src, db = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
text = path.read_text(encoding="utf-8-sig")   # Notepad may add a BOM
orig = text


def quoted(p):
    if "'" not in p:
        return "'" + p + "'"      # TOML literal string: backslashes stay as they are
    return '"' + p.replace("\\", "\\\\").replace('"', '\\"') + '"'   # basic string, escaped


def set_key(text, section, key, value):
    """Set key = value inside [section]; add the key (or the section) if missing."""
    m = re.search(r"(?m)^[ \t]*\[[ \t]*" + re.escape(section) + r"[ \t]*\][ \t]*(#.*)?$", text)
    if not m:
        return text.rstrip("\n") + f"\n\n[{section}]\n{key} = {value}\n"
    start = m.end()
    nxt = re.search(r"(?m)^\[", text[start:])
    end = start + nxt.start() if nxt else len(text)
    body = text[start:end]
    line = re.compile(r"(?m)^[ \t]*" + re.escape(key) + r"[ \t]*=.*$")
    if line.search(body):
        body = line.sub(lambda _: f"{key} = {value}", body, count=1)
    else:
        body = f"\n{key} = {value}" + body
    return text[:start] + body + text[end:]


text = set_key(text, "paths", "genome_ani_src", quoted(src))
text = set_key(text, "ani", "db", quoted(db))
try:
    got = tomllib.loads(text)      # refuse to write a file that no longer parses
except tomllib.TOMLDecodeError as e:
    sys.exit(f"pilot.toml would not parse after the edit ({e}); set [paths] genome_ani_src and [ani] db by hand")
if got.get("ani", {}).get("db") != db or got.get("paths", {}).get("genome_ani_src") != src:
    sys.exit("pilot.toml edit did not take; set [paths] genome_ani_src and [ani] db by hand")
if text == orig:
    print("pilot.toml already points at", db)
else:
    bak = path.with_name(path.name + "." + datetime.datetime.now().strftime("%Y%m%d_%H%M%S") + ".bak")
    shutil.copy2(path, bak)
    path.write_text(text, encoding="utf-8")
    print(f"pilot.toml: genome_ani_src = {src}, [ani] db = {db} (backup {bak.name})")
