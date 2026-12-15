"""Add a BUSCO lineage set to [commands] markers in pilot.toml (euk_qc scan-markers --lineage).

    python add_marker_set.py PILOT_TOML LINEAGE_DIR

Appends LINEAGE_DIR to the --lineage list when it is not there yet, keeps a timestamped .bak
copy, and checks that the result parses and that only that one path was added. It refuses
(and changes nothing) when [commands] markers is not euk_qc scan-markers, or when --lineage
is not the last option of the command: then add the path by hand. Prints what it did.
"""
import datetime
import re
import shutil
import sys
import tomllib
from pathlib import Path


def quoted(p):
    if "'" not in p:
        return "'" + p + "'"      # TOML literal string: backslashes stay as they are
    return '"' + p.replace("\\", "\\\\").replace('"', '\\"') + '"'


def add(text: str, lineage: str) -> tuple[str, str]:
    """-> (new text, message). The text is unchanged when nothing needs doing."""
    cmd = tomllib.loads(text).get("commands", {}).get("markers")
    if not isinstance(cmd, list) or "scan-markers" not in cmd or "--lineage" not in cmd:
        raise ValueError("[commands] markers is not euk_qc scan-markers with --lineage; add the set by hand")
    i = cmd.index("--lineage")
    sets = cmd[i + 1:]
    if any(str(x).startswith("--") for x in sets):
        raise ValueError("--lineage is not the last option of [commands] markers; add the set by hand")
    norm = lambda p: str(p).replace("/", "\\").rstrip("\\").lower()   # noqa: E731
    if norm(lineage) in {norm(s) for s in sets}:
        return text, f"[commands] markers already grades with {lineage}"
    sec = re.search(r"(?m)^[ \t]*\[[ \t]*commands[ \t]*\][ \t]*(#.*)?$", text)
    key = re.compile(r"(?m)^[ \t]*markers[ \t]*=[ \t]*\[").search(text, sec.end())
    nxt = re.search(r"(?m)^[ \t]*\[", text[sec.end():])
    if not key or (nxt and key.start() > sec.end() + nxt.start()):
        raise ValueError("could not find markers = [ in [commands]; add the set by hand")
    # the closing bracket of the array: the first ] outside a string
    pos, quote, last = key.end(), None, key.end()     # last: just after the last value character
    while pos < len(text):
        ch = text[pos]
        if quote:
            last = pos + 1
            if ch == "\\" and quote == '"':
                pos += 1
            elif ch == quote:
                quote = None
        elif ch in "'\"":
            quote = ch
            last = pos + 1
        elif ch == "#":
            pos = text.index("\n", pos) if "\n" in text[pos:] else len(text)
            continue
        elif ch == "]":
            break
        elif not ch.isspace():
            last = pos + 1
        pos += 1
    else:
        raise ValueError("markers = [ is not closed; add the set by hand")
    # after the last value (and its comma, if any), so a comment at the end of a line stays a comment
    sep = "" if text[last - 1] == "," else ","
    new = text[:last] + f"{sep} {quoted(lineage)}" + text[last:]
    got = tomllib.loads(new)["commands"]["markers"]
    if got != cmd + [lineage]:
        raise ValueError("the edit did not give the expected command; add the set by hand")
    return new, f"[commands] markers: added {lineage} to --lineage"


def main(argv) -> int:
    if len(argv) != 3:
        print(__doc__, file=sys.stderr)
        return 2
    path, lineage = Path(argv[1]), argv[2]
    text = path.read_text(encoding="utf-8-sig")   # Notepad may add a BOM
    try:
        new, msg = add(text, lineage)
    except (ValueError, tomllib.TOMLDecodeError) as e:
        print(f"pilot.toml not changed: {e}", file=sys.stderr)
        return 1
    if new != text:
        bak = path.with_name(path.name + "." + datetime.datetime.now().strftime("%Y%m%d_%H%M%S") + ".bak")
        shutil.copy2(path, bak)
        path.write_text(new, encoding="utf-8")
        msg += f" (backup {bak.name})"
    print(msg)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
