"""Settings of a calculation read from the CP2K input and output next to the data files.

Used for the methods paragraph and to warn when compared calculations differ.  Whatever is not found stays None.
"""
from __future__ import annotations

import re
from pathlib import Path
from .i18n import tr

HEAD = 400_000               # the header of a CP2K output is far shorter than this


def _sections(text):
    """Yield (section path, keyword, value); a section itself is reported as (path, "&", its parameter)."""
    variables, stack = {}, []
    for raw in text.splitlines():
        line = re.split(r"[!#]", raw, maxsplit=1)[0].strip()
        m = re.match(r"@SET\s+(\S+)\s+(.*)", line, re.I)
        if m:
            variables[m[1]] = m[2].strip()
            continue
        if not line or line.startswith("@"):
            continue
        line = re.sub(r"\$\{(\w+)\}|\$(\w+)", lambda v: variables.get(v[1] or v[2], v[0]), line)
        if line[0] == "&":
            name, _, arg = line[1:].strip().partition(" ")
            if name.upper() == "END":
                if stack:
                    stack.pop()
            else:
                stack.append(name.upper())
                yield tuple(stack), "&", arg.strip()
            continue
        key, _, val = line.partition(" ")
        yield tuple(stack), key.upper(), val.strip()


def _true(v):
    return v.upper() in ("", "T", "TRUE", ".TRUE.", "ON", "YES")


def parse_input(text):
    """Settings found in the text of a CP2K input file."""
    out = {"functional": None, "vdw": None, "cutoff_Ry": None, "rel_cutoff_Ry": None, "eps_scf": None,
           "basis": {}, "potential": {}, "plus_u": {}, "smearing_K": None}
    arg, parts, hf, kinds = "", [], None, []
    for path, key, val in _sections(text):
        last, tok = path[-1] if path else "", val.split()
        if key == "&":
            if last == "XC_FUNCTIONAL":
                arg = tok[0].upper() if tok else ""
            elif len(path) > 1 and path[-2] == "XC_FUNCTIONAL":
                parts.append(last)
            elif last == "HF" and "XC" in path:
                hf = "1.0"
            elif last == "KIND":
                kinds.append({"label": tok[0] if tok else "", "element": None})
            continue
        if not tok:
            continue
        if last == "HF" and key == "FRACTION":
            hf = tok[0]
        elif last == "PAIR_POTENTIAL" and key == "TYPE":
            out["vdw"] = tok[0].upper()
        elif last == "MGRID" and key in ("CUTOFF", "REL_CUTOFF"):
            try:
                out[key.lower() + "_Ry"] = float(tok[-1]) if len(tok) == 1 or tok[0].upper() == "[RY]" else None
            except ValueError:
                pass
        elif last == "SCF" and key == "EPS_SCF":
            out["eps_scf"] = tok[0]
        elif last == "SMEAR" and key == "ELECTRONIC_TEMPERATURE":
            try:
                out["smearing_K"] = float(tok[-1])
            except ValueError:
                pass
        elif "KIND" in path and kinds:
            k = kinds[-1]
            if last == "KIND" and key == "ELEMENT":
                k["element"] = tok[0]
            elif last == "KIND" and key == "BASIS_SET" and (len(tok) == 1 or tok[0].upper() == "ORB"):
                k["basis"] = tok[-1]
            elif last == "KIND" and key in ("POTENTIAL", "POT"):
                k["potential"] = tok[-1]
            elif last == "DFT_PLUS_U" and key == "U_MINUS_J":
                k["u"] = f"{tok[1]} {tok[0].strip('[]')}" if tok[0].startswith("[") and len(tok) > 1 else f"{tok[0]} a.u."
    if arg and arg not in ("NONE", "NO_SHORTCUT"):
        out["functional"] = arg
    elif parts:
        out["functional"] = "+".join(parts)
    if hf is not None and out["functional"]:
        out["functional"] += f" (HF {hf})"
    for k in kinds:
        el = (k["element"] or re.sub(r"[^A-Za-z].*$", "", k["label"])).capitalize()
        for name in ("basis", "potential"):
            if k.get(name) and k[name] not in out[name].setdefault(el, []):
                out[name][el].append(k[name])
        if k.get("u"):
            out["plus_u"][k["label"]] = k["u"]
    return {k: ({e: v for e, v in x.items() if v} if isinstance(x, dict) else x) for k, x in out.items()}


def read_calculation(folder):
    """{version, functional, ..., files, notes} from the .inp and .out files of a folder."""
    folder = Path(folder)
    out = {"version": None, **parse_input(""), "files": [], "notes": []}
    inputs = []
    for p in sorted(folder.glob("*.inp")):
        try:
            text = p.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        if re.search(r"^\s*&DFT\b", text, re.I | re.M):
            inputs.append((bool(re.search(r"^\s*&(MO_KP|KS_CSR_WRITE)\b", text, re.I | re.M)), p, parse_input(text)))
    if inputs:
        inputs.sort(key=lambda t: not t[0])                       # first the ones that wrote the matrices
        same = [t for t in inputs if t[0] == inputs[0][0]]
        if any(t[2] != same[0][2] for t in same):
            out["notes"].append(tr("文件夹里有 {0} 个设置不同的 .inp，计算参数取自 {1}，请核对", len(same), same[0][1].name))
        out.update(same[0][2])
        out["files"].append(same[0][1].name)
    for p in sorted(folder.glob("*.out")):
        try:
            with open(p, encoding="utf-8", errors="replace") as fh:
                head = fh.read(HEAD)
        except OSError:
            continue
        m = re.search(r"CP2K\| version string:\s*CP2K version\s+(\S+)", head)
        if m:
            out["version"] = m[1]
            out["files"].append(p.name)
            break
    return out
