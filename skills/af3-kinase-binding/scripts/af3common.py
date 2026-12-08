#!/usr/bin/env python3
"""
Shared helpers for AlphaFold3 / AlphaFold Server output analysis.

Handles locating a job's files in a results directory (optionally unzipping an
AlphaFold Server .zip first), parsing the mmCIF atom_site table without external
dependencies, and reading the per-model JSON confidence files.

All other scripts in this skill import from here.
"""
import os, json, glob, zipfile, tempfile
import numpy as np

THREE_TO_ONE = {
 'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
 'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S',
 'THR':'T','TRP':'W','TYR':'Y','VAL':'V'}


def locate_job(results_dir):
    """Return (work_dir, prefix). If results_dir holds an AlphaFold Server .zip
    and no extracted files, extract it to a temp dir. prefix is the common
    filename stem shared by *_model_0.cif etc."""
    work = results_dir
    cifs = glob.glob(os.path.join(work, "*_model_*.cif"))
    if not cifs:
        zips = glob.glob(os.path.join(results_dir, "*.zip"))
        if zips:
            work = tempfile.mkdtemp(prefix="af3_")
            with zipfile.ZipFile(zips[0]) as z:
                z.extractall(work)
            cifs = glob.glob(os.path.join(work, "*_model_*.cif"))
    if not cifs:
        raise FileNotFoundError(
            f"No *_model_*.cif found in {results_dir} (or inside a .zip there).")
    base = os.path.basename(sorted(cifs)[0])
    prefix = base.split("_model_")[0]
    return work, prefix


def model_path(work, prefix, i, kind="cif"):
    if kind == "cif":
        return os.path.join(work, f"{prefix}_model_{i}.cif")
    if kind == "full":
        return os.path.join(work, f"{prefix}_full_data_{i}.json")
    if kind == "summary":
        return os.path.join(work, f"{prefix}_summary_confidences_{i}.json")
    raise ValueError(kind)


def n_models(work, prefix):
    return len(glob.glob(os.path.join(work, f"{prefix}_model_*.cif")))


def load_job_request(work, prefix):
    p = os.path.join(work, f"{prefix}_job_request.json")
    if os.path.exists(p):
        return json.load(open(p))
    return None


def parse_cif(path):
    """Parse the mmCIF _atom_site loop. Returns a list of dicts with keys
    elem, atom, comp, chain, seq (int or None), xyz (np.array length 3)."""
    atoms = []
    with open(path) as f:
        lines = f.readlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith("loop_"):
            j = i + 1
            cols = []
            while j < len(lines) and lines[j].strip().startswith("_atom_site."):
                cols.append(lines[j].strip()); j += 1
            if cols and any("_atom_site.Cartn_x" in c for c in cols):
                idx = {c: k for k, c in enumerate(cols)}
                ie, ia = idx["_atom_site.type_symbol"], idx["_atom_site.label_atom_id"]
                ic, ich = idx["_atom_site.label_comp_id"], idx["_atom_site.label_asym_id"]
                ix, iy, iz = (idx["_atom_site.Cartn_x"], idx["_atom_site.Cartn_y"],
                              idx["_atom_site.Cartn_z"])
                iseq = idx.get("_atom_site.auth_seq_id", idx.get("_atom_site.label_seq_id"))
                k = j
                while k < len(lines) and not lines[k].startswith(("loop_", "#", "_")):
                    t = lines[k].split()
                    if len(t) >= len(cols):
                        try: seqid = int(t[iseq])
                        except (ValueError, TypeError): seqid = None
                        atoms.append({"elem": t[ie], "atom": t[ia], "comp": t[ic],
                                      "chain": t[ich], "seq": seqid,
                                      "xyz": np.array([float(t[ix]), float(t[iy]), float(t[iz])])})
                    k += 1
                i = k; continue
        i += 1
    return atoms


def chain_ids(atoms):
    seen = []
    for a in atoms:
        if a["chain"] not in seen:
            seen.append(a["chain"])
    return seen


def chain_kind(atoms, chain):
    """Classify a chain as 'protein' or 'ligand' from its residue composition."""
    comps = {a["comp"] for a in atoms if a["chain"] == chain}
    n_aa = len(comps & set(THREE_TO_ONE))
    return "protein" if n_aa >= 3 else "ligand"


def chain_sequence(atoms, chain):
    """One-letter sequence for a protein chain, ordered by residue number."""
    seen = {}
    for a in atoms:
        if a["chain"] == chain and a["seq"] is not None and a["comp"] in THREE_TO_ONE:
            seen[a["seq"]] = THREE_TO_ONE[a["comp"]]
    return "".join(seen[s] for s in sorted(seen))


def min_interchain_distance(atoms, c1, c2, heavy_only=True):
    A = np.array([a["xyz"] for a in atoms if a["chain"] == c1 and (not heavy_only or a["elem"] != "H")])
    B = np.array([a["xyz"] for a in atoms if a["chain"] == c2 and (not heavy_only or a["elem"] != "H")])
    if len(A) == 0 or len(B) == 0:
        return None
    best = 1e9
    for v in A:
        d = float(np.min(np.linalg.norm(B - v, axis=1)))
        if d < best:
            best = d
    return best
