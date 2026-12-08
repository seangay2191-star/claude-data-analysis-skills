#!/usr/bin/env python3
"""
Kinase-specific analysis: is the binder positioned to compete with a substrate?

A protein kinase has two substrates:
  (1) ATP / nucleotide (the phosphate donor), and
  (2) the protein/peptide phosphoacceptor, which binds in the cleft with its
      target Ser/Thr/Tyr next to the catalytic-loop (HRD) Asp and the ATP
      gamma-phosphate.

This script locates the canonical catalytic motifs in the kinase chain by
sequence (Gly-rich P-loop, the VAIK catalytic Lys, the HRD catalytic Asp, the
DFG Asp) and measures, from the model coordinates, how close the binder gets to
the catalytic machinery. From those distances it classifies the binder as:
  - ATP-competitive  (sits in / over the nucleotide pocket),
  - substrate(phosphoacceptor)-competitive (occupies the catalytic/substrate
    groove near the HRD Asp and gamma-phosphate), or
  - non-orthosteric / possibly allosteric (binds a surface remote from both).

Usage:
    python kinase_competition.py <results_dir> [--kinase <chainID>] \
        [--binder <chainID>] [--out <dir>]

Auto-detects the kinase (longest protein chain), binder (next protein chain),
and ATP/ligand chain if not given.

Caveats it prints: the protein substrate is usually NOT in the AF3 job, so
competition is inferred geometrically, not directly modeled; and this is not
functional data. The decisive test is a kinase activity assay +/- binder
(competitive -> Km shifts; allosteric -> kcat/Vmax shifts).
"""
import sys, os, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import af3common as af

MOTIFS = {
    "Gly-rich P-loop (GxGxxG)": ("GSGSFG", None),   # any G.G..G fallback below
    "VAIK catalytic Lys":       ("VAIK", 3),         # K is 4th residue (offset 3)
    "HRD catalytic Asp":        ("HRD", 2),          # D is 3rd residue (offset 2)
    "DFG Mg-binding Asp":       ("DFG", 0),          # D is 1st residue
}


def find_motif(seq, motif):
    i = seq.find(motif)
    return (i + 1) if i >= 0 else None  # 1-based start, or None


def find_ploop(seq):
    import re
    m = re.search(r"G.G..G", seq)
    return (m.start() + 1) if m else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results_dir")
    ap.add_argument("--kinase", default=None)
    ap.add_argument("--binder", default=None)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    work, prefix = af.locate_job(args.results_dir)
    atoms = af.parse_cif(af.model_path(work, prefix, 0))
    chains = af.chain_ids(atoms)
    prot = sorted([c for c in chains if af.chain_kind(atoms, c) == "protein"],
                  key=lambda c: -len(af.chain_sequence(atoms, c)))
    ligs = [c for c in chains if af.chain_kind(atoms, c) == "ligand"]
    kinase = args.kinase or (prot[0] if prot else chains[0])
    binder = args.binder or (prot[1] if len(prot) > 1 else None)
    if binder is None:
        sys.exit("Need at least two protein chains (kinase + binder).")
    atp = ligs[0] if ligs else None
    seq = af.chain_sequence(atoms, kinase)
    print(f"kinase chain = {kinase} ({len(seq)} aa), binder chain = {binder}, "
          f"ligand chain = {atp}")

    print("\n" + "=" * 72)
    print("Catalytic motifs (numbering = position within the modeled kinase chain)")
    print("=" * 72)
    ploop = find_ploop(seq)
    print(f"  Gly-rich P-loop (G.G..G) : {'res '+str(ploop) if ploop else 'not found'}")
    sites = {}
    for name, (m, off) in MOTIFS.items():
        if m in ("GSGSFG",):
            continue
        start = find_motif(seq, m)
        if start is not None and off is not None:
            sites[name] = start + off
            print(f"  {name:26s}: {m} at {start}, catalytic residue = {start + off}")
        else:
            print(f"  {name:26s}: {m} NOT FOUND (non-canonical or numbering offset)")

    catLys = sites.get("VAIK catalytic Lys")
    catAsp = sites.get("HRD catalytic Asp")
    dfgAsp = sites.get("DFG Mg-binding Asp")

    Bxyz = np.array([a["xyz"] for a in atoms if a["chain"] == binder and a["elem"] != "H"])

    def min_to(pred):
        sel = [a for a in atoms if pred(a)]
        if not sel or not len(Bxyz):
            return None
        best = 1e9
        for a in sel:
            d = float(np.min(np.linalg.norm(Bxyz - a["xyz"], axis=1)))
            if d < best:
                best = d
        return best

    print("\n" + "=" * 72)
    print("Binder proximity to the catalytic / substrate machinery (model 0)")
    print("=" * 72)
    d_gamma = (min_to(lambda a: a["chain"] == atp and a["atom"] in ("PG", "O1G", "O2G", "O3G"))
               if atp else None)
    d_atp = min_to(lambda a: a["chain"] == atp) if atp else None
    d_catAsp = (min_to(lambda a: a["chain"] == kinase and a["seq"] == catAsp
                       and a["atom"] in ("OD1", "OD2", "CG")) if catAsp else None)
    d_catLys = (min_to(lambda a: a["chain"] == kinase and a["seq"] == catLys
                       and a["atom"] in ("NZ", "CE")) if catLys else None)
    d_dfg = (min_to(lambda a: a["chain"] == kinase and a["seq"] == dfgAsp
                    and a["atom"] in ("OD1", "OD2", "CG")) if dfgAsp else None)

    def show(label, d):
        if d is None:
            print(f"  {label:38s}: n/a"); return
        flag = ("DIRECT (occludes)" if d <= 4.5 else "near rim" if d <= 8 else "remote")
        print(f"  {label:38s}: {d:6.2f} Å  [{flag}]")

    show("ATP gamma-phosphate (PG/O*G)", d_gamma)
    show("ATP (nearest atom)", d_atp)
    show(f"catalytic Asp{catAsp or '?'} (HRD)", d_catAsp)
    show(f"catalytic Lys{catLys or '?'} (VAIK)", d_catLys)
    show(f"DFG Asp{dfgAsp or '?'}", d_dfg)

    # verdict
    print("\n" + "=" * 72)
    print("VERDICT")
    print("=" * 72)
    atp_comp = (d_atp is not None and d_atp <= 4.5 and d_gamma is not None and d_gamma <= 8)
    cat = [x for x in (d_gamma, d_catAsp) if x is not None]
    sub_comp = bool(cat) and min(cat) <= 6.0
    if atp_comp:
        print("  Likely ATP-competitive: binder occupies the nucleotide pocket.")
    elif sub_comp:
        print("  Likely substrate(phosphoacceptor)-competitive: binder sits in the "
              "catalytic/substrate groove next to the HRD Asp / gamma-phosphate.")
    else:
        near = d_atp is not None and d_atp <= 8
        print("  Not positioned as an orthosteric (ATP- or substrate-competitive) "
              "binder.")
        print(f"    Closest approach to the catalytic center is "
              f"{min([x for x in cat] or [float('nan')]):.1f} Å"
              if cat else "    (catalytic landmarks not located)")
        print("    " + ("It grazes the nucleotide rim (near the adenine end) but stays "
                        "far from the gamma-phosphate." if near else
                        "It binds a surface remote from the active site.")
              + " If functional, the mechanism would more likely be allosteric.")
    print("\nCaveats: the protein substrate is usually absent from the AF3 job, so "
          "competition\nis inferred from geometry, not directly modeled; and this is "
          "not functional data.\nConfirm with a kinase activity assay +/- binder "
          "(Km shift => competitive; kcat/Vmax\nshift => allosteric).")


if __name__ == "__main__":
    main()
