#!/usr/bin/env python3
"""
Map the binder-target interface from AlphaFold3 coordinates and draw figures.

Usage:
    python interface.py <results_dir> --target <chainID> --binder <chainID> \
        [--cutoff 5.0] [--out <dir>]

If --target/--binder are omitted the script auto-picks: the longest protein
chain = target, the next protein chain = binder, and any ligand chain (e.g.
ATP) is detected automatically for the distance check.

Outputs (PNG + CSV) into --out (default = results_dir):
  - PAE_top_model.png, PAE_all_models.png : confidence of relative placement
  - contact_map.png   : per-residue target x binder closest-distance heatmap
  - interface_3D.png  : Calpha backbone trace, interface residues highlighted
  - interface_contacts.csv : every target residue within cutoff of the binder

Contacts are distance-based (heavy-atom <= cutoff) computed from the real 3D
coordinates, independent of AF3's contact_probs, so they cross-check the
confidence metrics.
"""
import sys, os, json, argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import af3common as af


def pick_chains(atoms):
    chains = af.chain_ids(atoms)
    prot = [c for c in chains if af.chain_kind(atoms, c) == "protein"]
    lig = [c for c in chains if af.chain_kind(atoms, c) == "ligand"]
    prot.sort(key=lambda c: -len(af.chain_sequence(atoms, c)))
    target = prot[0] if prot else chains[0]
    binder = prot[1] if len(prot) > 1 else (prot[0] if prot else chains[0])
    return target, binder, lig


def plot_pae(work, prefix, target, binder, outdir):
    nm = af.n_models(work, prefix)
    # top model (model 0 is AF3's default best by ranking in most exports;
    # confidence.py prints the true ranking)
    def load(i):
        full = json.load(open(af.model_path(work, prefix, i, "full")))
        return np.array(full["pae"]), full["token_chain_ids"]
    pae, tc = load(0)
    chains = []
    for c in tc:
        if c not in chains: chains.append(c)
    bnds = {c: (min(k for k in range(len(tc)) if tc[k] == c),
                max(k for k in range(len(tc)) if tc[k] == c)) for c in chains}
    fig, ax = plt.subplots(figsize=(7.4, 6.4))
    im = ax.imshow(pae, cmap="Greens_r", vmin=0, vmax=31.75, origin="upper")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04).set_label("Predicted Aligned Error (Å)")
    yoffs = {}
    for n, c in enumerate(chains):
        lo, hi = bnds[c]
        for v in (lo - 0.5, hi + 0.5):
            ax.axhline(v, color="black", lw=0.6); ax.axvline(v, color="black", lw=0.6)
        mid = (lo + hi) / 2
        yoff = -6 if (hi - lo) > len(tc) * 0.1 else (-6 - 10 * (n % 2))
        ax.text(mid, yoff, f"chain {c}", ha="center", va="bottom", fontsize=9, fontweight="bold")
        ax.text(len(tc) + 4, mid, f"chain {c}", ha="left", va="center", fontsize=8,
                fontweight="bold", rotation=-90)
    ax.set_ylim(len(tc) + 1, -24)
    ax.set_title("PAE — model 0. Dark off-diagonal = confident relative placement", fontsize=9)
    ax.set_xlabel("scored token"); ax.set_ylabel("aligned token")
    fig.tight_layout(); p1 = os.path.join(outdir, "PAE_top_model.png")
    fig.savefig(p1, dpi=160); plt.close(fig)

    fig, axes = plt.subplots(1, nm, figsize=(3.2 * nm, 3.6))
    if nm == 1: axes = [axes]
    for i, axx in enumerate(axes):
        p, tci = load(i)
        axx.imshow(p, cmap="Greens_r", vmin=0, vmax=31.75, origin="upper")
        bb = {c: (min(k for k in range(len(tci)) if tci[k] == c),
                  max(k for k in range(len(tci)) if tci[k] == c)) for c in chains}
        for c in chains:
            lo, hi = bb[c]
            for v in (lo - 0.5, hi + 0.5):
                axx.axhline(v, color="black", lw=0.4); axx.axvline(v, color="black", lw=0.4)
        axx.set_title(f"model {i}", fontsize=9); axx.set_xticks([]); axx.set_yticks([])
    fig.suptitle("PAE across all models (consistent off-diagonal = reproducible interface)", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.95]); p2 = os.path.join(outdir, "PAE_all_models.png")
    fig.savefig(p2, dpi=150); plt.close(fig)
    return p1, p2


def contacts_and_figs(work, prefix, target, binder, ligs, cutoff, outdir):
    atoms = af.parse_cif(af.model_path(work, prefix, 0))
    A = [a for a in atoms if a["chain"] == target and a["elem"] != "H"]
    B = [a for a in atoms if a["chain"] == binder and a["elem"] != "H"]
    bseq = af.chain_sequence(atoms, binder)
    Bxyz = np.array([b["xyz"] for b in B])

    res_min = {}
    pair_min = defaultdict(lambda: 1e9)
    for a in A:
        d = np.linalg.norm(Bxyz - a["xyz"], axis=1)
        jm = int(np.argmin(d)); dm = float(d[jm])
        key = (a["seq"], a["comp"])
        if key not in res_min or dm < res_min[key][0]:
            res_min[key] = (dm, a["atom"], B[jm]["seq"], B[jm]["atom"])
        for j, dd in enumerate(d):
            kk = (a["seq"], B[j]["seq"])
            if dd < pair_min[kk]: pair_min[kk] = dd

    contacts = sorted([(k[0], k[1], v[0], v[1], v[2], v[3])
                       for k, v in res_min.items() if v[0] <= cutoff])
    csv = os.path.join(outdir, "interface_contacts.csv")
    with open(csv, "w") as f:
        f.write("target_resnum,target_resname,min_dist_A,target_atom,binder_resnum,binder_resname,binder_atom\n")
        for rn, rc, dist, aatom, brn, batom in contacts:
            baa = bseq[brn - 1] if brn and 1 <= brn <= len(bseq) else "?"
            f.write(f"{rn},{rc},{dist:.2f},{aatom},{brn},{baa},{batom}\n")

    # binder-ligand min distances
    lig_dists = {}
    for lc in ligs:
        d = af.min_interchain_distance(atoms, binder, lc)
        lig_dists[lc] = d

    # contact map
    krs = sorted({c[0] for c in contacts})
    brs_all = sorted({k[1] for k in pair_min})
    M = np.full((len(krs), len(brs_all)), np.nan)
    for ii, kr in enumerate(krs):
        for jj, br in enumerate(brs_all):
            dd = pair_min.get((kr, br), 1e9)
            if dd <= 8.0: M[ii, jj] = dd
    fig, ax = plt.subplots(figsize=(max(7, 0.32 * len(brs_all)), max(3.5, 0.32 * len(krs))))
    im = ax.imshow(M, cmap="viridis_r", vmin=2.5, vmax=8.0, aspect="auto")
    fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02).set_label("min heavy-atom distance (Å)")
    ax.set_xticks(range(len(brs_all)))
    ax.set_xticklabels([f"{bseq[b-1]}{b}" if b and 1<=b<=len(bseq) else b for b in brs_all],
                       rotation=90, fontsize=7)
    rc_of = {c[0]: c[1] for c in contacts}
    ax.set_yticks(range(len(krs)))
    ax.set_yticklabels([f"{rc_of[k]}{k}" for k in krs], fontsize=7)
    ax.set_xlabel("binder residue"); ax.set_ylabel("target interface residue")
    ax.set_title(f"Target–binder contact distances (model 0, ≤8 Å shown; contact ≤{cutoff} Å)", fontsize=9)
    fig.tight_layout(); cmap_p = os.path.join(outdir, "contact_map.png")
    fig.savefig(cmap_p, dpi=160); plt.close(fig)

    # 3D figure
    def ca(chain):
        cas = [a for a in atoms if a["chain"] == chain and a["atom"] == "CA"]
        cas.sort(key=lambda a: (a["seq"] if a["seq"] is not None else 0))
        return np.array([a["xyz"] for a in cas]), [a["seq"] for a in cas]
    Aca, Aseq = ca(target); Bca, Bseq = ca(binder)
    iface_k = {c[0] for c in contacts}; anchors = sorted({c[4] for c in contacts if c[4]})
    fig = plt.figure(figsize=(10, 8)); ax = fig.add_subplot(111, projection="3d")
    if len(Aca): ax.plot(*Aca.T, color="#9ecae1", lw=1.4, label=f"target {target}")
    if len(Bca): ax.plot(*Bca.T, color="#08519c", lw=3.0, label=f"binder {binder}")
    for lc in ligs:
        L = np.array([a["xyz"] for a in atoms if a["chain"] == lc and a["elem"] != "H"])
        if len(L): ax.scatter(*L.T, color="#fec44f", s=14, label=f"ligand {lc}")
    for xyz, s in zip(Aca, Aseq):
        if s in iface_k:
            ax.scatter(*xyz, color="#de2d26", s=40); ax.text(*xyz, f" {s}", fontsize=7, color="#a50f15")
    for xyz, s in zip(Bca, Bseq):
        if s in anchors:
            aa = bseq[s-1] if s and 1 <= s <= len(bseq) else ""
            ax.text(*xyz, f" {aa}{s}", fontsize=7, color="#08306b")
    ax.set_title("Interface (model 0): red = target interface residues; "
                 "gold = ligand; thick blue = binder", fontsize=10)
    ax.legend(loc="upper left", fontsize=8)
    ax.set_xticklabels([]); ax.set_yticklabels([]); ax.set_zticklabels([])
    ax.view_init(elev=18, azim=-60); fig.tight_layout()
    p3d = os.path.join(outdir, "interface_3D.png"); fig.savefig(p3d, dpi=160); plt.close(fig)
    return contacts, lig_dists, csv, cmap_p, p3d, bseq


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results_dir")
    ap.add_argument("--target", default=None)
    ap.add_argument("--binder", default=None)
    ap.add_argument("--cutoff", type=float, default=5.0)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    work, prefix = af.locate_job(args.results_dir)
    outdir = args.out or args.results_dir
    os.makedirs(outdir, exist_ok=True)
    atoms = af.parse_cif(af.model_path(work, prefix, 0))
    at, bn, ligs = pick_chains(atoms)
    target = args.target or at; binder = args.binder or bn
    print(f"target chain = {target}, binder chain = {binder}, ligand chains = {ligs}")

    p1, p2 = plot_pae(work, prefix, target, binder, outdir)
    contacts, lig_dists, csv, cmap_p, p3d, bseq = contacts_and_figs(
        work, prefix, target, binder, ligs, args.cutoff, outdir)

    print(f"\nTarget interface residues (≤{args.cutoff} Å of binder): "
          f"{[f'{c[1]}{c[0]}' for c in contacts]}")
    print("\nClosest contacts (target residue -> binder partner):")
    for rn, rc, dist, aatom, brn, batom in contacts:
        baa = bseq[brn-1] if brn and 1 <= brn <= len(bseq) else "?"
        print(f"  {rc}{rn:<5}{aatom:<5}-- {dist:4.2f} Å -- binder {baa}{brn} {batom}")
    for lc, d in lig_dists.items():
        print(f"\nBinder–ligand({lc}) min heavy-atom distance: "
              f"{d:.2f} Å  ({'contact' if d and d<=args.cutoff else 'no direct contact'})")
    print("\nWrote:", ", ".join(os.path.basename(p) for p in (p1, p2, csv, cmap_p, p3d)))


if __name__ == "__main__":
    main()
