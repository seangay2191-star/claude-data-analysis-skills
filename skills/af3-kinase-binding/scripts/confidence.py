#!/usr/bin/env python3
"""
Summarize AlphaFold3 confidence metrics for a protein + binder (+ ligand) job
and give a binding-likelihood readout.

Usage:
    python confidence.py <results_dir> [--out <dir>]

<results_dir> is the folder with *_model_*.cif / *_summary_confidences_*.json
(or an AlphaFold Server .zip; it will be unzipped automatically).

What it reports, per model and ranked by AF3 ranking_score:
  - overall ipTM / pTM / ranking_score, has_clash, fraction_disordered
  - chain_pair_iptm for every chain pair (the interface confidence that
    actually bears on whether two chains are predicted to associate)
  - per-chain mean pLDDT
  - min inter-chain PAE for each pair

Interpretation guide (printed): interface ipTM > ~0.6 is suggestive of a real
interface, < ~0.4 is weak; values must be read together with whether the result
is reproducible across the 5 models. AF3 has no concept of affinity, so a
confident pose is a geometry prediction, not a Kd.
"""
import sys, os, json, argparse, statistics
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import af3common as af


def per_chain_plddt(full):
    ac = full["atom_chain_ids"]; ap = full["atom_plddts"]
    out = {}
    for c in sorted(set(ac)):
        vals = [ap[k] for k in range(len(ac)) if ac[k] == c]
        out[c] = round(statistics.mean(vals), 1)
    return out


def min_pae_pairs(full, chains):
    tc = full["token_chain_ids"]; pae = full["pae"]
    idx = {c: [k for k in range(len(tc)) if tc[k] == c] for c in chains}
    out = {}
    for a in chains:
        for b in chains:
            if a < b:
                m = min(min(pae[i][j] for j in idx[b]) for i in idx[a])
                out[(a, b)] = round(m, 2)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results_dir")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    work, prefix = af.locate_job(args.results_dir)
    nm = af.n_models(work, prefix)
    atoms0 = af.parse_cif(af.model_path(work, prefix, 0))
    chains = af.chain_ids(atoms0)
    kinds = {c: af.chain_kind(atoms0, c) for c in chains}

    print("=" * 74)
    print(f"AlphaFold3 job: {prefix}")
    print(f"{nm} models | chains: " +
          ", ".join(f"{c}({kinds[c]}" +
                    (f",{len(af.chain_sequence(atoms0, c))}aa)" if kinds[c]=='protein'
                     else ")") for c in chains))
    jr = af.load_job_request(work, prefix)
    if jr:
        try:
            seqs = jr[0]["sequences"]
            print("job_request entities: " + ", ".join(
                (s.get("proteinChain", s.get("ligand", {})).get("sequence",
                 s.get("ligand", {}).get("ligand", "?")) if isinstance(s, dict) else "?")[:24]
                for s in seqs))
        except Exception:
            pass
    print("=" * 74)

    rows = []
    for i in range(nm):
        sc = json.load(open(af.model_path(work, prefix, i, "summary")))
        full = json.load(open(af.model_path(work, prefix, i, "full")))
        plddt = per_chain_plddt(full)
        paes = min_pae_pairs(full, chains)
        cp = sc.get("chain_pair_iptm")
        rows.append({"i": i, "sc": sc, "plddt": plddt, "paes": paes, "cp": cp})

    rows.sort(key=lambda r: -r["sc"].get("ranking_score", 0))

    print("\nPER-MODEL (ranked by AF3 ranking_score)")
    print(f"{'model':<7}{'rank':<7}{'ipTM':<7}{'pTM':<7}{'clash':<7}")
    for r in rows:
        s = r["sc"]
        print(f"{r['i']:<7}{s.get('ranking_score','?'):<7}{s.get('iptm','?'):<7}"
              f"{s.get('ptm','?'):<7}{s.get('has_clash','?'):<7}")

    top = rows[0]
    print(f"\nTOP MODEL = model {top['i']}")
    print("  per-chain mean pLDDT:", top["plddt"])
    print("  min inter-chain PAE (A):", {f"{a}-{b}": v for (a, b), v in top["paes"].items()})
    if top["cp"]:
        print("  chain_pair_iptm matrix (rows/cols follow chain order "
              f"{chains[:len(top['cp'])]}):")
        for row in top["cp"]:
            print("    ", row)
        # name the protein-protein and protein-ligand interfaces
        print("\n  Interface ipTM by pair:")
        for ai in range(len(chains)):
            for bi in range(ai + 1, len(chains)):
                if ai < len(top["cp"]) and bi < len(top["cp"][ai]):
                    val = top["cp"][ai][bi]
                    tag = f"{chains[ai]}({kinds[chains[ai]]})-{chains[bi]}({kinds[chains[bi]]})"
                    verdict = ("confident" if val >= 0.6 else
                               "moderate" if val >= 0.5 else
                               "weak" if val >= 0.4 else "low")
                    print(f"    {tag:32s} ipTM={val:<5} -> {verdict}")

    # reproducibility of each interface across models
    print("\n  Interface ipTM across all 5 models (reproducibility check):")
    for ai in range(len(chains)):
        for bi in range(ai + 1, len(chains)):
            vals = []
            for r in rows:
                if r["cp"] and ai < len(r["cp"]) and bi < len(r["cp"][ai]):
                    vals.append(r["cp"][ai][bi])
            if vals:
                tag = f"{chains[ai]}-{chains[bi]}"
                print(f"    {tag:8s} {['%.2f'%v for v in vals]}  "
                      f"(min {min(vals):.2f}, max {max(vals):.2f})")

    print("\nReading guide: interface ipTM > ~0.6 suggestive, 0.4-0.6 ambiguous, "
          "<0.4 weak.\nConsistent values across all 5 models matter as much as the "
          "best single value.\nAF3 predicts geometry, not affinity: a confident "
          "pose is not a Kd or a binding assay.")


if __name__ == "__main__":
    main()
