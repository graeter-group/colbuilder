"""
fibril_check.py - sanity check of a generated fibril PDB (fix_ends branch, 2026-11-24).

Reports what makes a finite fibril section problematic for simulations, in particular for pulling:
  * chains split by TER records inside a chain (same chain ID, residue numbering continues)
  * helices with fewer than 3 chains (fragments left by the fibril-length cut)
  * helices without any crosslink residue ("unconnected helix")
  * crosslink residues without a partner on another helix (e.g. partner removed by the cut)
  * crosslink clusters (helices joined by crosslinks) and their capped ends: clusters with ACE caps only,
    NME caps only, or no caps at all ("unconnected end" -- only one end can be pulled)

Helices are found from the chain-ID sequence (A, B, C ...; a new helix starts when the chain ID does not
increase), not from counting TER records. Crosslink residues = residues not in STANDARD. Two helices are
joined when heavy atoms of their crosslink residues are closer than BOND_CUT (4 A, one crosslink).

    from colbuilder.core.utils.fibril_check import check_fibril
    summary = check_fibril("collagen_fibril_rattus_norvegicus.pdb")   # also writes <pdb>.check.txt
"""
from pathlib import Path
from typing import Dict, List, Union

import numpy as np

from colbuilder.core.utils.logger import setup_logger

LOG = setup_logger(__name__)

STANDARD = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE",
    "PRO", "SER", "THR", "TRP", "TYR", "VAL", "HYP", "ACE", "NME", "HID", "HIE", "HIP", "HSD", "HSE",
    "HSP", "CYX", "ASH", "GLH", "LYN",
}
BOND_CUT = 4.0  # A, heavy atoms of crosslink residues of two helices closer than this = one crosslink
                # (ColBuilder places LYX and LY2/LY3 of one PYD within ~4 A, not at bond length)


def _read(pdb: Path):
    helices: List[Dict] = []
    blocks = 0
    split = 0
    cur_chain = None
    last_resid = None
    in_block = False
    for line in open(pdb):
        if line.startswith(("ATOM", "HETATM")):
            ch = line[21]
            resid = int(line[22:26])
            rn = line[17:20]
            new_block = not in_block or ch != cur_chain
            if new_block:
                blocks += 1
                if helices and ch == cur_chain and last_resid is not None and resid == last_resid + 1:
                    split += 1                       # TER inside a chain
                elif not helices or cur_chain is None or ch <= cur_chain:
                    helices.append({"chains": [], "xl": [], "ace": set(), "nme": set(), "z": []})
                if not helices[-1]["chains"] or helices[-1]["chains"][-1] != ch:
                    helices[-1]["chains"].append(ch)
                cur_chain, in_block = ch, True
            last_resid = resid
            h = helices[-1]
            name = line[12:16].strip()
            if name == "CA":
                h["z"].append(float(line[46:54]) / 10.0)
            if rn == "ACE":
                h["ace"].add((ch, resid))        # count cap residues, not atoms
            elif rn == "NME":
                h["nme"].add((ch, resid))
            if rn not in STANDARD and not name.startswith("H") and name[:1] not in "123":
                h["xl"].append(((ch, resid, rn), [float(line[30:38]), float(line[38:46]), float(line[46:54])]))
        elif line.startswith("TER"):
            in_block = False
    return helices, blocks, split


def check_fibril(pdb_path: Union[str, Path], write: bool = True) -> Dict:
    pdb = Path(pdb_path)
    helices, blocks, split = _read(pdb)
    n = len(helices)

    # crosslink atoms of all helices
    owner, xyz, resk = [], [], []
    for i, h in enumerate(helices):
        for k, x in h["xl"]:
            owner.append(i); xyz.append(x); resk.append((i,) + k)
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    partnered = set()
    if xyz:
        xyz = np.array(xyz); owner = np.array(owner)
        try:
            from scipy.spatial import cKDTree
            pairs = cKDTree(xyz).query_pairs(BOND_CUT, output_type="ndarray")
        except ImportError:  # small systems only
            d = np.linalg.norm(xyz[:, None] - xyz[None], axis=2)
            pairs = np.argwhere(np.triu(d < BOND_CUT, 1))
        for a, b in pairs:
            if owner[a] != owner[b]:
                parent[find(owner[a])] = find(owner[b])
                partnered.add(resk[a]); partnered.add(resk[b])
    xl_res = {k for k in resk}
    unpaired = sorted(xl_res - partnered)

    clusters: Dict[int, List[int]] = {}
    for i in range(n):
        clusters.setdefault(find(i), []).append(i)

    def zr(ids):
        z = [v for i in ids for v in helices[i]["z"]]
        return (min(z), max(z)) if z else (float("nan"), float("nan"))

    frag = [i for i, h in enumerate(helices) if len(h["chains"]) != 3]
    noxl = [i for i, h in enumerate(helices) if not h["xl"]]
    onesided, nocap = [], []
    for ids in clusters.values():
        a = sum(len(helices[i]["ace"]) for i in ids)
        m = sum(len(helices[i]["nme"]) for i in ids)
        if a == 0 and m == 0:
            nocap.append(ids)
        elif (a == 0) != (m == 0):
            onesided.append((ids, "ACE" if a else "NME"))

    lines = [f"fibril_check {pdb.name}: {n} helices, {blocks} chain blocks, "
             f"{len(clusters)} crosslink clusters, ACE {sum(len(h['ace']) for h in helices)}, "
             f"NME {sum(len(h['nme']) for h in helices)}"]
    lines.append(f"  chains split by a TER inside the chain: {split}")
    lines.append(f"  helices with != 3 chains (fragments): {len(frag)}")
    for i in frag:
        lines.append(f"    helix {i}: chains {''.join(helices[i]['chains'])}, z {zr([i])[0]:.1f}-{zr([i])[1]:.1f} nm")
    lines.append(f"  helices without any crosslink (unconnected helix): {len(noxl)}")
    for i in noxl:
        lines.append(f"    helix {i}: {len(helices[i]['z'])} res, z {zr([i])[0]:.1f}-{zr([i])[1]:.1f} nm, "
                     f"ACE {len(helices[i]['ace'])}, NME {len(helices[i]['nme'])}")
    lines.append(f"  crosslink residues without partner on another helix: {len(unpaired)}")
    for u in unpaired[:20]:
        lines.append(f"    helix {u[0]} {u[3]} {u[1]}{u[2]}")
    lines.append(f"  crosslink clusters with caps on ONE side only (unconnected end, pulled at one end): {len(onesided)}")
    for ids, side in onesided:
        lines.append(f"    helices {ids}: {side} only, z {zr(ids)[0]:.1f}-{zr(ids)[1]:.1f} nm")
    lines.append(f"  crosslink clusters without any cap (not pulled): {len(nocap)}")
    for ids in nocap:
        lines.append(f"    helices {ids}: z {zr(ids)[0]:.1f}-{zr(ids)[1]:.1f} nm")

    text = "\n".join(lines) + "\n"
    problems = split or frag or noxl or unpaired or onesided or nocap
    (LOG.warning if problems else LOG.info)(text)
    if write:
        out = pdb.with_suffix(".check.txt")
        out.write_text(text)
        LOG.info(f"fibril check written to {out}")
    return {"helices": n, "split_chains": split, "fragments": frag, "no_crosslink": noxl,
            "unpaired_crosslink_residues": unpaired, "one_sided_clusters": onesided,
            "uncapped_clusters": nocap, "text": text}


if __name__ == "__main__":
    import sys
    for f in sys.argv[1:]:
        print(check_fibril(f)["text"])
