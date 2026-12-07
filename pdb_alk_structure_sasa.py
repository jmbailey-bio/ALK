"""3D atomic-contact, G1202R/L1196M/L1198F/C1156Y/I1171N resistance-clash superposition, outward exit-vector clearance, and 160-pt Shrake-Rupley SASA audit across 11 human ALK (Q9UM73) PDB structures."""

import csv
import json
import math
import shlex
import ssl
import urllib.request
from collections import defaultdict
from pathlib import Path

import numpy as np

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pdb"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "F": 1.47, "CL": 1.75, "BR": 1.85}
PROBE = 1.40


def make_ssl_context():
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except Exception:
        return ssl.create_default_context()


SSL_CTX = make_ssl_context()


def fib_sphere(n: int = 160):
    pts = []
    phi = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(n):
        y = 1.0 - (i / float(n - 1)) * 2.0
        r = math.sqrt(max(0.0, 1.0 - y * y))
        th = phi * i
        pts.append((math.cos(th) * r, y, math.sin(th) * r))
    return pts


SPHERE = fib_sphere(160)


def download_cif(pid: str) -> Path:
    p = CACHE_DIR / f"{pid}.cif"
    if not p.exists():
        req = urllib.request.Request(
            f"https://files.rcsb.org/download/{pid}.cif",
            headers={"User-Agent": "jmbailey-bio-alk/1.0"},
        )
        with urllib.request.urlopen(req, timeout=60, context=SSL_CTX) as r:
            p.write_bytes(r.read())
    return p


def parse_cif_complex(path: Path, target_comp: str | None, alk_chain: str, extra_chains: list[str] | None = None, lig_chain: str | None = None):
    cols = []
    prot = []
    lig = []
    in_atom = False
    lig_inst = None
    allowed_chains = {alk_chain} | set(extra_chains or [])
    lch_target = lig_chain or alk_chain

    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".")[1])
                in_atom = True
            elif in_atom and (s.startswith("#") or s.startswith("_") or s.startswith("loop_")):
                if prot or lig:
                    break
                in_atom = False
            elif in_atom and s:
                parts = shlex.split(s)
                if len(parts) < len(cols):
                    continue
                r = dict(zip(cols, parts))
                if r.get("label_alt_id", ".") not in (".", "?", "A"):
                    continue
                el = r["type_symbol"].upper()
                if el == "H":
                    continue
                ch = r["auth_asym_id"]
                xyz = (float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"]))
                if r["group_PDB"] == "ATOM" and ch in allowed_chains:
                    try:
                        seq_id = int(r["auth_seq_id"])
                    except ValueError:
                        continue
                    prot.append((ch, r["label_comp_id"], seq_id, r["label_atom_id"], el, xyz))
                elif target_comp and r["group_PDB"] == "HETATM" and r["label_comp_id"] == target_comp and ch == lch_target:
                    inst = (ch, r["auth_seq_id"])
                    if lig_inst is None:
                        lig_inst = inst
                    if inst == lig_inst:
                        lig.append((r["label_atom_id"], el, xyz))
    return prot, lig


def dist(a, b) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def sasa_atom(xyz, el: str, pool, skip=None) -> float:
    ri = VDW.get(el, 1.70) + PROBE
    tx, ty, tz = xyz
    nbrs = []
    for i, (nxyz, nr) in enumerate(pool):
        if i == skip:
            continue
        dx, dy, dz = nxyz[0] - tx, nxyz[1] - ty, nxyz[2] - tz
        md = ri + nr
        if dx * dx + dy * dy + dz * dz < md * md:
            nbrs.append((nxyz[0], nxyz[1], nxyz[2], nr * nr))
    exp = 0
    for ux, uy, uz in SPHERE:
        px, py, pz = tx + ri * ux, ty + ri * uy, tz + ri * uz
        occ = False
        for nx, ny, nz, nr2 in nbrs:
            if (px - nx) ** 2 + (py - ny) ** 2 + (pz - nz) ** 2 < nr2:
                occ = True
                break
        if not occ:
            exp += 1
    return 4.0 * math.pi * ri * ri * (exp / len(SPHERE))


def kabsch_align(P: np.ndarray, Q: np.ndarray):
    cp, cq = P.mean(axis=0), Q.mean(axis=0)
    P0, Q0 = P - cp, Q - cq
    H = P0.T @ Q0
    U, _, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1, :] *= -1
        R = Vt.T @ U.T
    P_al = P0 @ R.T + cq
    rmsd = float(np.sqrt(np.mean(np.sum((P_al - Q) ** 2, axis=1))))
    return R, cp, cq, rmsd


def outward_clearance(prot_alk, lig, exit_atom: str):
    """Measure minimum protein heavy-atom clearance at +2, +4, +6 A along the bond-outward vector from exit_atom."""
    p_coords = np.array([a[5] for a in prot_alk])
    l_map = {an: np.array(xyz) for an, _, xyz in lig}
    if exit_atom not in l_map:
        return None, None, None
    pos = l_map[exit_atom]
    nbrs = [np.array(xyz2) for an2, _, xyz2 in lig if an2 != exit_atom and np.linalg.norm(pos - np.array(xyz2)) < 1.92]
    if not nbrs:
        return None, None, None
    vec = sum((pos - nb) / np.linalg.norm(pos - nb) for nb in nbrs)
    nrm = np.linalg.norm(vec)
    if nrm < 1e-6:
        return None, None, None
    u = vec / nrm
    out = []
    for step in (2.0, 4.0, 6.0):
        pt = pos + step * u
        out.append(round(float(np.min(np.linalg.norm(p_coords - pt, axis=1))), 2))
    return tuple(out)


# Curated 11-entry human ALK (UniProt Q9UM73) structural atlas spanning 1st -> 4th-gen ATP inhibitors & 2026 CRBN molecular glue
# Tuple: (pdb_id, res_A, method, rel_date, pmid, complex_desc, site_class, ccd, alk_ch, extra_chs, lig_ch, exit_atom, exit_moiety)
STRUCTURES = [
    ("9GBE", 1.58, "X-ray",   "2024-09-18", "39269178", "G1202R/L1196M ALK KD + NVL-655 / Neladalkib (FDA 4th-gen macrocycle)", "ATP_4thGen",      "A1IJ8", "A", [],    "A", "CL33", "Pyrazole C32-Cl solvent-front vector (CL33 replaced at C32)"),
    ("9XZG", 2.70, "Cryo-EM", "2026-08-05", "42717093", "WT ALK KD + CRBN + TRI-611 (allosteric C-lobe glue; DDB1 absent from coordinates)", "Allosteric_Glue", "A1CRM", "C", ["B"], "B", "C21",  "CRBN-bound C-lobe Arg1382-Pro1390 neosubstrate glue (A1CRM)"),
    ("4CLI", 2.05, "X-ray",   "2014-05-28", "24819116", "WT ALK KD + Lorlatinib / PF-06463922 (3rd-gen macrocycle)",        "ATP_3rdGen",      "5P8",   "A", [],    "A", "C25",  "Pyrazole N-methyl solvent-front vector (C25)"),
    ("4CLJ", 1.66, "X-ray",   "2014-05-28", "24819116", "L1196M ALK KD + Lorlatinib / PF-06463922 (3rd-gen macrocycle)",    "ATP_3rdGen",      "5P8",   "A", [],    "A", "C25",  "Pyrazole N-methyl solvent-front vector (C25)"),
    ("5A9U", 1.60, "X-ray",   "2016-06-08", "26698910", "C1156Y ALK KD + Lorlatinib / PF-06463922 (3rd-gen macrocycle)",    "ATP_3rdGen",      "5P8",   "A", [],    "A", "C25",  "Pyrazole N-methyl solvent-front vector (C25)"),
    ("5AA8", 1.86, "X-ray",   "2016-06-08", "26698910", "C1156Y/L1198F ALK KD + Lorlatinib (lorlatinib-resistant mutant)",  "ATP_3rdGen",      "5P8",   "A", [],    "A", "C25",  "Pyrazole N-methyl solvent-front vector (C25)"),
    ("3AOX", 1.75, "X-ray",   "2011-05-25", "21575866", "WT ALK KD + Alectinib / CH5424802 (2nd-gen TKI)",                  "ATP_2ndGen",      "EMH",   "A", [],    "A", "C35",  "Morpholine C35 solvent-front tail"),
    ("6MX8", 1.96, "X-ray",   "2018-12-12", "27144831", "WT ALK KD + Brigatinib / AP26113 (2nd-gen TKI)",                   "ATP_2ndGen",      "6GY",   "A", [],    "A", "C28",  "Terminal N-methylpiperazine C28 solvent-front tail"),
    ("4MKC", 2.01, "X-ray",   "2014-04-09", "24675041", "WT ALK KD + Ceritinib / LDK378 (2nd-gen TKI)",                     "ATP_2ndGen",      "4MK",   "A", [],    "A", "C12",  "Piperidine C12/N11 solvent-front tail"),
    ("2XP2", 1.90, "X-ray",   "2010-09-15", "21812414", "WT ALK KD + Crizotinib / PF-02341066 (1st-gen TKI)",               "ATP_1stGen",      "VGH",   "A", [],    "A", "C11",  "Piperidine C11/N25 solvent-front tail"),
    ("2YFX", 1.70, "X-ray",   "2011-05-04", "24432909", "L1196M ALK KD + Crizotinib (gatekeeper-resistant mutant)",         "ATP_1stGen",      "VGH",   "A", [],    "A", "C11",  "Piperidine C11/N25 solvent-front tail"),
]


def main():
    # Preload 9GBE (G1202R/L1196M) and 5AA8 (C1156Y/L1198F) reference frames for exact 3D resistance-clash superpositions
    p_9gbe, _ = parse_cif_complex(download_cif("9GBE"), "A1IJ8", "A", [], "A")
    ca_9gbe = {sq: np.array(xyz) for _, _, sq, an, _, xyz in p_9gbe if an == "CA"}
    r1202_atoms = [(an, np.array(xyz)) for _, _, sq, an, _, xyz in p_9gbe if sq == 1202]
    m1196_atoms = [(an, np.array(xyz)) for _, _, sq, an, _, xyz in p_9gbe if sq == 1196]

    p_5aa8, _ = parse_cif_complex(download_cif("5AA8"), "5P8", "A", [], "A")
    ca_5aa8 = {sq: np.array(xyz) for _, _, sq, an, _, xyz in p_5aa8 if an == "CA"}
    f1198_atoms = [(an, np.array(xyz)) for _, _, sq, an, _, xyz in p_5aa8 if sq == 1198]

    summary_rows = []
    lysine_rows = []

    for pid, res_a, method, rel_dt, pmid, desc, sclass, ccd, ach, ex_chs, lch, exit_nm, exit_desc in STRUCTURES:
        cif_p = download_cif(pid)
        prot_full, lig = parse_cif_complex(cif_p, ccd, ach, ex_chs, lch)
        prot_alk = [a for a in prot_full if a[0] == ach]
        assert lig, f"Ligand {ccd} not found in {pid} chain {lch}"
        res_nums = sorted({a[2] for a in prot_alk})

        # Native heavy-atom minimum distances to canonical resistance residues
        def min_res_d(res_id):
            ra = [a[5] for a in prot_alk if a[2] == res_id]
            if not ra:
                return None
            return round(min(dist(p0, l[2]) for p0 in ra for l in lig), 2)

        d_c1156 = min_res_d(1156)
        d_i1171 = min_res_d(1171)
        d_l1196 = min_res_d(1196)
        d_l1198 = min_res_d(1198)
        d_g1202 = min_res_d(1202)
        d_g1269 = min_res_d(1269)
        d_r1382 = min_res_d(1382)

        # Kabsch superposition onto 9GBE (G1202R/L1196M) and 5AA8 (L1198F)
        ca = {sq: np.array(xyz) for _, _, sq, an, _, xyz in prot_alk if an == "CA"}
        sh9 = sorted(set(ca) & set(ca_9gbe))
        R9, cp9, cq9, rmsd9 = kabsch_align(np.array([ca[s] for s in sh9]), np.array([ca_9gbe[s] for s in sh9]))
        lig_9 = [(an, (np.array(xyz) - cp9) @ R9.T + cq9) for an, _, xyz in lig]
        d_sup_r1202 = round(min(float(np.linalg.norm(lx - rx)) for _, lx in lig_9 for _, rx in r1202_atoms), 2)
        d_sup_m1196 = round(min(float(np.linalg.norm(lx - mx)) for _, lx in lig_9 for _, mx in m1196_atoms), 2)

        sh5 = sorted(set(ca) & set(ca_5aa8))
        R5, cp5, cq5, _ = kabsch_align(np.array([ca[s] for s in sh5]), np.array([ca_5aa8[s] for s in sh5]))
        lig_5 = [(an, (np.array(xyz) - cp5) @ R5.T + cq5) for an, _, xyz in lig]
        d_sup_f1198 = round(min(float(np.linalg.norm(lx - fx)) for _, lx in lig_5 for _, fx in f1198_atoms), 2)

        # 160-point Shrake-Rupley SASA for ligand (against full modeled complex)
        pool_full = [(a[5], VDW.get(a[4], 1.70) + PROBE) for a in prot_full] + [
            (l[2], VDW.get(l[1], 1.70) + PROBE) for l in lig
        ]
        n_pf = len(prot_full)
        lig_sasas = {}
        for idx, (an, el, xyz) in enumerate(lig):
            lig_sasas[an] = sasa_atom(xyz, el, pool_full, skip=n_pf + idx)
        tot_lig_sasa = sum(lig_sasas.values())

        # If exit_nm not in lig_sasas (e.g., 9XZG C21), default to max-SASA atom
        if exit_nm not in lig_sasas:
            exit_nm = max(lig_sasas.items(), key=lambda kv: kv[1])[0]
        exit_sasa = lig_sasas[exit_nm]
        exit_pct = 100.0 * exit_sasa / tot_lig_sasa if tot_lig_sasa else 0.0
        exit_xyz = next(l[2] for l in lig if l[0] == exit_nm)

        if sclass != "Allosteric_Glue":
            c2, c4, c6 = outward_clearance(prot_alk, lig, exit_nm)
        else:
            c2, c4, c6 = ("N/A", "N/A", "N/A")

        # Exposed ALK surface lysines (SC SASA >= 40 A^2 within 30 A of exit_xyz; excluding catalytic buried Lys1150 only if SASA < 40)
        pool_alk = [(a[5], VDW.get(a[4], 1.70) + PROBE) for a in prot_alk] + [
            (l[2], VDW.get(l[1], 1.70) + PROBE) for l in lig
        ]
        lys_atoms = defaultdict(list)
        for idx, (ch, rn, sq, an, el, xyz) in enumerate(prot_alk):
            if rn == "LYS":
                lys_atoms[sq].append((idx, an, el, xyz))

        n_lys_30_ge40 = 0
        nearest_lys = ""
        nearest_lys_d = 999.0
        for sq, atoms in sorted(lys_atoms.items()):
            nz = [xyz for _, an, _, xyz in atoms if an == "NZ"]
            if not nz:
                continue
            d_nz = dist(exit_xyz, nz[0])
            sc_sasa = sum(
                sasa_atom(xyz, el, pool_alk, skip=idx)
                for idx, an, el, xyz in atoms
                if an not in ("N", "CA", "C", "O")
            )
            if d_nz <= 30.0 and sc_sasa >= 40.0:
                n_lys_30_ge40 += 1
                if d_nz < nearest_lys_d:
                    nearest_lys_d = d_nz
                    nearest_lys = f"K{sq} ({d_nz:.2f} A, {sc_sasa:.1f} A^2)"
                lysine_rows.append({
                    "pdb_id": pid,
                    "site_class": sclass,
                    "ligand_ccd": ccd,
                    "exit_atom": exit_nm,
                    "lysine_res": f"K{sq}",
                    "res_num": sq,
                    "dist_exit_to_NZ_A": round(d_nz, 2),
                    "sc_sasa_A2": round(sc_sasa, 1),
                    "is_catalytic_K1150": sq == 1150,
                })

        summary_rows.append({
            "pdb_id": pid,
            "resolution_A": res_a,
            "method": method,
            "release_date": rel_dt,
            "pmid": pmid,
            "site_class": sclass,
            "complex": desc,
            "ligand_ccd": ccd,
            "alk_chain": ach,
            "residue_span": f"{min(res_nums)}-{max(res_nums)}",
            "n_lig_heavy_atoms": len(lig),
            "d_C1156_or_Y1156_A": d_c1156 if d_c1156 is not None else "",
            "d_I1171_A": d_i1171 if d_i1171 is not None else "",
            "d_L1196_or_M1196_A": d_l1196 if d_l1196 is not None else "",
            "d_L1198_or_F1198_A": d_l1198 if d_l1198 is not None else "",
            "d_G1202_or_R1202_A": d_g1202 if d_g1202 is not None else "",
            "d_G1269_A": d_g1269 if d_g1269 is not None else "",
            "d_R1382_degron_A": d_r1382 if d_r1382 is not None else "",
            "d_9GBE_Arg1202_clash_A": d_sup_r1202,
            "d_9GBE_Met1196_clash_A": d_sup_m1196,
            "d_5AA8_Phe1198_clash_A": d_sup_f1198,
            "ca_rmsd_to_9GBE_A": round(rmsd9, 2),
            "exit_atom": exit_nm,
            "exit_moiety": exit_desc,
            "exit_sasa_A2": round(exit_sasa, 1),
            "total_lig_sasa_A2": round(tot_lig_sasa, 1),
            "exit_sasa_pct": round(exit_pct, 1),
            "outward_clear_2A": c2,
            "outward_clear_4A": c4,
            "outward_clear_6A": c6,
            "n_exposed_lys_le30A_ge40A2": n_lys_30_ge40,
            "nearest_exposed_lys": nearest_lys,
        })

        print(
            f"  {pid} ({ccd:5s}, {res_a:.2f}A) | R1202={d_sup_r1202:5.2f}A M1196={d_sup_m1196:5.2f}A F1198={d_sup_f1198:5.2f}A | "
            f"exit={exit_nm:4s} ({exit_sasa:4.1f}A2/{exit_pct:4.1f}%, +2/+4/+6={c2}/{c4}/{c6}) | Lys={n_lys_30_ge40:2d} [{nearest_lys}]"
        )

    sasa_csv = BASE_DIR / "alk_pdb_sasa_summary.csv"
    with open(sasa_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    lys_csv = BASE_DIR / "alk_pdb_lysines.csv"
    with open(lys_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(lysine_rows[0].keys()))
        w.writeheader()
        w.writerows(lysine_rows)

    print(f"\nSaved {sasa_csv} ({len(summary_rows)} structures) and {lys_csv} ({len(lysine_rows)} exposed lysine rows)")


if __name__ == "__main__":
    main()
