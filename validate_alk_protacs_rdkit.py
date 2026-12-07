"""RDKit physicochemical validation, self-contained official-RCSB-CCD regioisomer/chiral/stability verification, and 300-DPI 2D structure rendering for ALK references and 6 PROTACs."""

import csv
import math
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Draw, rdCoordGen, rdDepictor, rdMolDescriptors

import pdb_alk_structure_sasa as sasa_mod

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Official RCSB CCD canonical isomeric SMILES verified live from data.rcsb.org/rest/v1/core/chemcomp/<CCD>:
#   - 9GBE (A1IJ8): NVL-655 / neladalkib — (R) 4th-gen macrocycle active on G1202R/L1196M (1.58 A; PMID 39269178)
#   - 9XZG (A1CRM): TRI-611 — (S) brain-penetrant allosteric C-lobe CRBN molecular glue degrader (2.70 A; PMID 42717093)
#   - 4CLI/4CLJ/5A9U/5AA8 (5P8): Lorlatinib / PF-06463922 — (10R) 3rd-gen macrocycle (2.05/1.66 A; PMID 24819116)
#   - 3AOX (EMH): Alectinib / CH5424802 — 2nd-gen TKI (1.75 A; PMID 21575866)
#   - 6MX8 (6GY): Brigatinib / AP26113 — 2nd-gen TKI (1.96 A; PMID 27144831)
#   - 4MKC (4MK): Ceritinib / LDK378 — 2nd-gen TKI (2.01 A; PMID 24675041)
#   - 2XP2/2YFX (VGH): Crizotinib / PF-02341066 — (R) 1st-gen TKI (1.90 A; PMID 21812414)
NVL655_SMI = "CCn1c-2c(c(n1)Cl)Cc3cn(nc3-c4ccc(cc4[C@H](Oc5cc2cnc5N)C)F)C"
TRI611_SMI = "c1ccc(cc1)c2nc(on2)Cc3ccc4c(c3)N(C(=O)O4)[C@H]5CCC(=O)NC5=O"
LORLA_SMI  = "C[C@@H]1c2cc(ccc2C(=O)N(Cc3c(c(n(n3)C)C#N)-c4cc(c(nc4)N)O1)C)F"
ALEC_SMI   = "CCc1cc2c(cc1N3CCC(CC3)N4CCOCC4)C(c5c(c6ccc(cc6[nH]5)C#N)C2=O)(C)C"
BRIG_SMI   = "CN1CCN(CC1)C2CCN(CC2)c3ccc(c(c3)OC)Nc4ncc(c(n4)Nc5ccccc5P(=O)(C)C)Cl"
CERI_SMI   = "Cc1cc(c(cc1C2CCNCC2)OC(C)C)Nc3ncc(c(n3)Nc4ccccc4S(=O)(=O)C(C)C)Cl"
CRIZ_SMI   = "C[C@H](c1c(ccc(c1Cl)F)Cl)Oc2cc(cnc2N)c3cnn(c3)C4CCNCC4"

# Standard E3 ligase recruiter building blocks (BasN = 0 via amide-capped lenalidomide C5-piperazine / VHL VH032 amide):
#  - CRBN lenalidomide C5-piperazine (intentionally racemic glutarimide stereocenter reflecting rapid in vivo epimerization)
#  - VHL VH032 hydroxyproline amide (fully specified (S, R, S) stereocenters)
CRBN_PIP  = "N6CCN(c7ccc8c(c7)CN(C7CCC(=O)NC7=O)C8=O)CC6"
VHL_AMIDE = "C(=O)N[C@@H](C(C)(C)C)C(=O)N6C[C@H](O)C[C@H]6C(=O)NCc6ccc(-c7scnc7C)cc6"

# Anchored strictly onto 160-point Shrake-Rupley SASA & outward-clearance-verified crystal exit atoms (all-carbon linkers -> 0 hemiaminal ethers!):
#  - Series 1 (4th-Gen NVL-655 9GBE Compound-Mutant G1202R/L1196M Active; C32 replacing solvent-facing CL33 [28.9% SASA; +2/+4/+6A = 4.12/3.88/4.16 A]; BasN=0):
PROTAC_1_SMI = f"CCn1c-2c(c(n1)CC(=O){CRBN_PIP})Cc3cn(nc3-c4ccc(cc4[C@H](Oc5cc2cnc5N)C)F)C"
PROTAC_2_SMI = f"CCn1c-2c(c(n1)C{VHL_AMIDE})Cc3cn(nc3-c4ccc(cc4[C@H](Oc5cc2cnc5N)C)F)C"

#  - Series 2 (3rd-Gen Lorlatinib 4CLI/4CLJ Macrocyclic Controls; pyrazole N-methyl C25 [34.5% WT / 34.9% L1196M SASA; +2/+4/+6A = 5.00/6.23/6.43 A]; BasN=0):
#      All-carbon -CH2CH2C(=O)- spacer avoids hemiaminal ether N-CH2-O liability; clashes on G1202R (2.68 A) & L1198F (2.92 A)
PROTAC_3_SMI = f"C[C@@H]1c2cc(ccc2C(=O)N(Cc3c(c(n(n3)CCC(=O){CRBN_PIP})C#N)-c4cc(c(nc4)N)O1)C)F"
PROTAC_4_SMI = f"C[C@@H]1c2cc(ccc2C(=O)N(Cc3c(c(n(n3)CCC{VHL_AMIDE})C#N)-c4cc(c(nc4)N)O1)C)F"

#  - Series 3 (2nd-Gen Brigatinib 6MX8 Solvent-Front Tail Controls; piperazine N-methyl C28 [24.4% SASA, 64.9 A^2; +2/+4/+6A = 6.25/7.88/9.46 A]; BasN=2):
#      Parallels published SIAIS117 exit vector with all-carbon spacer; contrasts lipophilic BasN=2 hERG risk vs BasN=0 macrocycles
PROTAC_5_SMI = f"O=C(CCCN1CCN(CC1)C2CCN(CC2)c3ccc(c(c3)OC)Nc4ncc(c(n4)Nc5ccccc5P(=O)(C)C)Cl){CRBN_PIP}"
PROTAC_6_SMI = f"C(CCN1CCN(CC1)C2CCN(CC2)c3ccc(c(c3)OC)Nc4ncc(c(n4)Nc5ccccc5P(=O)(C)C)Cl){VHL_AMIDE}"

# Atom-mapped official RCSB CCD warhead SMILES for 100% offline/self-contained regioisomer-strict exit verification (works without .cache/pdb/):
#   - For 9GBE A1IJ8, CL33 is replaced at aromatic C32 (marked :1) — verifying exact C32 substitution and 0 other attachments
#   - For 4CLI 5P8, C25 pyrazole N-methyl is marked :1
#   - For 6MX8 6GY, C28 terminal piperazine N-methyl is marked :1
SELF_CONTAINED_CCD_EXIT_QUERIES = {
    ("9GBE", "A1IJ8", "CL33"): ("C32", "CCn1c-2c([cH:1](n1))Cc3cn(nc3-c4ccc(cc4[C@H](Oc5cc2cnc5N)C)F)C"),
    ("4CLI", "5P8",   "C25"):  ("C25", "C[C@@H]1c2cc(ccc2C(=O)N(Cc3c(c(n(n3)[CH3:1])C#N)-c4cc(c(nc4)N)O1)C)F"),
    ("6MX8", "6GY",   "C28"):  ("C28", "[CH3:1]N1CCN(CC1)C2CCN(CC2)c3ccc(c(c3)OC)Nc4ncc(c(n4)Nc5ccccc5P(=O)(C)C)Cl"),
}

# Tuple: (name, smiles, series, warhead, e3_ligase, ref_pdb, ref_ccd, sasa_exit_atom, drop_leaving_atom, expected_chiral_tags, show_panel_a, design_note)
CANDIDATES = [
    ("NVL-655 / Neladalkib (9GBE)", NVL655_SMI, "Ref Clinical (Ph1/2 4th-Gen)", "NVL-655 (A1IJ8)", "None",
     "9GBE", "A1IJ8", None, None, ["R"], True,
     "4th-gen (R) macrocycle (1.58 A; PMID 39269178); clears G1202R (3.53 A), L1196M (3.74 A) & L1198F (3.51 A); BasN=0"),
    ("TRI-611 Glue (9XZG, 2026)", TRI611_SMI, "Ref 2026 Molecular Glue", "TRI-611 (A1CRM)", "CRBN (Allosteric Glue)",
     "9XZG", "A1CRM", None, None, ["S"], True,
     "Oct 2026 Nature (S) brain-penetrant allosteric CRBN glue (2.70 A; PMID 42717093); binds C-lobe Arg1382-Pro1390 (>29 A from G1202R)"),
    ("Lorlatinib (Ref, 4CLI)", LORLA_SMI, "Ref Clinical (FDA 3rd-Gen)", "Lorlatinib (5P8)", "None",
     "4CLI", "5P8", None, None, ["R"], True,
     "FDA (10R) 3rd-gen macrocycle; CNS-penetrant (TPSA 110.1 A^2, BasN=0); clashes on G1202R/L1196M (2.68 A) & L1198F (2.92 A)"),
    ("Alectinib (Ref, 3AOX)", ALEC_SMI, "Ref Clinical (FDA 2nd-Gen)", "Alectinib (EMH)", "None",
     "3AOX", "EMH", None, None, [], True,
     "FDA 2nd-gen frontline NSCLC TKI (1.75 A); triple clash on G1202R (1.56 A) / L1196M (1.05 A) / L1198F (2.06 A); BasN=1"),
    ("Brigatinib (Ref, 6MX8)", BRIG_SMI, "Ref Clinical (FDA 2nd-Gen)", "Brigatinib (6GY)", "None",
     "6MX8", "6GY", None, None, [], False,
     "FDA 2nd-gen TKI (1.96 A); clashes on G1202R (1.73 A) / L1196M (2.11 A); BasN=2; C28 exit basis for SIAIS117"),
    ("Ceritinib (Ref, 4MKC)", CERI_SMI, "Ref Clinical (FDA 2nd-Gen)", "Ceritinib (4MK)", "None",
     "4MKC", "4MK", None, None, [], False,
     "FDA 2nd-gen TKI (2.01 A); lipophilic (cLogP 6.36, BasN=1); piperidine N11/C12 exit basis for MS4077/MS4078/TL13-12/TD-004"),
    ("Crizotinib (Ref, 2XP2)", CRIZ_SMI, "Ref Clinical (FDA 1st-Gen)", "Crizotinib (VGH)", "None",
     "2XP2", "VGH", None, None, ["R"], False,
     "FDA (R) 1st-gen ALK/ROS1/MET TKI (1.90 A); severe G1202R clash (0.85 A), clears L1198F (4.03 A); BasN=1"),
    ("ALK-PROTAC-1 (NVL-CRBN)", PROTAC_1_SMI,
     "Series 1 (4th-Gen NVL-655)", "NVL-655 (9GBE C32)", "CRBN (Lenalidomide C5)",
     "9GBE", "A1IJ8", "CL33", "CL33", ["?", "R"], False,
     "Priority G1202R/L1196M-active (R) compact CRBN degrader at C32 (replacing CL33, 28.9% SASA, +6A=4.16 A); MW 786.9, BasN=0, Hemi=0"),
    ("ALK-PROTAC-2 (NVL-VHL)", PROTAC_2_SMI,
     "Series 1 (4th-Gen NVL-655)", "NVL-655 (9GBE C32)", "VHL (VH032)",
     "9GBE", "A1IJ8", "CL33", "CL33", ["S", "R", "S", "R"], False,
     "Non-IMiD CRBN-orthogonal G1202R/L1196M-active (R) VHL degrader at C32; peripherally restricted CNS-sparing (TPSA 195.4, HBD=4, BasN=0)"),
    ("ALK-PROTAC-3 (Lorla-CRBN)", PROTAC_3_SMI,
     "Series 2 (3rd-Gen Lorlatinib)", "Lorlatinib (4CLI C25)", "CRBN (Lenalidomide C5)",
     "4CLI", "5P8", "C25", None, ["R", "?"], False,
     "3rd-gen (10R) CRBN control at C25 (34.5% SASA, +6A=6.43 A); all-carbon linker (Hemi=0), BasN=0; G1202R-clashing (2.68 A)"),
    ("ALK-PROTAC-4 (Lorla-VHL)", PROTAC_4_SMI,
     "Series 2 (3rd-Gen Lorlatinib)", "Lorlatinib (4CLI C25)", "VHL (VH032)",
     "4CLI", "5P8", "C25", None, ["R", "S", "R", "S"], False,
     "3rd-gen (10R) non-IMiD VHL control at C25 (34.5% SASA); high-TPSA peripheral (221.7 A^2, BasN=0, Hemi=0); G1202R-clashing"),
    ("ALK-PROTAC-5 (Brig-CRBN)", PROTAC_5_SMI,
     "Series 3 (2nd-Gen Brigatinib)", "Brigatinib (6MX8 C28)", "CRBN (Lenalidomide C5)",
     "6MX8", "6GY", "C28", None, ["?"], False,
     "2nd-gen CRBN tail benchmark at C28 (24.4% SASA, 64.9 A^2, +6A=9.46 A); parallels SIAIS117; high MW 966.5 & BasN=2 hERG risk"),
    ("ALK-PROTAC-6 (Brig-VHL)", PROTAC_6_SMI,
     "Series 3 (2nd-Gen Brigatinib)", "Brigatinib (6MX8 C28)", "VHL (VH032)",
     "6MX8", "6GY", "C28", None, ["S", "R", "S"], False,
     "2nd-gen non-IMiD VHL tail benchmark at C28; lipophilic high-MW bRo5 outlier (MW 1068.7, cLogP 7.48, BasN=2, Hemi=0)"),
]

# Rule-based aliphatic basic-amine filter (sp3 N excluding amides, sulfonamides, aryl-bound N, imides, ureas)
BASIC_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*);!$(N#*)]")
# Chemical instability filter: hemiaminal ethers (N-CH2-O / N-CH-O) — MUST be 0 for every compound
HEMIAMINAL_SMARTS = Chem.MolFromSmarts("[#7]-[#6;H2,H1]-[#8]")


def cns_mpo_proxy(mw: float, clogp: float, tpsa: float, hbd: int, basn: int) -> tuple[float, str]:
    """Desirability-style CNS penetration proxy (0-5 scale) classifying brain-penetrant vs peripherally restricted archetypes."""
    s_mw = 1.0 if mw <= 360 else (0.0 if mw >= 500 else (500 - mw) / 140.0)
    s_lp = 1.0 if clogp <= 3.0 else (0.0 if clogp >= 5.0 else (5.0 - clogp) / 2.0)
    s_tpsa = 1.0 if 40 <= tpsa <= 90 else (0.0 if tpsa >= 120 or tpsa <= 20 else ((120 - tpsa) / 30.0 if tpsa > 90 else (tpsa - 20) / 20.0))
    s_hbd = 1.0 if hbd <= 0 else (0.0 if hbd >= 4 else (4 - hbd) / 4.0)
    s_bn = 1.0 if basn == 0 else (0.5 if basn == 1 else 0.0)
    score = round(s_mw + s_lp + s_tpsa + s_hbd + s_bn, 2)
    if mw <= 500 and tpsa <= 125 and hbd <= 2:
        tier = "Brain-Penetrant Small Molecule / Glue"
    elif tpsa >= 185 or hbd >= 4:
        tier = "Peripherally Restricted (CNS-Sparing bRo5)"
    else:
        tier = "Low-CNS / Marginal-BBB bRo5 Degrader"
    return score, tier


def physchem_tier(mw: float, clogp: float, tpsa: float, basn: int, series: str, e3_ligase: str) -> str:
    if "Molecular Glue" in series:
        return "Ro5 Brain-Penetrant CRBN Glue (BasN=0)"
    if "Ref Clinical" in series:
        if basn == 0 and mw <= 500:
            return "Ro5 CNS-Penetrant Macrocycle (BasN=0)"
        if clogp >= 5.0 or mw > 500:
            return "Lipophilic Ro5-Borderline TKI (BasN>=1)"
        return "Ro5 Clinical TKI (BasN=1)"
    if "NVL-655" in series:
        if "CRBN" in e3_ligase and mw <= 800 and clogp <= 4.5 and basn == 0:
            return "Priority Compact bRo5 CRBN (G1202R+, BasN=0)"
        return "Non-IMiD CNS-Sparing VHL (G1202R+, BasN=0)"
    if "Lorlatinib" in series:
        if "CRBN" in e3_ligase:
            return "Compact bRo5 3rd-Gen CRBN Control (BasN=0)"
        return "CNS-Sparing 3rd-Gen VHL Control (BasN=0)"
    return "High-MW Lipophilic 2nd-Gen Tail Control (BasN=2)"


def load_tracked_sasa_exits() -> dict[tuple[str, str], str]:
    sasa_csv = BASE_DIR / "alk_pdb_sasa_summary.csv"
    out = {}
    if sasa_csv.exists():
        with open(sasa_csv, encoding="utf-8") as f:
            for r in csv.DictReader(f):
                if r.get("ligand_ccd") and r.get("exit_atom"):
                    out[(r["pdb_id"], r["ligand_ccd"])] = r["exit_atom"]
    return out


def _to_single_bond_graph(mol):
    m = Chem.RWMol(mol)
    for b in m.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
    for a in m.GetAtoms():
        a.SetIsAromatic(False)
    return m.GetMol()


def cif_ligand_graph(pid: str, ccd: str, drop_atom: str | None = None):
    """Build heavy-atom connectivity graph from local .cache/pdb/<pid>.cif when present."""
    cif_p = BASE_DIR / ".cache" / "pdb" / f"{pid}.cif"
    if not cif_p.exists():
        return None
    ach, ex, lch = ("C", ["B"], "B") if pid == "9XZG" else ("A", [], "A")
    _, lig = sasa_mod.parse_cif_complex(cif_p, ccd, ach, ex, lch)
    if drop_atom:
        lig = [x for x in lig if x[0] != drop_atom]
    rw = Chem.RWMol()
    for anm, el, _ in lig:
        atom = Chem.Atom(el.capitalize())
        atom.SetProp("ccd_name", anm)
        rw.AddAtom(atom)
    for i in range(len(lig)):
        for j in range(i + 1, len(lig)):
            d = sasa_mod.dist(lig[i][2], lig[j][2])
            if lig[i][1] in ("CL", "S", "P") or lig[j][1] in ("CL", "S", "P"):
                max_b = 1.95
            else:
                max_b = 1.72
            if d < max_b:
                rw.AddBond(i, j, Chem.BondType.SINGLE)
    return rw.GetMol()


def verify_self_contained_exit(mol, pid: str, ccd: str, sasa_exit: str) -> str:
    """Self-contained regioisomer-strict exit verification using official RCSB CCD atom-mapped SMILES (works offline without .cache/pdb/)."""
    attach_atom_name, mapped_smi = SELF_CONTAINED_CCD_EXIT_QUERIES[(pid, ccd, sasa_exit)]
    rw_q = Chem.RWMol(Chem.MolFromSmiles(mapped_smi))
    exit_q_idx = None
    for a in rw_q.GetAtoms():
        if a.GetAtomMapNum() == 1:
            exit_q_idx = a.GetIdx()
            a.SetAtomMapNum(0)
            a.SetNoImplicit(False)
            a.SetNumExplicitHs(0)
            a.SetNumRadicalElectrons(0)
    assert exit_q_idx is not None, f"Missing atom-map :1 in CCD query for {pid}/{ccd}"
    wq = rw_q.GetMol()
    wq.UpdatePropertyCache(strict=False)
    Chem.SanitizeMol(wq)
    matches = mol.GetSubstructMatches(wq)
    assert matches, f"Warhead {pid}/{ccd} not embedded in PROTAC (offline CCD check)"
    valid = False
    best_ext = None
    for match in matches:
        mset = set(match)
        ext_q = set()
        for q_i, p_i in enumerate(match):
            for nb in mol.GetAtomWithIdx(p_i).GetNeighbors():
                if nb.GetIdx() not in mset:
                    ext_q.add(q_i)
        if best_ext is None or len(ext_q) < len(best_ext):
            best_ext = ext_q
        if ext_q == {exit_q_idx}:
            valid = True
            break
    assert valid, (
        f"Regioisomer/exit-atom mismatch for {pid}/{ccd} (offline CCD check): "
        f"attaches at warhead indices {best_ext}, expected {{{exit_q_idx}}} ({attach_atom_name})"
    )
    return attach_atom_name


def verify_cif_exit(mol, pid: str, ccd: str, expected_attach_atom: str, drop_atom: str | None) -> bool:
    """When local .cache/pdb/<pid>.cif is present, ALSO verify exact 3D mmCIF heavy-atom graph attachment."""
    ref_g = cif_ligand_graph(pid, ccd, drop_atom=drop_atom)
    if ref_g is None:
        return False
    pmol_single = _to_single_bond_graph(mol)
    matches = pmol_single.GetSubstructMatches(ref_g)
    assert matches, f"3D CIF graph for {pid}/{ccd} (drop={drop_atom}) not embedded in PROTAC"
    ok = False
    best = None
    for match in matches:
        mset = set(match)
        att = set()
        for ref_i, p_i in enumerate(match):
            ccd_nm = ref_g.GetAtomWithIdx(ref_i).GetProp("ccd_name")
            for nb in pmol_single.GetAtomWithIdx(p_i).GetNeighbors():
                if nb.GetIdx() not in mset:
                    att.add(ccd_nm)
        if best is None or len(att) < len(best):
            best = att
        if att == {expected_attach_atom}:
            ok = True
            break
    assert ok, f"3D CIF exit mismatch for {pid}/{ccd}: attached at {best}, expected {{{expected_attach_atom}}}"
    return True


def verify_ref_cif_isomorphism(mol, pid: str, ccd: str) -> bool:
    ref_g = cif_ligand_graph(pid, ccd)
    if ref_g is None:
        return False
    ms = _to_single_bond_graph(mol)
    assert ms.GetNumHeavyAtoms() == ref_g.GetNumHeavyAtoms(), f"{pid}/{ccd} heavy atom mismatch"
    assert ms.GetSubstructMatches(ref_g), f"{pid}/{ccd} heavy-atom graph isomorphism failed"
    return True


def align_2d_horizontal(mol) -> None:
    conf = mol.GetConformer()
    n = mol.GetNumAtoms()
    if n < 3:
        return
    xs = [conf.GetAtomPosition(i).x for i in range(n)]
    ys = [conf.GetAtomPosition(i).y for i in range(n)]
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    theta = 0.5 * math.atan2(2.0 * sxy, sxx - syy)
    ct, st = math.cos(-theta), math.sin(-theta)
    for i in range(n):
        dx, dy = xs[i] - mx, ys[i] - my
        conf.SetAtomPosition(i, (dx * ct - dy * st, dx * st + dy * ct, 0.0))


def load_font(size: int, bold: bool = False):
    cands = (
        [
            "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
            "/Library/Fonts/Arial Bold.ttf",
            "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        ]
        if bold
        else [
            "/System/Library/Fonts/Supplemental/Arial.ttf",
            "/Library/Fonts/Arial.ttf",
            "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        ]
    )
    for fp in cands:
        if Path(fp).exists():
            try:
                return ImageFont.truetype(fp, size)
            except Exception:
                pass
    return ImageFont.load_default()


def render_mol_card(mol, line1: str, line2: str, width: int, height: int, horizontal_align: bool = False) -> Image.Image:
    footer_h = 74
    mol_h = height - footer_h
    m2 = Chem.Mol(mol)
    try:
        rdCoordGen.AddCoords(m2)
    except Exception:
        rdDepictor.Compute2DCoords(m2)
    if horizontal_align:
        align_2d_horizontal(m2)
    d2d = Draw.MolDraw2DCairo(width, mol_h)
    opts = d2d.drawOptions()
    opts.bondLineWidth = 2.1
    opts.minFontSize = 15
    opts.maxFontSize = 24
    opts.padding = 0.08
    opts.addStereoAnnotation = True
    d2d.DrawMolecule(m2)
    d2d.FinishDrawing()
    from io import BytesIO
    mol_img = Image.open(BytesIO(d2d.GetDrawingText())).convert("RGB")

    card = Image.new("RGB", (width, height), (255, 255, 255))
    card.paste(mol_img, (0, 0))
    draw = ImageDraw.Draw(card)
    draw.rectangle([1, 1, width - 2, height - 2], outline=(203, 213, 225), width=2)
    draw.line([12, mol_h, width - 12, mol_h], fill=(226, 232, 240), width=2)
    f_bold = load_font(23, bold=True)
    f_reg = load_font(19, bold=False)
    w1 = draw.textbbox((0, 0), line1, font=f_bold)[2]
    w2 = draw.textbbox((0, 0), line2, font=f_reg)[2]
    draw.text(((width - w1) // 2, mol_h + 10), line1, fill=(15, 23, 42), font=f_bold)
    draw.text(((width - w2) // 2, mol_h + 42), line2, fill=(71, 85, 105), font=f_reg)
    return card


def main():
    tracked_exits = load_tracked_sasa_exits()
    rows = []
    panel_a_cards = []
    panel_b_cards = []

    for name, smi, series, warhead, e3, pid, ccd, sasa_exit, drop_at, exp_chiral, show_a, note in CANDIDATES:
        mol = Chem.MolFromSmiles(smi)
        assert mol is not None, f"Invalid SMILES for {name}"
        canon_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)

        # Verify chemical stability (0 hemiaminal ethers)
        hemi_n = len(mol.GetSubstructMatches(HEMIAMINAL_SMARTS))
        assert hemi_n == 0, f"Unstable hemiaminal ether detected in {name}: {hemi_n}"

        # Verify chiral centers
        chiral = [x[1] for x in Chem.FindMolChiralCenters(mol, includeUnassigned=True)]
        assert chiral == exp_chiral, f"Chirality mismatch for {name}: got {chiral}, expected {exp_chiral}"

        # Verify CCD graph & regioisomer-strict exit attachment
        verified_attach = "Ref_CCD"
        cif_verified = False
        if sasa_exit is not None:
            if (pid, ccd) in tracked_exits:
                assert tracked_exits[(pid, ccd)] == sasa_exit, f"SASA CSV exit mismatch for {pid}/{ccd}"
            verified_attach = verify_self_contained_exit(mol, pid, ccd, sasa_exit)
            cif_verified = verify_cif_exit(mol, pid, ccd, verified_attach, drop_at)
        else:
            cif_verified = verify_ref_cif_isomorphism(mol, pid, ccd)

        mw = round(Descriptors.MolWt(mol), 1)
        clogp = round(Crippen.MolLogP(mol), 2)
        tpsa = round(rdMolDescriptors.CalcTPSA(mol), 1)
        hbd = int(rdMolDescriptors.CalcNumHBD(mol))
        hba = int(rdMolDescriptors.CalcNumHBA(mol))
        rot = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
        basn = len(mol.GetSubstructMatches(BASIC_AMINE_SMARTS))
        cns_score, cns_tier = cns_mpo_proxy(mw, clogp, tpsa, hbd, basn)
        ptier = physchem_tier(mw, clogp, tpsa, basn, series, e3)

        rows.append({
            "name": name,
            "series": series,
            "warhead": warhead,
            "e3_ligase": e3,
            "ref_pdb": pid,
            "ref_ccd": ccd,
            "verified_exit_atom": verified_attach,
            "cif_graph_verified": cif_verified,
            "chiral_tags": ",".join(chiral) if chiral else "Achiral",
            "hemiaminal_ethers": hemi_n,
            "smiles": canon_smi,
            "mw": mw,
            "clogp": clogp,
            "tpsa": tpsa,
            "hbd": hbd,
            "hba": hba,
            "rotatable_bonds": rot,
            "basic_amines": basn,
            "cns_mpo_proxy": cns_score,
            "cns_permeability_tier": cns_tier,
            "physchem_tier": ptier,
            "design_note": note,
        })

        print(
            f"  OK {name:28s} | exit={verified_attach:7s} cif={str(cif_verified):5s} | "
            f"MW={mw:6.1f} cLogP={clogp:5.2f} TPSA={tpsa:5.1f} HBD={hbd} BasN={basn} Hemi={hemi_n} | "
            f"CNS={cns_score:4.2f} | {ptier}"
        )

        if show_a:
            l2 = f"MW {mw:.1f} | cLogP {clogp:.2f} | TPSA {tpsa:.1f} | BasN={basn}"
            panel_a_cards.append(render_mol_card(mol, name, l2, width=700, height=440, horizontal_align=False))
        elif sasa_exit is not None:
            l2 = f"MW {mw:.1f} | cLogP {clogp:.2f} | TPSA {tpsa:.1f} | HBD={hbd} | BasN={basn} | {verified_attach}"
            card = render_mol_card(mol, name, l2, width=1420, height=440, horizontal_align=True)
            if "NVL-655" in series:
                dr = ImageDraw.Draw(card)
                dr.rectangle([2, 2, card.width - 3, card.height - 3], outline=(29, 78, 216), width=5)
            panel_b_cards.append(card)

    out_csv = BASE_DIR / "alk_protac_candidates.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nSaved {out_csv} ({len(rows)} RDKit-verified compounds; 0 hemiaminal ethers; 100% regioisomer-verified)")

    # Assemble publication-grade 300-DPI Figure 4 (Panel A: 4 top refs; Panel B: 6 PROTACs in 3x2 grid)
    pad = 24
    hdr_h = 56
    canvas_w = 4 * 700 + 5 * pad
    # Panel B cards are 1420 wide -> 2 * 1420 + 3 * pad = 2912 vs 4 * 700 + 5 * 24 = 2920 (virtually identical!)
    canvas_w = max(4 * 700 + 5 * pad, 2 * 1420 + 3 * pad)
    canvas_h = hdr_h + 440 + pad + hdr_h + 3 * 440 + 4 * pad
    canvas = Image.new("RGB", (canvas_w, canvas_h), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    f_hdr = load_font(30, bold=True)

    draw.text((pad, 14), "A. 2024-2026 Fourth-Gen Macrocycle (NVL-655), Allosteric CRBN Glue (TRI-611) & Clinical ALK TKI References", fill=(15, 23, 42), font=f_hdr)
    x_start_a = (canvas_w - (4 * 700 + 3 * pad)) // 2
    for i, c in enumerate(panel_a_cards):
        canvas.paste(c, (x_start_a + i * (700 + pad), hdr_h))

    y_b_hdr = hdr_h + 440 + pad + 10
    draw.text((pad, y_b_hdr), "B. Self-Contained Official-CCD-Verified ALK PROTACs: Series 1 NVL-655 G1202R/L1196M (Blue) vs. Lorlatinib & Brigatinib Controls", fill=(15, 23, 42), font=f_hdr)
    y_b_top = y_b_hdr + hdr_h - 6
    x_start_b = (canvas_w - (2 * 1420 + pad)) // 2
    for idx, c in enumerate(panel_b_cards):
        r, col = divmod(idx, 2)
        canvas.paste(c, (x_start_b + col * (1420 + pad), y_b_top + r * (440 + pad)))

    fig4_path = FIG_DIR / "Figure4_ALK_PROTAC_2D_Structures.png"
    canvas.save(fig4_path, dpi=(300, 300))
    print(f"Saved {fig4_path} ({canvas.width}x{canvas.height} px @ 300 DPI)")


if __name__ == "__main__":
    main()
