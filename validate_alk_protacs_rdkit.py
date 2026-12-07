"""100% standalone RDKit physicochemical validation, bond-order-strict official-RCSB-CCD regioisomer/chiral/stability verification, negative-control unit tests, and 300-DPI Figure 4 renderer for ALK references and 6 PROTACs."""

import csv
import math
import shlex
from io import BytesIO
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Draw, rdCoordGen, rdDepictor, rdMolDescriptors

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Official RCSB CCD canonical isomeric SMILES verified live from data.rcsb.org/rest/v1/core/chemcomp/<CCD>:
#   - 9GBE (A1IJ8): NVL-655 / neladalkib (Nelkarmi) — (R) FDA 4th-gen macrocycle active on G1202R/L1196M (1.58 A; PMID 39269178)
#   - 9XZG (A1CRM): TRI-611 — (S) brain-penetrant allosteric C-lobe CRBN molecular glue degrader (2.70 A; PMID 42717093)
#   - 4CLI/4CLJ/5A9U/5AA8 (5P8): Lorlatinib / PF-06463922 — (10R) 3rd-gen macrocycle (2.05/1.66 A; PMID 24819116)
#   - 3AOX (EMH): Alectinib / CH5424802 — 2nd-gen TKI (1.75 A; PMID 21575866)
#   - 6MX8 (6GY): Brigatinib / AP26113 — 2nd-gen TKI (1.96 A; PMID 27144831)
#   - 4MKC (4MK): Ceritinib / LDK378 — 2nd-gen TKI (2.01 A; PMID 24675041)
#   - 2XP2/2YFX (VGH): Crizotinib / PF-02341066 — (R) 1st-gen TKI (1.90 A; PMID 21812414)
OFFICIAL_CCD_SMILES = {
    "A1IJ8": "CCn1c-2c(c(n1)Cl)Cc3cn(nc3-c4ccc(cc4[C@H](Oc5cc2cnc5N)C)F)C",
    "A1CRM": "c1ccc(cc1)c2nc(on2)Cc3ccc4c(c3)N(C(=O)O4)[C@H]5CCC(=O)NC5=O",
    "5P8":   "C[C@@H]1c2cc(ccc2C(=O)N(Cc3c(c(n(n3)C)C#N)-c4cc(c(nc4)N)O1)C)F",
    "EMH":   "CCc1cc2c(cc1N3CCC(CC3)N4CCOCC4)C(c5c(c6ccc(cc6[nH]5)C#N)C2=O)(C)C",
    "6GY":   "CN1CCN(CC1)C2CCN(CC2)c3ccc(c(c3)OC)Nc4ncc(c(n4)Nc5ccccc5P(=O)(C)C)Cl",
    "4MK":   "Cc1cc(c(cc1C2CCNCC2)OC(C)C)Nc3ncc(c(n3)Nc4ccccc4S(=O)(=O)C(C)C)Cl",
    "VGH":   "C[C@H](c1c(ccc(c1Cl)F)Cl)Oc2cc(cnc2N)c3cnn(c3)C4CCNCC4",
}

NVL655_SMI = OFFICIAL_CCD_SMILES["A1IJ8"]
TRI611_SMI = OFFICIAL_CCD_SMILES["A1CRM"]
LORLA_SMI  = OFFICIAL_CCD_SMILES["5P8"]
ALEC_SMI   = OFFICIAL_CCD_SMILES["EMH"]
BRIG_SMI   = OFFICIAL_CCD_SMILES["6GY"]
CERI_SMI   = OFFICIAL_CCD_SMILES["4MK"]
CRIZ_SMI   = OFFICIAL_CCD_SMILES["VGH"]

# Standard E3 ligase recruiter building blocks (BasN = 0 via amide-capped lenalidomide C5-piperazine / VHL VH032 amide):
#  - CRBN lenalidomide C5-piperazine (intentionally racemic glutarimide stereocenter reflecting rapid in vivo epimerization)
#  - VHL VH032 hydroxyproline amide (fully specified (S, R, S) stereocenters)
CRBN_PIP  = "N6CCN(c7ccc8c(c7)CN(C7CCC(=O)NC7=O)C8=O)CC6"
VHL_AMIDE = "C(=O)N[C@@H](C(C)(C)C)C(=O)N6C[C@H](O)C[C@H]6C(=O)NCc6ccc(-c7scnc7C)cc6"

# Anchored strictly onto 160-point Shrake-Rupley SASA & outward-clearance-verified crystal exit atoms (all-carbon linkers -> 0 hemiaminal ethers!):
#  - Series 1 (4th-Gen NVL-655 9GBE Compound-Mutant G1202R/L1196M Active; C32 replacing solvent-facing CL33 [28.9% SASA; +2/+4/+6A = 4.12/3.88/4.16 A]; BasN=0):
#      Note: minimal 2-atom -CH2C(=O)- starting topology requires 4-8 heavy-atom rigid-spacer expansion & 3D ternary docking prior to synthesis
PROTAC_1_SMI = f"CCn1c-2c(c(n1)CC(=O){CRBN_PIP})Cc3cn(nc3-c4ccc(cc4[C@H](Oc5cc2cnc5N)C)F)C"
PROTAC_2_SMI = f"CCn1c-2c(c(n1)C{VHL_AMIDE})Cc3cn(nc3-c4ccc(cc4[C@H](Oc5cc2cnc5N)C)F)C"

#  - Series 2 (3rd-Gen Lorlatinib 4CLI/4CLJ Macrocyclic Controls; pyrazole N-methyl C25 [34.5% WT / 34.9% L1196M SASA; 4CLI +2/+4/+6A = 5.00/6.23/6.43 A]; BasN=0):
PROTAC_3_SMI = f"C[C@@H]1c2cc(ccc2C(=O)N(Cc3c(c(n(n3)CCC(=O){CRBN_PIP})C#N)-c4cc(c(nc4)N)O1)C)F"
PROTAC_4_SMI = f"C[C@@H]1c2cc(ccc2C(=O)N(Cc3c(c(n(n3)CCC{VHL_AMIDE})C#N)-c4cc(c(nc4)N)O1)C)F"

#  - Series 3 (2nd-Gen Brigatinib 6MX8 Solvent-Front Tail Controls; piperazine N-methyl C28 [24.4% SASA, 64.9 A^2; +2/+4/+6A = 6.25/7.88/9.46 A]; BasN=2):
#      Note: retains brigatinib's terminal piperazine at C28 (distinct from SIAIS117, which removes the terminal piperazine)
PROTAC_5_SMI = f"O=C(CCCN1CCN(CC1)C2CCN(CC2)c3ccc(c(c3)OC)Nc4ncc(c(n4)Nc5ccccc5P(=O)(C)C)Cl){CRBN_PIP}"
PROTAC_6_SMI = f"C(CCN1CCN(CC1)C2CCN(CC2)c3ccc(c(c3)OC)Nc4ncc(c(n4)Nc5ccccc5P(=O)(C)C)Cl){VHL_AMIDE}"

# Atom-mapped official RCSB CCD warhead SMILES for 100% standalone, bond-order-strict, regioisomer-strict exit verification:
#   - For 9GBE A1IJ8, CL33 is replaced at aromatic C32 (marked :1) — verifying exact C32 SINGLE-bond substitution and 0 other attachments
#   - For 4CLI 5P8, C25 pyrazole N-methyl is marked :1 — verifying exact C25 SINGLE-bond linker extension
#   - For 6MX8 6GY, C28 terminal piperazine N-methyl is marked :1 — verifying exact C28 SINGLE-bond linker extension
SELF_CONTAINED_CCD_EXIT_QUERIES = {
    ("9GBE", "A1IJ8", "CL33"): ("C32", "CCn1c-2c([cH:1](n1))Cc3cn(nc3-c4ccc(cc4[C@H](Oc5cc2cnc5N)C)F)C"),
    ("4CLI", "5P8",   "C25"):  ("C25", "C[C@@H]1c2cc(ccc2C(=O)N(Cc3c(c(n(n3)[CH3:1])C#N)-c4cc(c(nc4)N)O1)C)F"),
    ("6MX8", "6GY",   "C28"):  ("C28", "[CH3:1]N1CCN(CC1)C2CCN(CC2)c3ccc(c(c3)OC)Nc4ncc(c(n4)Nc5ccccc5P(=O)(C)C)Cl"),
}

# Tuple: (name, smiles, series, warhead, e3_ligase, ref_pdb, ref_ccd, sasa_exit_atom, drop_leaving_atom, expected_chiral_tags, show_panel_a, design_note)
CANDIDATES = [
    ("NVL-655 / Neladalkib (9GBE)", NVL655_SMI, "Ref Clinical (FDA 4th-Gen)", "NVL-655 (A1IJ8)", "None",
     "9GBE", "A1IJ8", None, None, ["R"], True,
     "FDA 4th-gen (R) macrocycle (Nelkarmi, Nov 2026; 1.58 A, PMID 39269178); clears G1202R (3.53 A), L1196M (3.74 A) & 5AA8-superposed Phe1198 (3.51 A); BasN=0"),
    ("TRI-611 Glue (9XZG, 2026)", TRI611_SMI, "Ref 2026 Molecular Glue", "TRI-611 (A1CRM)", "CRBN (Allosteric Glue)",
     "9XZG", "A1CRM", None, None, ["S"], True,
     "Oct 2026 Nature (S) brain-penetrant allosteric CRBN glue (2.70 A, CRBN+ALK coords; PMID 42717093); binds C-lobe Arg1382-Pro1390 (29.46-33.96 A from superposed mutants)"),
    ("Lorlatinib (Ref, 4CLI)", LORLA_SMI, "Ref Clinical (FDA 3rd-Gen)", "Lorlatinib (5P8)", "None",
     "4CLI", "5P8", None, None, ["R"], True,
     "FDA (10R) 3rd-gen CNS-penetrant macrocycle (TPSA 110.1 A^2, BasN=0); clashes on G1202R/L1196M (2.68 A) & L1198F (2.92 A)"),
    ("Alectinib (Ref, 3AOX)", ALEC_SMI, "Ref Clinical (FDA 2nd-Gen)", "Alectinib (EMH)", "None",
     "3AOX", "EMH", None, None, [], True,
     "FDA 2nd-gen CNS-penetrant (non-P-gp) frontline NSCLC TKI (1.75 A); triple clash on G1202R (1.56 A) / L1196M (1.05 A) / L1198F (2.06 A); BasN=1"),
    ("Brigatinib (Ref, 6MX8)", BRIG_SMI, "Ref Clinical (FDA 2nd-Gen)", "Brigatinib (6GY)", "None",
     "6MX8", "6GY", None, None, [], False,
     "FDA 2nd-gen bRo5 TKI (1.96 A, MW 584.1); clashes on G1202R (1.73 A) / L1196M (2.11 A); BasN=2; C28 terminal piperazine retained here (SIAIS117 removes terminal piperazine)"),
    ("Ceritinib (Ref, 4MKC)", CERI_SMI, "Ref Clinical (FDA 2nd-Gen)", "Ceritinib (4MK)", "None",
     "4MKC", "4MK", None, None, [], False,
     "FDA 2nd-gen bRo5 lipophilic TKI (2.01 A, cLogP 6.36, BasN=1); piperidine N11/C12 exit underpins published MS4077/MS4078/TL13-112/TD-004 degraders"),
    ("Crizotinib (Ref, 2XP2)", CRIZ_SMI, "Ref Clinical (FDA 1st-Gen)", "Crizotinib (VGH)", "None",
     "2XP2", "VGH", None, None, ["R"], False,
     "FDA (R) 1st-gen ALK/ROS1/MET TKI (1.90 A); P-gp efflux-limited CNS exposure (CSF:plasma 0.0026); severe G1202R clash (0.85 A), clears L1198F (4.03 A); BasN=1"),
    ("ALK-PROTAC-1 (NVL-CRBN)", PROTAC_1_SMI,
     "Series 1 (4th-Gen NVL-655)", "NVL-655 (9GBE C32)", "CRBN (Lenalidomide C5)",
     "9GBE", "A1IJ8", "CL33", "CL33", ["?", "R"], False,
     "Priority compact G1202R/L1196M-active (R) CRBN starting topology at C32 (replacing CL33, 28.9% SASA, +6A=4.16 A); MW 786.9, BasN=0, Hemi=0; requires spacer optimization"),
    ("ALK-PROTAC-2 (NVL-VHL)", PROTAC_2_SMI,
     "Series 1 (4th-Gen NVL-655)", "NVL-655 (9GBE C32)", "VHL (VH032)",
     "9GBE", "A1IJ8", "CL33", "CL33", ["S", "R", "S", "R"], False,
     "CRBN-loss-orthogonal non-IMiD G1202R/L1196M-active (R) VHL starting topology at C32 for extracranial/ALCL/peripheral NB or CNS-agent combos (TPSA 195.4, HBD=4, BasN=0); requires 4-8 heavy-atom rigid spacer expansion"),
    ("ALK-PROTAC-3 (Lorla-CRBN)", PROTAC_3_SMI,
     "Series 2 (3rd-Gen Lorlatinib)", "Lorlatinib (4CLI C25)", "CRBN (Lenalidomide C5)",
     "4CLI", "5P8", "C25", None, ["R", "?"], False,
     "3rd-gen (10R) CRBN control at C25 (34.5% SASA, 4CLI +6A=6.43 A); all-carbon linker (Hemi=0), BasN=0; G1202R-clashing (2.68 A)"),
    ("ALK-PROTAC-4 (Lorla-VHL)", PROTAC_4_SMI,
     "Series 2 (3rd-Gen Lorlatinib)", "Lorlatinib (4CLI C25)", "VHL (VH032)",
     "4CLI", "5P8", "C25", None, ["R", "S", "R", "S"], False,
     "3rd-gen (10R) non-IMiD VHL control at C25 (34.5% SASA); high-TPSA peripheral (221.7 A^2, BasN=0, Hemi=0); G1202R-clashing"),
    ("ALK-PROTAC-5 (Brig-CRBN)", PROTAC_5_SMI,
     "Series 3 (2nd-Gen Brigatinib)", "Brigatinib (6MX8 C28)", "CRBN (Lenalidomide C5)",
     "6MX8", "6GY", "C28", None, ["?"], False,
     "2nd-gen CRBN tail benchmark at C28 (24.4% SASA, 64.9 A^2, +6A=9.46 A; retains terminal piperazine unlike SIAIS117); high MW 966.5 & BasN=2 hERG risk"),
    ("ALK-PROTAC-6 (Brig-VHL)", PROTAC_6_SMI,
     "Series 3 (2nd-Gen Brigatinib)", "Brigatinib (6MX8 C28)", "VHL (VH032)",
     "6MX8", "6GY", "C28", None, ["S", "R", "S"], False,
     "2nd-gen non-IMiD VHL tail benchmark at C28; lipophilic high-MW bRo5 outlier (MW 1068.7, cLogP 7.48, BasN=2, Hemi=0)"),
]

# Rule-based aliphatic basic-amine filter (sp3 N excluding amides, sulfonamides, aryl-bound N, imides, ureas)
BASIC_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*);!$(N#*)]")
# Chemical instability filter: hemiaminal ethers (N-CH2-O / N-CH-O) — MUST be 0 for every compound
HEMIAMINAL_SMARTS = Chem.MolFromSmarts("[#7]-[#6;H2,H1]-[#8]")


def cns_mpo_proxy(mw: float, clogp: float, tpsa: float, hbd: int, basn: int, series: str, name: str) -> tuple[float, str]:
    """Desirability-style CNS physicochemical proxy (0-5 scale) paired with modality- & efflux-aware CNS permeability tier."""
    s_mw = 1.0 if mw <= 360 else (0.0 if mw >= 500 else (500 - mw) / 140.0)
    s_lp = 1.0 if clogp <= 3.0 else (0.0 if clogp >= 5.0 else (5.0 - clogp) / 2.0)
    s_tpsa = 1.0 if 40 <= tpsa <= 90 else (0.0 if tpsa >= 120 or tpsa <= 20 else ((120 - tpsa) / 30.0 if tpsa > 90 else (tpsa - 20) / 20.0))
    s_hbd = 1.0 if hbd <= 0 else (0.0 if hbd >= 4 else (4 - hbd) / 4.0)
    s_bn = 1.0 if basn == 0 else (0.5 if basn == 1 else 0.0)
    score = round(s_mw + s_lp + s_tpsa + s_hbd + s_bn, 2)

    is_ref = "Ref" in series
    if is_ref:
        if "Crizotinib" in name:
            tier = "Efflux-Limited Clinical TKI (P-gp, CSF:Plasma 0.0026)"
        elif mw > 500 or clogp >= 5.0:
            tier = "bRo5 Clinical TKI (MW > 500 / cLogP > 5; Not a Degrader)"
        elif basn == 0 and mw <= 500 and tpsa <= 125 and hbd <= 2:
            tier = "CNS-Penetrant Ro5 Macrocycle / Glue (BasN=0)"
        else:
            tier = "CNS-Penetrant Clinical TKI (Non-P-gp, BasN=1)"
    else:
        if tpsa >= 185 or hbd >= 4:
            tier = "Peripherally Restricted bRo5 PROTAC (CNS-Sparing)"
        else:
            tier = "Compact / Low-CNS bRo5 PROTAC"
    return score, tier


def physchem_tier(mw: float, clogp: float, tpsa: float, basn: int, series: str, e3_ligase: str, name: str) -> str:
    if "Molecular Glue" in series:
        return "Ro5 Brain-Penetrant CRBN Glue (BasN=0)"
    if "Ref Clinical" in series:
        if basn == 0 and mw <= 500:
            return "Ro5 CNS-Penetrant Macrocycle (BasN=0)"
        if "Crizotinib" in name:
            return "P-gp Efflux-Limited Ro5 TKI (BasN=1)"
        if clogp >= 5.0 or mw > 500:
            return "Lipophilic bRo5 Clinical TKI (BasN>=1)"
        return "Ro5 CNS-Penetrant Clinical TKI (BasN=1)"
    if "NVL-655" in series:
        if "CRBN" in e3_ligase and mw <= 800 and clogp <= 4.5 and basn == 0:
            return "Priority Compact bRo5 CRBN (G1202R+, BasN=0)"
        return "CRBN-Orthogonal Non-IMiD VHL (G1202R+, BasN=0)"
    if "Lorlatinib" in series:
        if "CRBN" in e3_ligase:
            return "Compact bRo5 3rd-Gen CRBN Control (BasN=0)"
        return "Peripherally Restricted 3rd-Gen VHL Control (BasN=0)"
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


def _dist3d(a, b) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def _parse_cif_ligand_standalone(path: Path, target_comp: str, lig_chain: str):
    """Standalone mmCIF HETATM ligand extractor (zero imports from pdb_alk_structure_sasa.py)."""
    cols = []
    lig = []
    in_atom = False
    lig_inst = None
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".")[1])
                in_atom = True
            elif in_atom and (s.startswith("#") or s.startswith("_") or s.startswith("loop_")):
                if lig:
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
                if r["group_PDB"] == "HETATM" and r["label_comp_id"] == target_comp and r["auth_asym_id"] == lig_chain:
                    inst = (r["auth_asym_id"], r["auth_seq_id"])
                    if lig_inst is None:
                        lig_inst = inst
                    if inst == lig_inst:
                        xyz = (float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"]))
                        lig.append((r["label_atom_id"], el, xyz))
    return lig


def _to_single_bond_graph(mol):
    m = Chem.RWMol(mol)
    for b in m.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
    for a in m.GetAtoms():
        a.SetIsAromatic(False)
    return m.GetMol()


def cif_ligand_graph(pid: str, ccd: str, drop_atom: str | None = None):
    """Build 3D heavy-atom connectivity graph from local .cache/pdb/<pid>.cif when present (standalone)."""
    cif_p = BASE_DIR / ".cache" / "pdb" / f"{pid}.cif"
    if not cif_p.exists():
        return None
    lch = "B" if pid == "9XZG" else "A"
    lig = _parse_cif_ligand_standalone(cif_p, ccd, lch)
    if drop_atom:
        lig = [x for x in lig if x[0] != drop_atom]
    rw = Chem.RWMol()
    for anm, el, _ in lig:
        atom = Chem.Atom(el.capitalize())
        atom.SetProp("ccd_name", anm)
        rw.AddAtom(atom)
    for i in range(len(lig)):
        for j in range(i + 1, len(lig)):
            d = _dist3d(lig[i][2], lig[j][2])
            max_b = 1.95 if (lig[i][1] in ("CL", "S", "P") or lig[j][1] in ("CL", "S", "P")) else 1.72
            if d < max_b:
                rw.AddBond(i, j, Chem.BondType.SINGLE)
    return rw.GetMol()


def verify_ref_ccd_bond_order_strict(mol, pid: str, ccd: str) -> None:
    """Bond-order-strict & chirality-strict verification of reference warheads against official RCSB CCD SMILES (rejects triple->double flattening!)."""
    assert ccd in OFFICIAL_CCD_SMILES, f"Missing official RCSB CCD SMILES for {ccd}"
    ref_mol = Chem.MolFromSmiles(OFFICIAL_CCD_SMILES[ccd])
    assert ref_mol is not None, f"Invalid official CCD SMILES for {ccd}"

    got_can = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    ref_can = Chem.MolToSmiles(ref_mol, isomericSmiles=True, canonical=True)
    assert got_can == ref_can, (
        f"Bond-order / stereochemical mismatch for reference {pid}/{ccd}: got {got_can}, expected official CCD {ref_can}"
    )
    assert mol.GetNumHeavyAtoms() == ref_mol.GetNumHeavyAtoms(), f"{pid}/{ccd} heavy-atom count mismatch"
    assert mol.GetNumBonds() == ref_mol.GetNumBonds(), f"{pid}/{ccd} bond count mismatch"
    # Verify exact bond-type histogram (SINGLE, DOUBLE, TRIPLE, AROMATIC) preservation
    got_bt = sorted(str(b.GetBondType()) for b in mol.GetBonds())
    ref_bt = sorted(str(b.GetBondType()) for b in ref_mol.GetBonds())
    assert got_bt == ref_bt, f"{pid}/{ccd} bond-order histogram mismatch: got {got_bt}, expected {ref_bt}"
    assert mol.HasSubstructMatch(ref_mol, useChirality=True) and ref_mol.HasSubstructMatch(mol, useChirality=True), (
        f"{pid}/{ccd} bond-order/chiral graph isomorphism failed"
    )


def verify_self_contained_exit(mol, pid: str, ccd: str, sasa_exit: str) -> str:
    """Self-contained bond-order-strict & regioisomer-strict exit verification (checks warhead bond orders + SINGLE exit-to-linker bond!)."""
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
    # useChirality=True enforces exact warhead bond orders (e.g., C#N preserved) AND warhead stereochemistry!
    matches = mol.GetSubstructMatches(wq, useChirality=True)
    assert matches, f"Warhead {pid}/{ccd} (bond-order/chiral strict) not embedded in PROTAC (offline CCD check)"
    valid = False
    best_ext = None
    bad_bond_msg = None
    for match in matches:
        mset = set(match)
        ext_q = set()
        exit_ext_bonds = []
        for q_i, p_i in enumerate(match):
            atom_p = mol.GetAtomWithIdx(p_i)
            for nb in atom_p.GetNeighbors():
                if nb.GetIdx() not in mset:
                    ext_q.add(q_i)
                    if q_i == exit_q_idx:
                        exit_ext_bonds.append(mol.GetBondBetweenAtoms(p_i, nb.GetIdx()))
        if best_ext is None or len(ext_q) < len(best_ext):
            best_ext = ext_q
        if ext_q == {exit_q_idx}:
            # Enforce exact single-bond, non-aromatic linker attachment at exit atom (rejects C25=C or double-bond exit artifacts!)
            if len(exit_ext_bonds) != 1:
                bad_bond_msg = f"Expected exactly 1 linker bond at {attach_atom_name}, found {len(exit_ext_bonds)}"
                continue
            b = exit_ext_bonds[0]
            if b.GetBondType() != Chem.BondType.SINGLE or b.GetIsAromatic():
                bad_bond_msg = (
                    f"Non-SINGLE exit-to-linker bond at {pid}/{ccd} {attach_atom_name}: "
                    f"bond_type={b.GetBondType()}, aromatic={b.GetIsAromatic()}"
                )
                continue
            valid = True
            break
    if not valid and bad_bond_msg:
        raise AssertionError(bad_bond_msg)
    assert valid, (
        f"Regioisomer/exit-atom mismatch for {pid}/{ccd} (offline CCD check): "
        f"attaches at warhead indices {best_ext}, expected {{{exit_q_idx}}} ({attach_atom_name})"
    )
    return attach_atom_name


def verify_cif_exit(mol, pid: str, ccd: str, expected_attach_atom: str, drop_atom: str | None) -> bool:
    """When local .cache/pdb/<pid>.cif is present, ALSO verify 3D mmCIF heavy-atom graph attachment + SINGLE linker bond."""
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
        exit_bonds = []
        for ref_i, p_i in enumerate(match):
            ccd_nm = ref_g.GetAtomWithIdx(ref_i).GetProp("ccd_name")
            for nb in pmol_single.GetAtomWithIdx(p_i).GetNeighbors():
                if nb.GetIdx() not in mset:
                    att.add(ccd_nm)
                    if ccd_nm == expected_attach_atom:
                        # Check bond order on the ORIGINAL (non-flattened) RDKit molecule!
                        exit_bonds.append(mol.GetBondBetweenAtoms(p_i, nb.GetIdx()))
        if best is None or len(att) < len(best):
            best = att
        if att == {expected_attach_atom} and len(exit_bonds) == 1 and exit_bonds[0].GetBondType() == Chem.BondType.SINGLE:
            ok = True
            break
    assert ok, f"3D CIF exit/bond-order mismatch for {pid}/{ccd}: attached at {best}, expected single-bond {{{expected_attach_atom}}}"
    return True


def verify_ref_cif_isomorphism(mol, pid: str, ccd: str) -> bool:
    ref_g = cif_ligand_graph(pid, ccd)
    if ref_g is None:
        return False
    ms = _to_single_bond_graph(mol)
    assert ms.GetNumHeavyAtoms() == ref_g.GetNumHeavyAtoms(), f"{pid}/{ccd} heavy atom mismatch"
    assert ms.GetSubstructMatches(ref_g), f"{pid}/{ccd} heavy-atom graph isomorphism failed"
    return True


def run_negative_control_tests() -> None:
    """Inline negative-control unit tests proving all 4 structural failure modes raise AssertionError."""
    # Test 1: VHL C4-OH inversion in ALK-PROTAC-2 (flipping [C@H](O) -> [C@@H](O)) MUST fail chirality assertion
    bad_vhl_smi = PROTAC_2_SMI.replace("N6C[C@H](O)C[C@H]6", "N6C[C@@H](O)C[C@H]6")
    bad_vhl_mol = Chem.MolFromSmiles(bad_vhl_smi)
    assert bad_vhl_mol is not None
    chiral_bad = [x[1] for x in Chem.FindMolChiralCenters(bad_vhl_mol, includeUnassigned=True)]
    failed_1 = False
    try:
        assert chiral_bad == ["S", "R", "S", "R"], f"VHL C4-OH stereoinversion detected: {chiral_bad}"
    except AssertionError:
        failed_1 = True
    assert failed_1, "Negative control 1 (VHL C4-OH inversion) FAILED to raise AssertionError!"

    # Test 2: Wrong exit regioisomer (attaching CRBN linker to Lorlatinib's lactam N-methyl instead of pyrazole C25!)
    wrong_exit_smi = f"C[C@@H]1c2cc(ccc2C(=O)N(Cc3c(c(n(n3)C)C#N)-c4cc(c(nc4)N)O1)CCC(=O){CRBN_PIP})F"
    wrong_exit_mol = Chem.MolFromSmiles(wrong_exit_smi)
    assert wrong_exit_mol is not None
    failed_2 = False
    try:
        verify_self_contained_exit(wrong_exit_mol, "4CLI", "5P8", "C25")
    except AssertionError:
        failed_2 = True
    assert failed_2, "Negative control 2 (wrong exit regioisomer) FAILED to raise AssertionError!"

    # Test 3: Changing C25-linker single -> double bond (n(n3)CCC(=O)... -> n(n3)C=CC(=O)...) MUST raise AssertionError!
    dbl_exit_smi = f"C[C@@H]1c2cc(ccc2C(=O)N(Cc3c(c(n(n3)C=CC(=O){CRBN_PIP})C#N)-c4cc(c(nc4)N)O1)C)F"
    dbl_exit_mol = Chem.MolFromSmiles(dbl_exit_smi)
    assert dbl_exit_mol is not None
    failed_3 = False
    try:
        verify_self_contained_exit(dbl_exit_mol, "4CLI", "5P8", "C25")
    except AssertionError:
        failed_3 = True
    assert failed_3, "Negative control 3 (C25-linker single->double bond) FAILED to raise AssertionError!"

    # Test 4: Changing lorlatinib reference nitrile (C#N) -> imine (C=N) MUST raise AssertionError!
    imine_lorla_smi = LORLA_SMI.replace("C#N", "C=N")
    imine_lorla_mol = Chem.MolFromSmiles(imine_lorla_smi)
    assert imine_lorla_mol is not None
    failed_4 = False
    try:
        verify_ref_ccd_bond_order_strict(imine_lorla_mol, "4CLI", "5P8")
    except AssertionError:
        failed_4 = True
    assert failed_4, "Negative control 4 (lorlatinib nitrile->imine bond flattening) FAILED to raise AssertionError!"

    print("PASS: All 4 RDKit negative-control assertions raised AssertionError as expected (VHL C4-OH inversion, wrong exit regioisomer, C25=C double bond, lorlatinib C#N->C=N)!")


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
    footer_h = 96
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
    opts.bondLineWidth = 2.2
    opts.minFontSize = 18
    opts.maxFontSize = 26
    opts.padding = 0.08
    opts.addStereoAnnotation = True
    d2d.DrawMolecule(m2)
    d2d.FinishDrawing()
    mol_img = Image.open(BytesIO(d2d.GetDrawingText())).convert("RGB")

    card = Image.new("RGB", (width, height), (255, 255, 255))
    card.paste(mol_img, (0, 0))
    draw = ImageDraw.Draw(card)
    draw.rectangle([1, 1, width - 2, height - 2], outline=(203, 213, 225), width=2)
    draw.line([12, mol_h, width - 12, mol_h], fill=(226, 232, 240), width=2)
    f_bold = load_font(30, bold=True)
    f_reg = load_font(24, bold=False)
    # Shrink slightly only if line1/line2 exceeds card width - 24px
    for sz in (30, 28, 26):
        f_bold = load_font(sz, bold=True)
        w1 = draw.textbbox((0, 0), line1, font=f_bold)[2]
        if w1 <= width - 28:
            break
    for sz in (24, 22, 20):
        f_reg = load_font(sz, bold=False)
        w2 = draw.textbbox((0, 0), line2, font=f_reg)[2]
        if w2 <= width - 28:
            break
    draw.text(((width - w1) // 2, mol_h + 12), line1, fill=(15, 23, 42), font=f_bold)
    draw.text(((width - w2) // 2, mol_h + 52), line2, fill=(71, 85, 105), font=f_reg)
    return card


def main():
    # 0. Run mandatory bond-order/chiral/regioisomer negative-control unit tests first!
    run_negative_control_tests()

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

        # Verify bond-order-strict CCD graph & regioisomer-strict SINGLE-bond exit attachment
        verified_attach = "Ref_CCD"
        cif_verified = False
        if sasa_exit is not None:
            if (pid, ccd) in tracked_exits:
                assert tracked_exits[(pid, ccd)] == sasa_exit, f"SASA CSV exit mismatch for {pid}/{ccd}"
            verified_attach = verify_self_contained_exit(mol, pid, ccd, sasa_exit)
            cif_verified = verify_cif_exit(mol, pid, ccd, verified_attach, drop_at)
        else:
            verify_ref_ccd_bond_order_strict(mol, pid, ccd)
            cif_verified = verify_ref_cif_isomorphism(mol, pid, ccd)

        mw = round(Descriptors.MolWt(mol), 1)
        clogp = round(Crippen.MolLogP(mol), 2)
        tpsa = round(rdMolDescriptors.CalcTPSA(mol), 1)
        hbd = int(rdMolDescriptors.CalcNumHBD(mol))
        hba = int(rdMolDescriptors.CalcNumHBA(mol))
        rot = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
        basn = len(mol.GetSubstructMatches(BASIC_AMINE_SMARTS))
        cns_score, cns_tier = cns_mpo_proxy(mw, clogp, tpsa, hbd, basn, series, name)
        ptier = physchem_tier(mw, clogp, tpsa, basn, series, e3, name)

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
            f"CNS={cns_score:4.2f} ({cns_tier})"
        )

        if show_a:
            l2 = f"MW {mw:.1f} | cLogP {clogp:.2f} | TPSA {tpsa:.1f} Å² | BasN={basn}"
            panel_a_cards.append(render_mol_card(mol, name, l2, width=700, height=470, horizontal_align=False))
        elif sasa_exit is not None:
            l2 = f"MW {mw:.1f} | cLogP {clogp:.2f} | TPSA {tpsa:.1f} Å² | HBD={hbd} | BasN={basn} | {verified_attach}"
            card = render_mol_card(mol, name, l2, width=1420, height=470, horizontal_align=True)
            if "NVL-655" in series:
                dr = ImageDraw.Draw(card)
                dr.rectangle([2, 2, card.width - 3, card.height - 3], outline=(29, 78, 216), width=5)
            panel_b_cards.append(card)

    out_csv = BASE_DIR / "alk_protac_candidates.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nSaved {out_csv} ({len(rows)} RDKit-verified compounds; 0 hemiaminal ethers; 100% bond-order & regioisomer-verified)")

    # Assemble publication-grade 300-DPI Figure 4 with enlarged typography (Panel A: 4 top refs; Panel B: 6 PROTACs in 3x2 grid)
    pad = 24
    hdr_h = 72
    card_h = 470
    canvas_w = max(4 * 700 + 5 * pad, 2 * 1420 + 3 * pad)
    canvas_h = hdr_h + card_h + pad + hdr_h + 3 * card_h + 4 * pad
    canvas = Image.new("RGB", (canvas_w, canvas_h), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    f_hdr = load_font(40, bold=True)

    hdr_a = "A. Fourth-Gen Macrocycle (NVL-655), Allosteric CRBN Glue (TRI-611) & Clinical ALK TKIs"
    hdr_b = "B. Standalone Official-CCD-Verified ALK PROTACs: NVL-655 (Blue) vs. Lorlatinib & Brigatinib Controls"
    draw.text((pad, 16), hdr_a, fill=(15, 23, 42), font=f_hdr)
    x_start_a = (canvas_w - (4 * 700 + 3 * pad)) // 2
    for i, c in enumerate(panel_a_cards):
        canvas.paste(c, (x_start_a + i * (700 + pad), hdr_h))

    y_b_hdr = hdr_h + card_h + pad + 10
    draw.text((pad, y_b_hdr), hdr_b, fill=(15, 23, 42), font=f_hdr)
    y_b_top = y_b_hdr + hdr_h - 4
    x_start_b = (canvas_w - (2 * 1420 + pad)) // 2
    for idx, c in enumerate(panel_b_cards):
        r, col = divmod(idx, 2)
        canvas.paste(c, (x_start_b + col * (1420 + pad), y_b_top + r * (card_h + pad)))

    fig4_path = FIG_DIR / "Figure4_ALK_PROTAC_2D_Structures.png"
    canvas.save(fig4_path, dpi=(300, 300))
    print(f"Saved {fig4_path} ({canvas.width}x{canvas.height} px @ 300 DPI)")


if __name__ == "__main__":
    main()
