#!/usr/bin/env python3
"""Pillar 2: RDKit Physicochemical descriptors, direct Kabsch overlays, and rigid-body sensitivity analysis
across a C-RAF pS259 reference and five alternative client peptides for 14-3-3sigma / C-RAF Molecular Glues.

Portable, standalone script (zero hardcoded user paths). Outputs:
  - craf_1433_benchmarks_rdkit.csv
  - craf_1433_analogs_rdkit.csv
  - craf_1433_rdkit_3d_audit.json
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation
from rdkit.Chem import rdCIPLabeler
from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, FilterCatalog, QED, rdMolDescriptors

from pdb_1433_craf_sasa import (
    download_cif,
    extract_complex_atoms,
    get_ca_map,
    kabsch_align,
    parse_cif_atoms,
)

ROOT = Path(__file__).resolve().parent

# Benchmarks: intact free drugs, bound S-Me thioether adduct models, Cotylenin A, clinical RAF inhibitors
BENCHMARKS: list[dict[str, str]] = [
    {
        "id": "WPN_Glue22_Free",
        "name": "Glue 22 (WPN, intact chloroacetamide)",
        "class": "Covalent 14-3-3/C-RAF Glue (Parent)",
        "smiles": "O=C(CCl)NCC1CCN(S(=O)(=O)c2ccc(Br)cc2)CC1",
        "source": "RCSB CCD WPN / PMID:42917907",
    },
    {
        "id": "WPN_Glue22_Adduct",
        "name": "Glue 22 (WPN, Cys38 S-Me thioether model)",
        "class": "Bound Adduct Model (-HCl + SMe)",
        "smiles": "CSCC(=O)NCC1CCN(S(=O)(=O)c2ccc(Br)cc2)CC1",
        "source": "PDB 31US thioether adduct model",
    },
    {
        "id": "WQN_Glue78_Free",
        "name": "Glue 78 (WQN, intact chloroacetamide)",
        "class": "Covalent 14-3-3/C-RAF Glue (Parent)",
        "smiles": "O=C(CCl)N1CC2(C1)CN(S(=O)(=O)c1ccc(Br)cc1)CCO2",
        "source": "RCSB CCD WQN / PMID:42917907",
    },
    {
        "id": "WQN_Glue78_Adduct",
        "name": "Glue 78 (WQN, Cys38 S-Me thioether model)",
        "class": "Bound Adduct Model (-HCl + SMe)",
        "smiles": "CSCC(=O)N1CC2(C1)CN(S(=O)(=O)c1ccc(Br)cc1)CCO2",
        "source": "PDB 31UT thioether adduct model",
    },
    {
        "id": "Cotylenin_A_1F5",
        "name": "Cotylenin A (1F5)",
        "class": "Non-covalent 14-3-3/C-RAF Natural Product",
        "smiles": "COC[C@H]1O[C@H](O[C@H]2[C@H](O)[C@H](C)[C@@H]\\3CC[C@](O)(COC)C\\3=C/[C@@]4(C)CCC(=C24)C(C)C)[C@H](O)[C@H]5O[C@H]6O[C@@]15O[C@@]6(C)[C@@H]7CO7",
        "source": "RCSB CCD 1F5 / PDB 4IHL / PMID:23808890",
    },
    {
        "id": "Vemurafenib",
        "name": "Vemurafenib",
        "class": "Type I1/2 BRAF Inhibitor (Paradoxical C-RAF)",
        "smiles": "CCCS(=O)(=O)NC1=C(C(=C(C=C1)F)C(=O)C2=CNC3=C2C=C(C=N3)C4=CC=C(C=C4)Cl)F",
        "source": "PubChem CID:42611257",
    },
    {
        "id": "Dabrafenib",
        "name": "Dabrafenib",
        "class": "Type I1/2 BRAF Inhibitor (Paradoxical C-RAF)",
        "smiles": "CC(C)(C)C1=NC(=C(S1)C2=NC(=NC=C2)N)C3=C(C(=CC=C3)NS(=O)(=O)C4=C(C=CC=C4F)F)F",
        "source": "PubChem CID:44462760",
    },
    {
        "id": "Encorafenib",
        "name": "Encorafenib",
        "class": "Type I1/2 BRAF Inhibitor (Paradoxical C-RAF)",
        "smiles": "C[C@@H](CNC1=NC=CC(=N1)C2=CN(N=C2C3=C(C(=CC(=C3)Cl)NS(=O)(=O)C)F)C(C)C)NC(=O)OC",
        "source": "PubChem CID:50922675",
    },
    {
        "id": "Tovorafenib",
        "name": "Tovorafenib",
        "class": "Type II Pan-RAF Dimer Inhibitor",
        "smiles": "C[C@H](C1=NC=C(S1)C(=O)NC2=NC=C(C(=C2)C(F)(F)F)Cl)NC(=O)C3=C(C(=NC=N3)N)Cl",
        "source": "PubChem CID:25161177",
    },
]

# 8 Structure-guided in silico molecular glue hypotheses:
# Series A (WPN piperidine core, aligned on 31US) & Series B (WQN spiro core, aligned on 31UT)
ANALOGS: list[dict[str, str]] = [
    {
        "analog_id": "CRAF-GLUE-A1",
        "series": "Series_A_WPN_Piperidine",
        "ref_pdb": "31US",
        "warhead": "Acrylamide",
        "aryl_mod": "4-Br-Ph (parent aryl)",
        "smiles": "C=CC(=O)NCC1CCN(S(=O)(=O)c2ccc(Br)cc2)CC1",
        "electrophile_smarts": "[CH2]=[CH]C(=O)N",
        "electrophile_match_idx": "0",
        "rationale": "Untested unsubstituted acrylamide matched pair on the WPN piperidine core (4-Br-Ph)",
    },
    {
        "analog_id": "CRAF-GLUE-A2",
        "series": "Series_A_WPN_Piperidine",
        "ref_pdb": "31US",
        "warhead": "alpha-Fluoroacrylamide",
        "aryl_mod": "4-CF3-Ph",
        "smiles": "C=C(F)C(=O)NCC1CCN(S(=O)(=O)c2ccc(C(F)(F)F)cc2)CC1",
        "electrophile_smarts": "[CH2]=C(F)C(=O)N",
        "electrophile_match_idx": "0",
        "rationale": "Untested alpha-fluoroacrylamide on the WPN piperidine core with 4-CF3-Ph aryl substituent",
    },
    {
        "analog_id": "CRAF-GLUE-A3",
        "series": "Series_A_WPN_Piperidine",
        "ref_pdb": "31US",
        "warhead": "But-2-ynamide",
        "aryl_mod": "4-Cl-3-F-Ph",
        "smiles": "CC#CC(=O)NCC1CCN(S(=O)(=O)c2ccc(Cl)c(F)c2)CC1",
        "electrophile_smarts": "C[C]#[C]C(=O)N",
        "electrophile_match_idx": "1",
        "rationale": "Untested hindered but-2-ynamide conjugate acceptor on the WPN piperidine core with 4-Cl-3-F-Ph aryl",
    },
    {
        "analog_id": "CRAF-GLUE-A4",
        "series": "Series_A_WPN_Piperidine",
        "ref_pdb": "31US",
        "warhead": "(E)-2-Cyano-3-cyclopropylacrylamide",
        "aryl_mod": "4-Br-3-Me-Ph",
        "smiles": "N#C/C(=C\\C1CC1)C(=O)NCC1CCN(S(=O)(=O)c2ccc(Br)c(C)c2)CC1",
        "electrophile_smarts": "N#CC(=[CH]C1CC1)C(=O)N",
        "electrophile_match_idx": "3",
        "rationale": "Untested (E)-2-cyano-3-cyclopropylacrylamide on the WPN piperidine core with 4-Br-3-Me-Ph aryl",
    },
    {
        "analog_id": "CRAF-GLUE-B1",
        "series": "Series_B_WQN_Spiro",
        "ref_pdb": "31UT",
        "warhead": "Acrylamide",
        "aryl_mod": "4-Br-Ph (parent aryl)",
        "smiles": "C=CC(=O)N1CC2(C1)CN(S(=O)(=O)c1ccc(Br)cc1)CCO2",
        "electrophile_smarts": "[CH2]=[CH]C(=O)N",
        "electrophile_match_idx": "0",
        "rationale": "Untested unsubstituted acrylamide matched pair on the WQN spiro azetidine core (4-Br-Ph)",
    },
    {
        "analog_id": "CRAF-GLUE-B2",
        "series": "Series_B_WQN_Spiro",
        "ref_pdb": "31UT",
        "warhead": "Acrylamide",
        "aryl_mod": "4-CF3-Ph",
        "smiles": "C=CC(=O)N1CC2(C1)CN(S(=O)(=O)c1ccc(C(F)(F)F)cc1)CCO2",
        "electrophile_smarts": "[CH2]=[CH]C(=O)N",
        "electrophile_match_idx": "0",
        "rationale": "Untested unsubstituted acrylamide on the WQN spiro core with 4-CF3-Ph aryl substituent",
    },
    {
        "analog_id": "CRAF-GLUE-B3",
        "series": "Series_B_WQN_Spiro",
        "ref_pdb": "31UT",
        "warhead": "But-2-ynamide",
        "aryl_mod": "4-Br-3-F-Ph",
        "smiles": "CC#CC(=O)N1CC2(C1)CN(S(=O)(=O)c1ccc(Br)c(F)c1)CCO2",
        "electrophile_smarts": "C[C]#[C]C(=O)N",
        "electrophile_match_idx": "1",
        "rationale": "Untested hindered but-2-ynamide conjugate acceptor on the WQN spiro core with 4-Br-3-F-Ph aryl",
    },
    {
        "analog_id": "CRAF-GLUE-B4",
        "series": "Series_B_WQN_Spiro",
        "ref_pdb": "31UT",
        "warhead": "(E)-But-2-enamide (crotonamide)",
        "aryl_mod": "4-CN-3-Cl-Ph",
        "smiles": "C/C=C/C(=O)N1CC2(C1)CN(S(=O)(=O)c1ccc(C#N)c(Cl)c1)CCO2",
        "electrophile_smarts": "C[CH]=[CH]C(=O)N",
        "electrophile_match_idx": "1",
        "rationale": "Untested hindered (E)-but-2-enamide (crotonamide) on the WQN spiro core with aryl 4-CN-3-Cl-Ph substituent",
    },
]

# Aliphatic basic amine SMARTS for Wager CNS MPO pKa convention (non-basic sulfonamides/amides -> pKa=4.0)
BASIC_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS(=O)=O);!$(N-a);!$(N=*)]")


def _mpo_ramp(val: float, low: float, high: float) -> float:
    if val <= low:
        return 1.0
    if val >= high:
        return 0.0
    return (high - val) / (high - low)


def compute_wager_cns_mpo(mol: Chem.Mol, mw: float, clogp: float, tpsa: float, hbd: int) -> tuple[float, float]:
    """Wager et al. (2010) 6-parameter CNS MPO score [0-6].
    Convention: cLogD approximated by cLogP for neutral species; most basic pKa set to 4.0
    for molecules lacking aliphatic basic amines (matched by BASIC_AMINE_SMARTS) and 9.0 if present.
    """
    has_basic_n = mol.HasSubstructMatch(BASIC_AMINE_SMARTS)
    est_pka = 9.0 if has_basic_n else 4.0
    clogd = clogp - (1.0 if has_basic_n else 0.0)
    s_clogp = _mpo_ramp(clogp, 3.0, 5.0)
    s_clogd = _mpo_ramp(clogd, 2.0, 4.0)
    s_mw = _mpo_ramp(mw, 360.0, 500.0)
    if tpsa <= 20.0:
        s_tpsa = 0.0
    elif tpsa < 40.0:
        s_tpsa = (tpsa - 20.0) / 20.0
    elif tpsa <= 90.0:
        s_tpsa = 1.0
    elif tpsa < 120.0:
        s_tpsa = (120.0 - tpsa) / 30.0
    else:
        s_tpsa = 0.0
    s_hbd = _mpo_ramp(float(hbd), 0.5, 3.5)
    s_pka = _mpo_ramp(est_pka, 8.0, 10.0)
    return round(s_clogp + s_clogd + s_mw + s_tpsa + s_hbd + s_pka, 2), est_pka


def build_filter_catalogs() -> tuple[FilterCatalog.FilterCatalog, FilterCatalog.FilterCatalog]:
    p_params = FilterCatalog.FilterCatalogParams()
    p_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    b_params = FilterCatalog.FilterCatalogParams()
    b_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    return FilterCatalog.FilterCatalog(p_params), FilterCatalog.FilterCatalog(b_params)


def calc_descriptors(smiles: str, pains_cat: FilterCatalog.FilterCatalog, brenk_cat: FilterCatalog.FilterCatalog) -> dict[str, Any]:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    canon = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    mw = float(Descriptors.MolWt(mol))
    clogp = float(Crippen.MolLogP(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    hbd = int(rdMolDescriptors.CalcNumHBD(mol))
    hba = int(rdMolDescriptors.CalcNumHBA(mol))
    rotb = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    qed_v = float(QED.qed(mol))
    cns_mpo, est_pka = compute_wager_cns_mpo(mol, mw, clogp, tpsa, hbd)
    pains_hits = sorted({m.GetDescription() for m in pains_cat.GetMatches(mol)})
    brenk_hits = sorted({m.GetDescription() for m in brenk_cat.GetMatches(mol)})
    ro5_viol = int(mw > 500.0) + int(clogp > 5.0) + int(hbd > 5) + int(hba > 10)
    return {
        "canonical_smiles": canon,
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "MW": round(mw, 2),
        "cLogP": round(clogp, 2),
        "TPSA": round(tpsa, 2),
        "HBD": hbd,
        "HBA": hba,
        "RotB": rotb,
        "Fsp3": round(fsp3, 3),
        "QED": round(qed_v, 3),
        "CNS_MPO": cns_mpo,
        "est_basic_pKa": est_pka,
        "PAINS_count": len(pains_hits),
        "PAINS_alerts": "; ".join(pains_hits) if pains_hits else "None",
        "Brenk_count": len(brenk_hits),
        "Brenk_alerts": "; ".join(brenk_hits) if brenk_hits else "None",
        "Lipinski_violations": ro5_viol,
    }


def load_reference_frames() -> dict[str, Any]:
    """Load 31US (WPN) and 31UT (WQN) positive C-RAF complexes plus all 6 off-target
    client peptides Kabsch-aligned onto both 31US and 31UT 14-3-3sigma CA frames."""
    pdbs_needed = ["31US", "31UT", "31UZ", "31VC", "31VD", "31VE", "31VF", "31VG"]
    parsed = {p: parse_cif_atoms(download_cif(p)) for p in pdbs_needed}

    frames: dict[str, Any] = {}
    for ref_pdb, glue in [("31US", "WPN"), ("31UT", "WQN")]:
        atoms_ref = parsed[ref_pdb][0]
        prot, pep, lig = extract_complex_atoms(atoms_ref, "A", "P", "A", glue)
        ref_ca = get_ca_map(atoms_ref, "A")

        # Separate Cys38.SG from remaining 14-3-3sigma atoms
        cys38_sg = np.array([a.xyz for a in prot if a.comp == "CYS" and a.seq == 38 and a.atom_name == "SG"][0], dtype=np.float64)
        prot_non_cys38sg = np.array(
            [a.xyz for a in prot if not (a.comp == "CYS" and a.seq == 38 and a.atom_name == "SG")],
            dtype=np.float64,
        )
        craf_pep_xyz = np.array([a.xyz for a in pep], dtype=np.float64)
        lig_map = {a.atom_name: a.xyz for a in lig}

        # Align off-target client peptides onto this reference 14-3-3sigma frame
        off_targets: dict[str, np.ndarray] = {}
        off_spec = [
            ("ARHG2_31UZ", "31UZ", "WPN"),
            ("KC1A_31VC", "31VC", "WPN"),
            ("p65_31VD", "31VD", "WPN"),
            ("H31_31VE", "31VE", "WPN"),
            ("H31_31VF", "31VF", "WQN"),
            ("TAZ_31VG", "31VG", "WQN"),
        ]
        for label, opdb, oglue in off_spec:
            oatoms = parsed[opdb][0]
            _, opep, _ = extract_complex_atoms(oatoms, "A", "P", "A", oglue)
            mob_ca = get_ca_map(oatoms, "A")
            shared = sorted(set(ref_ca.keys()) & set(mob_ca.keys()))
            R, t, _ = kabsch_align(
                np.array([mob_ca[r] for r in shared], dtype=np.float64),
                np.array([ref_ca[r] for r in shared], dtype=np.float64),
            )
            off_targets[label] = np.array([a.xyz @ R + t for a in opep], dtype=np.float64)

        frames[ref_pdb] = {
            "glue": glue,
            "cys38_sg": cys38_sg,
            "prot_non_cys38sg": prot_non_cys38sg,
            "craf_pep": craf_pep_xyz,
            "lig_map": lig_map,
            "off_targets": off_targets,
        }
    return frames


def get_core_atom_mapping(mol: Chem.Mol, series: str) -> tuple[list[int], list[str]]:
    """Map exact conserved core SMARTS atoms to crystallographic atom names in 31US (WPN) or 31UT (WQN)."""
    if series == "Series_A_WPN_Piperidine":
        # Exact atom order:
        # 0:C10(para), 1:C11, 2:C12, 3:C7(ipso), 4:C8, 5:C9, 6:S1, 7:O2, 8:O3, 9:N2,
        # 10:C6, 11:C5, 12:C4, 13:C3, 14:N1, 15:C1, 16:O1, 17:C14, 18:C13
        smarts = Chem.MolFromSmarts("c1ccc(S(=O)(=O)N2CCC(CNC=O)CC2)cc1")
        # Atom order in SMARTS:
        # 0:c1 1:c 2:c 3:c(ipso) 4:S 5:O 6:O 7:N2 8:C 9:C 10:C4 11:C3 12:N1 13:C1 14:O1 15:C 16:C 17:c 18:c
        # Let's check exact ring connectivity: c(3)-c(2)-c(1)-c(0)-c(18)-c(17)-c(3) -> 0 is para (C10)!
        # 1:C11, 2:C12, 3:C7, 4:S1, 5:O2, 6:O3, 7:N2, 8:C6, 9:C5, 10:C4, 11:C3, 12:N1, 13:C1, 14:O1, 15:C14, 16:C13, 17:C8, 18:C9
        pdb_names = [
            "C10", "C11", "C12", "C7", "S1", "O2", "O3", "N2",
            "C6", "C5", "C4", "C3", "N1", "C1", "O1", "C14", "C13", "C8", "C9",
        ]
    else:
        # Series B WQN spiro[azetidine-morpholine]:
        # c1ccc(S(=O)(=O)N2CCOC3(C2)CN(C=O)C3)cc1
        # 0:C10(para), 1:C11, 2:C12, 3:C7(ipso), 4:S1, 5:O2, 6:O3, 7:N2,
        # 8:C13, 9:C14, 10:O4, 11:C4, 12:C6, 13:C3, 14:N1, 15:C1, 16:O1, 17:C5, 18:C8, 19:C9
        smarts = Chem.MolFromSmarts("c1ccc(S(=O)(=O)N2CCOC3(C2)CN(C=O)C3)cc1")
        pdb_names = [
            "C10", "C11", "C12", "C7", "S1", "O2", "O3", "N2",
            "C13", "C14", "O4", "C4", "C6", "C3", "N1", "C1", "O1", "C5", "C8", "C9",
        ]
    matches = mol.GetSubstructMatches(smarts, uniquify=False)
    if not matches:
        raise RuntimeError(f"Core SMARTS did not match molecule for {series}")
    return matches, pdb_names


def evaluate_3d_overlay(
    smiles: str,
    series: str,
    ref_frame: dict[str, Any],
    electrophile_smarts: str,
    electrophile_match_idx: int,
    n_confs: int = 80,
    fit: str = "amide_inclusive",
) -> dict[str, Any]:
    """Generate ETKDGv3/MMFF94 conformers, Kabsch-align conserved core onto 31US/31UT
    across symmetry-equivalent core mappings, select best clash-free C-RAF pose,
    and score positive-design (C-RAF) + negative-design (5 off-target clients) geometry."""
    mol = Chem.MolFromSmiles(smiles)
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 20261206
    params.numThreads = 0
    params.pruneRmsThresh = 0.25
    cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=n_confs, params=params))
    if not cids:
        params.useRandomCoords = True
        cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=n_confs, params=params))

    # MMFF94 optimize all conformers
    energies: dict[int, float] = {}
    props = AllChem.MMFFGetMoleculeProperties(mol_h)
    for cid in cids:
        if props is not None:
            ff = AllChem.MMFFGetMoleculeForceField(mol_h, props, confId=cid)
            if ff is not None:
                ff.Minimize(maxIts=300)
                energies[cid] = float(ff.CalcEnergy())
                continue
        energies[cid] = 0.0

    # Identify electrophilic carbon index on heavy-atom mol
    e_pat = Chem.MolFromSmarts(electrophile_smarts)
    e_match = mol.GetSubstructMatch(e_pat)
    if not e_match:
        raise RuntimeError(f"Electrophile SMARTS {electrophile_smarts} did not match {smiles}")
    elec_idx = int(e_match[electrophile_match_idx])

    core_matches, pdb_names = get_core_atom_mapping(mol, series)
    if fit != "amide_inclusive":
        # The free electrophilic amide can rotate relative to the ring.
        # Fit the ring/arylsulfonyl scaffold; evaluate the complete molecule.
        indices = [i for i, name in enumerate(pdb_names) if name not in {"C1", "O1"}]
        if fit == "common_anchor":
            anchor = {"C7","C8","C9","C10","C11","C12","S1","O2","O3","N2"}
            indices = [i for i, name in enumerate(pdb_names) if name in anchor]
        if fit == "heterocycle":
            # Only the unchanged saturated ring atoms define this fit.
            rings = {"C4","C5","C6","C13","C14","N2"}
            if series.startswith("Series_B"):
                rings.update({"C3","O4","N1"})
            indices = [i for i, name in enumerate(pdb_names) if name in rings]
        core_matches = [tuple(match[i] for i in indices) for match in core_matches]
        pdb_names = [pdb_names[i] for i in indices]
    # Deduplicate symmetry mappings up to 8 combinations
    unique_matches = list(dict.fromkeys(core_matches))[:16]
    ref_core_xyz = np.array([ref_frame["lig_map"][name] for name in pdb_names], dtype=np.float64)

    n_heavy = mol.GetNumAtoms()
    prot_xyz = np.vstack([ref_frame["prot_non_cys38sg"], ref_frame["cys38_sg"]])
    craf_xyz = ref_frame["craf_pep"]
    cys38_sg = ref_frame["cys38_sg"]

    best_pose: dict[str, Any] | None = None
    min_energy = min(energies.values()) if energies else 0.0

    for cid in cids:
        conf = mol_h.GetConformer(cid)
        heavy_xyz = np.array([list(conf.GetAtomPosition(i)) for i in range(n_heavy)], dtype=np.float64)
        rel_e = energies.get(cid, 0.0) - min_energy

        for match in unique_matches:
            mob_core = heavy_xyz[list(match)]
            R, t, core_rmsd = kabsch_align(mob_core, ref_core_xyz)
            if core_rmsd > 1.25:
                continue
            aligned = heavy_xyz @ R + t

            # Distance to all modeled protein atoms, including Cys38.SG, & C-RAF pS259
            d_prot = np.linalg.norm(aligned[:, None, :] - prot_xyz[None, :, :], axis=2)
            d_craf = np.linalg.norm(aligned[:, None, :] - craf_xyz[None, :, :], axis=2)

            clashes_prot_25 = int(np.sum(d_prot < 2.5))
            clashes_craf_25 = int(np.sum(d_craf < 2.5))
            total_clashes_25 = clashes_prot_25 + clashes_craf_25
            min_d_prot = float(np.min(d_prot))
            min_d_craf = float(np.min(d_craf))
            craf_contacts_45 = int(np.sum(d_craf <= 4.5))
            d_elec_cys38 = float(np.linalg.norm(aligned[elec_idx] - cys38_sg))

            # Objective: strictly prefer 0 severe clashes (<2.5 A), proximity to Cys38,
            # low core RMSD, low conformer strain
            cys_pen = max(0.0, d_elec_cys38 - 3.9) + 2.0 * max(0.0, 2.50 - d_elec_cys38)
            score = (
                1000.0 * total_clashes_25
                + 80.0 * cys_pen
                + 25.0 * max(0.0, 2.75 - min_d_prot)
                + 25.0 * max(0.0, 2.75 - min_d_craf)
                + 6.0 * core_rmsd
                + 0.08 * min(rel_e, 30.0)
            )
            if best_pose is None or score < best_pose["score"]:
                best_pose = {
                    "score": score,
                    "cid": cid,
                    "aligned": aligned,
                    "mapped_indices": list(match),
                    "core_rmsd_A": round(core_rmsd, 3),
                    "rel_mmff_energy_kcal": round(rel_e, 2),
                    "d_elec_to_Cys38_SG_A": round(d_elec_cys38, 2),
                    "craf_min_dist_A": round(min_d_craf, 2),
                    "prot_min_dist_A": round(min_d_prot, 2),
                    "clashes_1433_lt2p5A": clashes_prot_25,
                    "clashes_CRAF_lt2p5A": clashes_craf_25,
                    "total_positive_clashes_lt2p5A": total_clashes_25,
                    "craf_contacts_4p5A": craf_contacts_45,
                }

    assert best_pose is not None, f"Failed to align any conformer for {smiles}"

    # Negative-design evaluation against all 6 aligned off-target human client crystal peptides
    aligned = best_pose["aligned"]
    off_metrics: dict[str, Any] = {}
    off_clashes_total_25 = 0
    off_clashes_total_30 = 0
    for olabel, oxyz in ref_frame["off_targets"].items():
        dm = np.linalg.norm(aligned[:, None, :] - oxyz[None, :, :], axis=2)
        c25 = int(np.sum(dm < 2.5))
        c30 = int(np.sum(dm < 3.0))
        md = round(float(np.min(dm)), 2)
        off_clashes_total_25 += c25
        off_clashes_total_30 += c30
        off_metrics[olabel] = {"min_dist_A": md, "clashes_lt2p5A": c25, "clashes_lt3p0A": c30}

    if fit == "amide_inclusive":
        # Post-fit sensitivity: minimal rigid movement with bounded center
        # displacement and rotation. Keep the unadjusted Kabsch result intact.
        receptor = np.vstack([prot_xyz, craf_xyz])
        center = aligned.mean(axis=0)
        centered = aligned - center
        angle_limit = np.deg2rad(15)
        reach = 1.25 + 2 * np.linalg.norm(centered, axis=1).max() * np.sin(angle_limit/2)
        li, ri = np.where(cdist(aligned, receptor) <= 2.502 + reach)

        def moved_pose(params):
            return Rotation.from_rotvec(params[3:]).apply(centered) + center + params[:3]

        def clearance(params):
            delta = moved_pose(params)[li] - receptor[ri]
            return np.sum(delta**2, axis=1) - 2.501**2

        params = np.zeros(6)
        feasible = best_pose["total_positive_clashes_lt2p5A"] == 0
        if not feasible:
            result = minimize(lambda p: np.mean(np.sum((moved_pose(p)-aligned)**2, axis=1)),
                              params, method="SLSQP", constraints=[
                                  {"type": "ineq", "fun": clearance},
                                  {"type": "ineq", "fun": lambda p: 1.25**2-p[:3]@p[:3]},
                                  {"type": "ineq", "fun": lambda p: angle_limit**2-p[3:]@p[3:]}],
                              options={"ftol": 1e-10, "maxiter": 200})
            if result.success:
                params = result.x
                feasible = True
        moved = moved_pose(params)
        mapped = moved[best_pose["mapped_indices"]]
        best_pose["rigid_refit"] = {
            "feasible": feasible,
            "center_displacement_A": round(float(np.linalg.norm(params[:3])), 3),
            "angle_deg": round(float(np.rad2deg(np.linalg.norm(params[3:]))), 2),
            "six_parameters_A_rad": params.tolist(),
            "positive_clashes_lt2p5A": int(np.sum(cdist(moved, receptor)<2.5)),
            "core_rmsd_A": round(float(np.sqrt(np.mean(np.sum((mapped-ref_core_xyz)**2, axis=1)))), 3),
            "electrophile_sulfur_A": round(float(np.linalg.norm(moved[elec_idx]-cys38_sg)), 2),
            "off_target_clashes": {key: int(np.sum(cdist(moved, xyz)<2.5))
                                   for key, xyz in ref_frame["off_targets"].items()}}
    del best_pose["mapped_indices"]
    del best_pose["aligned"]
    del best_pose["score"]
    best_pose["off_targets"] = off_metrics
    best_pose["off_target_total_clashes_lt2p5A"] = off_clashes_total_25
    best_pose["off_target_total_clashes_lt3p0A"] = off_clashes_total_30
    return best_pose


def main() -> None:
    pains_cat, brenk_cat = build_filter_catalogs()

    # 1. Benchmarks table
    bench_rows: list[dict[str, Any]] = []
    for b in BENCHMARKS:
        desc = calc_descriptors(b["smiles"], pains_cat, brenk_cat)
        row = {
            "id": b["id"],
            "name": b["name"],
            "class": b["class"],
            "source": b["source"],
            **desc,
        }
        bench_rows.append(row)

    # 2. Load 3D reference frames (31US & 31UT + 6 off-target aligned clients)
    print("Loading 31US/31UT crystal frames & aligning 6 off-target client structures...")
    frames = load_reference_frames()

    # Calibrate crystal parent controls (WPN in 31US, WQN in 31UT) directly from crystal coordinates
    parent_3d_controls: dict[str, Any] = {}
    for ref_pdb, glue in [("31US", "WPN"), ("31UT", "WQN")]:
        rf = frames[ref_pdb]
        lig_xyz = np.array(list(rf["lig_map"].values()), dtype=np.float64)
        d_prot = np.linalg.norm(lig_xyz[:, None, :] - rf["prot_non_cys38sg"][None, :, :], axis=2)
        d_craf = np.linalg.norm(lig_xyz[:, None, :] - rf["craf_pep"][None, :, :], axis=2)
        off_res = {}
        for olabel, oxyz in rf["off_targets"].items():
            dm = np.linalg.norm(lig_xyz[:, None, :] - oxyz[None, :, :], axis=2)
            off_res[olabel] = {
                "min_dist_A": round(float(np.min(dm)), 2),
                "clashes_lt2p5A": int(np.sum(dm < 2.5)),
                "clashes_lt3p0A": int(np.sum(dm < 3.0)),
            }
        parent_3d_controls[f"{glue}_{ref_pdb}_crystal"] = {
            "prot_min_dist_A": round(float(np.min(d_prot)), 2),
            "craf_min_dist_A": round(float(np.min(d_craf)), 2),
            "total_positive_clashes_lt2p5A": int(np.sum(d_prot < 2.5)) + int(np.sum(d_craf < 2.5)),
            "craf_contacts_4p5A": int(np.sum(d_craf <= 4.5)),
            "off_targets": off_res,
        }

    # 3. Validate all 8 analogs with RDKit + Positive/Negative 3D Kabsch Overlay
    analog_rows: list[dict[str, Any]] = []
    audit_details: dict[str, Any] = {"parent_crystal_controls": parent_3d_controls, "analogs": {}}

    for an in ANALOGS:
        print(f"Validating {an['analog_id']} ({an['warhead']} / {an['aryl_mod']})...")
        desc = calc_descriptors(an["smiles"], pains_cat, brenk_cat)
        canonical = desc["canonical_smiles"]
        mol = Chem.MolFromSmiles(canonical)
        if Chem.MolToSmiles(mol, isomericSmiles=True) != canonical:
            raise ValueError(f"Lossy SMILES round trip: {an['analog_id']}")
        if any(st.specified != Chem.StereoSpecified.Specified for st in Chem.FindPotentialStereo(mol)):
            raise ValueError(f"Unspecified stereochemistry: {an['analog_id']}")
        rdCIPLabeler.AssignCIPLabels(mol)
        descriptors = [b.GetProp("_CIPCode") for b in mol.GetBonds() if b.HasProp("_CIPCode")]
        if descriptors != (["E"] if an["warhead"].startswith("(E)") else []):
            raise ValueError(f"Double-bond stereochemistry mismatch: {an['analog_id']}")
        ov = evaluate_3d_overlay(
            an["smiles"],
            an["series"],
            frames[an["ref_pdb"]],
            an["electrophile_smarts"],
            int(an["electrophile_match_idx"]),
            n_confs=200,
        )
        full_core = ov
        ov = evaluate_3d_overlay(an["smiles"], an["series"], frames[an["ref_pdb"]],
                                 an["electrophile_smarts"], int(an["electrophile_match_idx"]),
                                 n_confs=200, fit="ring_scaffold")
        ring_fit = ov
        ov = evaluate_3d_overlay(an["smiles"], an["series"], frames[an["ref_pdb"]],
                                 an["electrophile_smarts"], int(an["electrophile_match_idx"]),
                                 n_confs=200, fit="common_anchor")
        anchor_fit = ov
        ov = evaluate_3d_overlay(an["smiles"], an["series"], frames[an["ref_pdb"]],
                                 an["electrophile_smarts"], int(an["electrophile_match_idx"]),
                                 n_confs=200, fit="heterocycle")
        heterocycle_fit = ov
        ov = full_core
        ov["alternative_fits"] = {"heterocycle": heterocycle_fit, "arylsulfonyl": anchor_fit, "ring_scaffold": ring_fit}
        ov["stereo_verified"] = descriptors or ["no stereogenic element"]
        ov["canonical_roundtrip"] = True
        ot = ov["off_targets"]
        # Pick H3.1 matched to series (31VE for WPN, 31VF for WQN)
        h31_key = "H31_31VE" if an["ref_pdb"] == "31US" else "H31_31VF"
        row = {
            "analog_id": an["analog_id"],
            "series": an["series"],
            "ref_pdb": an["ref_pdb"],
            "warhead": an["warhead"],
            "aryl_mod": an["aryl_mod"],
            "canonical_smiles": desc["canonical_smiles"],
            "formula": desc["formula"],
            "MW": desc["MW"],
            "cLogP": desc["cLogP"],
            "TPSA": desc["TPSA"],
            "HBD": desc["HBD"],
            "HBA": desc["HBA"],
            "RotB": desc["RotB"],
            "Fsp3": desc["Fsp3"],
            "QED": desc["QED"],
            "CNS_MPO": desc["CNS_MPO"],
            "PAINS_count": desc["PAINS_count"],
            "Brenk_alerts": desc["Brenk_alerts"],
            "Lipinski_violations": desc["Lipinski_violations"],
            "core_rmsd_A": ov["core_rmsd_A"],
            "d_elec_to_Cys38_SG_A": ov["d_elec_to_Cys38_SG_A"],
            "prot_min_dist_A": ov["prot_min_dist_A"],
            "craf_min_dist_A": ov["craf_min_dist_A"],
            "refit_positive_clashes_lt2p5A": ov["rigid_refit"]["positive_clashes_lt2p5A"],
            "refit_center_shift_A": ov["rigid_refit"]["center_displacement_A"],
            "craf_clashes_lt2p5A": ov["clashes_CRAF_lt2p5A"],
            "positive_clashes_lt2p5A": ov["total_positive_clashes_lt2p5A"],
            "craf_contacts_4p5A": ov["craf_contacts_4p5A"],
            "ARHG2_min_dist_A": ot["ARHG2_31UZ"]["min_dist_A"],
            "ARHG2_clashes_lt2p5A": ot["ARHG2_31UZ"]["clashes_lt2p5A"],
            "KC1A_min_dist_A": ot["KC1A_31VC"]["min_dist_A"],
            "KC1A_clashes_lt2p5A": ot["KC1A_31VC"]["clashes_lt2p5A"],
            "p65_min_dist_A": ot["p65_31VD"]["min_dist_A"],
            "p65_clashes_lt2p5A": ot["p65_31VD"]["clashes_lt2p5A"],
            "H31_min_dist_A": ot[h31_key]["min_dist_A"],
            "H31_clashes_lt2p5A": ot[h31_key]["clashes_lt2p5A"],
            "TAZ_min_dist_A": ot["TAZ_31VG"]["min_dist_A"],
            "TAZ_clashes_lt2p5A": ot["TAZ_31VG"]["clashes_lt2p5A"],
            "offtarget_total_clashes_lt2p5A": (
                ot["ARHG2_31UZ"]["clashes_lt2p5A"]
                + ot["KC1A_31VC"]["clashes_lt2p5A"]
                + ot["p65_31VD"]["clashes_lt2p5A"]
                + ot[h31_key]["clashes_lt2p5A"]
                + ot["TAZ_31VG"]["clashes_lt2p5A"]
            ),
            "rationale": an["rationale"],
        }
        analog_rows.append(row)
        audit_details["analogs"][an["analog_id"]] = ov

    def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    write_csv(ROOT / "craf_1433_benchmarks_rdkit.csv", bench_rows)
    write_csv(ROOT / "craf_1433_analogs_rdkit.csv", analog_rows)
    (ROOT / "craf_1433_rdkit_3d_audit.json").write_text(json.dumps(audit_details, indent=2), encoding="utf-8")

    print("\n=== BENCHMARKS RDKIT ===")
    for r in bench_rows:
        print(f"{r['id']:20s} | MW={r['MW']:6.2f} | cLogP={r['cLogP']:5.2f} | TPSA={r['TPSA']:6.2f} | Fsp3={r['Fsp3']:.3f} | QED={r['QED']:.3f} | MPO={r['CNS_MPO']:.2f} | PAINS={r['PAINS_count']} | Brenk={r['Brenk_alerts']}")

    print("\n=== PARENT CRYSTAL 3D CALIBRATION ===")
    print(json.dumps(parent_3d_controls, indent=2))

    print("\n=== 8 ANALOGS RDKIT + POSITIVE/NEGATIVE 3D OVERLAY ===")
    for r in analog_rows:
        print(
            f"{r['analog_id']:12s} | MW={r['MW']:6.2f} cLogP={r['cLogP']:4.2f} TPSA={r['TPSA']:5.2f} QED={r['QED']:.3f} MPO={r['CNS_MPO']:.2f} | "
            f"coreRMSD={r['core_rmsd_A']:.3f} dCys38={r['d_elec_to_Cys38_SG_A']:.2f} | POS_clash={r['positive_clashes_lt2p5A']} (CRAF={r['craf_min_dist_A']:.2f}A, cnt={r['craf_contacts_4p5A']}) | "
            f"OFF_clash={r['offtarget_total_clashes_lt2p5A']} [ARHG2:{r['ARHG2_min_dist_A']}/{r['ARHG2_clashes_lt2p5A']} KC1A:{r['KC1A_min_dist_A']}/{r['KC1A_clashes_lt2p5A']} H31:{r['H31_min_dist_A']}/{r['H31_clashes_lt2p5A']} TAZ:{r['TAZ_min_dist_A']}/{r['TAZ_clashes_lt2p5A']}] | Brenk={r['Brenk_alerts']}"
        )


if __name__ == "__main__":
    main()
