#!/usr/bin/env python3
"""Pillar 1: 19-Structure Sub-2 A Atomic Forensics & 160-Point Shrake-Rupley SASA
for 14-3-3sigma / C-RAF pS259 Covalent Molecular Glues (WPN / WQN) vs. Cross-Client
Interactome and Human Pathogenic RAF1 RASopathy Variants.

Portable, standalone script (zero hardcoded user paths). Downloads RCSB mmCIF files
into local `.cache/cif/` (or optional `BIO_API_CACHE_DIR`) and outputs:
  - craf_1433_sasa_summary.csv
  - craf_1433_client_contacts.csv
  - craf_1433_exit_vectors.csv
  - craf_1433_rasopathy_3d.csv
  - craf_1433_forensics_audit.json
"""

from __future__ import annotations

import csv
import json
import math
import os
import shlex
import ssl
import time
import urllib.request
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import certifi
import numpy as np

ROOT = Path(__file__).resolve().parent
CACHE_DIR = Path(os.environ.get("BIO_API_CACHE_DIR", str(ROOT / ".cache"))) / "cif"
USER_AGENT = "jmbailey-bio-open-science/1.0"

BONDI_RADII: dict[str, float] = {
    "H": 1.20,
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "F": 1.47,
    "P": 1.80,
    "S": 1.80,
    "CL": 1.75,
    "BR": 1.85,
    "I": 1.98,
    "B": 1.92,
    "SE": 1.90,
}

# 19-structure panel: 17 newly released Pennings et al. (2026, PMID:42917907)
# + 2 literature controls (4IHL Cotylenin A non-covalent stabilizer, 3IQJ binary apo)
STRUCTURE_PANEL: list[dict[str, Any]] = [
    # C-RAF pS259 length-extension series (9 structures)
    {"pdb": "31UH", "group": "CRAF_series", "client": "C-RAF pS259", "construct": "9mer (+3N)", "glue": "WPN", "glue_name": "Glue 22", "prot_ch": "A", "pep_ch": "P", "lig_ch": "A", "pser_seq": 259, "alt_copies": [("K", "S", "K")]},
    {"pdb": "31UI", "group": "CRAF_series", "client": "C-RAF pS259", "construct": "9mer (+3N)", "glue": "WQN", "glue_name": "Glue 78", "prot_ch": "A", "pep_ch": "P", "lig_ch": "A", "pser_seq": 259, "alt_copies": []},
    {"pdb": "31UN", "group": "CRAF_series", "client": "C-RAF pS259", "construct": "11mer (+5H)", "glue": "WPN", "glue_name": "Glue 22", "prot_ch": "A", "pep_ch": "P", "lig_ch": "A", "pser_seq": 259, "alt_copies": []},
    {"pdb": "31UO", "group": "CRAF_series", "client": "C-RAF pS259", "construct": "11mer (+5H)", "glue": "WQN", "glue_name": "Glue 78", "prot_ch": "A", "pep_ch": "P", "lig_ch": "A", "pser_seq": 259, "alt_copies": []},
    {"pdb": "31UL", "group": "CRAF_series", "client": "C-RAF pS259", "construct": "12mer (+6M)", "glue": "WPN", "glue_name": "Glue 22", "prot_ch": "A", "pep_ch": "P", "lig_ch": "A", "pser_seq": 259, "alt_copies": [("K", "R", "K")]},
    {"pdb": "31UQ", "group": "CRAF_series", "client": "C-RAF pS259", "construct": "13mer (+7V)", "glue": "WPN", "glue_name": "Glue 22", "prot_ch": "K", "pep_ch": "U", "lig_ch": "K", "pser_seq": 259, "alt_copies": [("A", "H", "A")]},
    {"pdb": "31UR", "group": "CRAF_series", "client": "C-RAF pS259", "construct": "13mer (+7V)", "glue": "WQN", "glue_name": "Glue 78", "prot_ch": "A", "pep_ch": "P", "lig_ch": "A", "pser_seq": 259, "alt_copies": []},
    {"pdb": "31US", "group": "CRAF_series", "client": "C-RAF pS259", "construct": "14mer (+8S)", "glue": "WPN", "glue_name": "Glue 22", "prot_ch": "A", "pep_ch": "P", "lig_ch": "A", "pser_seq": 259, "alt_copies": []},
    {"pdb": "31UT", "group": "CRAF_series", "client": "C-RAF pS259", "construct": "14mer (+8S)", "glue": "WQN", "glue_name": "Glue 78", "prot_ch": "A", "pep_ch": "P", "lig_ch": "A", "pser_seq": 259, "alt_copies": []},
    # Direct C-RAF alanine-scan mutants (2 structures)
    {"pdb": "31UV", "group": "CRAF_mutant", "client": "C-RAF T260A", "construct": "14mer T260A (+1A)", "glue": "WPN", "glue_name": "Glue 22", "prot_ch": "A", "pep_ch": "P", "lig_ch": "A", "pser_seq": 259, "alt_copies": []},
    {"pdb": "31UX", "group": "CRAF_mutant", "client": "C-RAF M265A", "construct": "14mer M265A (+6A)", "glue": "WPN", "glue_name": "Glue 22", "prot_ch": "A", "pep_ch": "I", "lig_ch": "A", "pser_seq": 259, "alt_copies": [("K", "U", "K")]},
    # Cross-client human interactome selectivity panel (6 structures)
    {"pdb": "31UZ", "group": "Cross_client", "client": "ARHG2 pS887", "construct": "ARHG2 pS887", "glue": "WPN", "glue_name": "Glue 22", "prot_ch": "A", "pep_ch": "P", "lig_ch": "A", "pser_seq": 887, "alt_copies": []},
    {"pdb": "31VC", "group": "Cross_client", "client": "KC1A pS218", "construct": "KC1A pS218", "glue": "WPN", "glue_name": "Glue 22", "prot_ch": "A", "pep_ch": "P", "lig_ch": "A", "pser_seq": 218, "alt_copies": []},
    {"pdb": "31VD", "group": "Cross_client", "client": "p65 pS45", "construct": "p65 pS45", "glue": "WPN", "glue_name": "Glue 22", "prot_ch": "A", "pep_ch": "P", "lig_ch": "A", "pser_seq": 45, "alt_copies": []},
    {"pdb": "31VE", "group": "Cross_client", "client": "H3.1 pS29", "construct": "H3.1 pS29", "glue": "WPN", "glue_name": "Glue 22", "prot_ch": "A", "pep_ch": "P", "lig_ch": "A", "pser_seq": 29, "alt_copies": []},
    {"pdb": "31VF", "group": "Cross_client", "client": "H3.1 pS29", "construct": "H3.1 pS29", "glue": "WQN", "glue_name": "Glue 78", "prot_ch": "A", "pep_ch": "P", "lig_ch": "A", "pser_seq": 29, "alt_copies": []},
    {"pdb": "31VG", "group": "Cross_client", "client": "TAZ pS89", "construct": "TAZ pS89", "glue": "WQN", "glue_name": "Glue 78", "prot_ch": "A", "pep_ch": "P", "lig_ch": "A", "pser_seq": 89, "alt_copies": []},
    # Reference controls (2 structures)
    {"pdb": "4IHL", "group": "Control", "client": "C-RAF pS259 (14-3-3zeta)", "construct": "Diphospho pS259 site", "glue": "1F5", "glue_name": "Cotylenin A", "prot_ch": "A", "pep_ch": "P", "lig_ch": "A", "pser_seq": 259, "pep_seq_range": (254, 267), "alt_copies": []},
    {"pdb": "3IQJ", "group": "Control", "client": "C-RAF pS259 (Apo)", "construct": "10mer binary apo", "glue": "NONE", "glue_name": "Apo (no glue)", "prot_ch": "A", "pep_ch": "P", "lig_ch": "", "pser_seq": 259, "alt_copies": []},
]

# ClinVar-verified human pathogenic / likely pathogenic RAF1 Noonan/RASopathy alleles
# Verified live via NCBI ClinVar API (NM_002880.4)
RASOPATHY_ALLELES: list[dict[str, Any]] = [
    {"allele": "p.Arg256Ser", "pos": 256, "rel_pos": -3, "wt_res": "ARG", "clinvar_vcv": "VCV000040599.20", "classification": "Likely pathogenic (reviewed by expert panel)", "syndrome": "Noonan syndrome", "pmid": "17603483"},
    {"allele": "p.Ser257Leu", "pos": 257, "rel_pos": -2, "wt_res": "SER", "clinvar_vcv": "VCV000013957.125", "classification": "Pathogenic (reviewed by expert panel)", "syndrome": "Noonan syndrome 5", "pmid": "17603483"},
    {"allele": "p.Ser257Pro", "pos": 257, "rel_pos": -2, "wt_res": "SER", "clinvar_vcv": "VCV000040600.12", "classification": "Likely pathogenic (reviewed by expert panel)", "syndrome": "Noonan syndrome", "pmid": "17603483"},
    {"allele": "p.Thr258Arg", "pos": 258, "rel_pos": -1, "wt_res": "THR", "clinvar_vcv": "VCV000801936.1", "classification": "Likely pathogenic (criteria provided, single submitter)", "syndrome": "LEOPARD syndrome 2", "pmid": "20301557"},
    {"allele": "p.Ser259Thr", "pos": 259, "rel_pos": 0, "wt_res": "SEP", "clinvar_vcv": "VCV000040601.30", "classification": "Pathogenic (reviewed by expert panel)", "syndrome": "Noonan syndrome", "pmid": "17603483"},
    {"allele": "p.Ser259Ala", "pos": 259, "rel_pos": 0, "wt_res": "SEP", "clinvar_vcv": "VCV000504514.10", "classification": "Pathogenic (reviewed by expert panel)", "syndrome": "RASopathy", "pmid": "17603483"},
    {"allele": "p.Ser259Phe", "pos": 259, "rel_pos": 0, "wt_res": "SEP", "clinvar_vcv": "VCV000040603.16", "classification": "Pathogenic (criteria provided, multiple submitters, no conflicts)", "syndrome": "RASopathy", "pmid": "17603483"},
    {"allele": "p.Thr260Pro", "pos": 260, "rel_pos": 1, "wt_res": "THR", "clinvar_vcv": "VCV000426303.11", "classification": "Pathogenic (criteria provided, multiple submitters, no conflicts)", "syndrome": "RASopathy", "pmid": "17603483"},
    {"allele": "p.Thr260Lys", "pos": 260, "rel_pos": 1, "wt_res": "THR", "clinvar_vcv": "VCV000639302.8", "classification": "Pathogenic/Likely pathogenic (criteria provided, multiple submitters, no conflicts)", "syndrome": "RASopathy", "pmid": "17603483"},
    {"allele": "p.Pro261Ser", "pos": 261, "rel_pos": 2, "wt_res": "PRO", "clinvar_vcv": "VCV000013958.37", "classification": "Pathogenic (reviewed by expert panel)", "syndrome": "Noonan syndrome 5", "pmid": "17603483"},
    {"allele": "p.Pro261Ala", "pos": 261, "rel_pos": 2, "wt_res": "PRO", "clinvar_vcv": "VCV000040605.22", "classification": "Pathogenic/Likely pathogenic (criteria provided, multiple submitters, no conflicts)", "syndrome": "Noonan syndrome", "pmid": "17603483"},
    {"allele": "p.Pro261Leu", "pos": 261, "rel_pos": 2, "wt_res": "PRO", "clinvar_vcv": "VCV000120246.18", "classification": "Pathogenic/Likely pathogenic (criteria provided, multiple submitters, no conflicts)", "syndrome": "Noonan syndrome 5", "pmid": "17603483"},
    {"allele": "p.Pro261Thr", "pos": 261, "rel_pos": 2, "wt_res": "PRO", "clinvar_vcv": "VCV000040604.21", "classification": "Pathogenic/Likely pathogenic (criteria provided, multiple submitters, no conflicts)", "syndrome": "Noonan syndrome", "pmid": "17603483"},
    {"allele": "p.Pro261His", "pos": 261, "rel_pos": 2, "wt_res": "PRO", "clinvar_vcv": "VCV001760795.6", "classification": "Pathogenic/Likely pathogenic (criteria provided, multiple submitters, no conflicts)", "syndrome": "RASopathy", "pmid": "17603482"},
    {"allele": "p.Asn262Lys", "pos": 262, "rel_pos": 3, "wt_res": "ASN", "clinvar_vcv": "VCV002883997.4", "classification": "Pathogenic (criteria provided, multiple submitters, no conflicts)", "syndrome": "RASopathy", "pmid": "34411415"},
    {"allele": "p.Asn262Asp", "pos": 262, "rel_pos": 3, "wt_res": "ASN", "clinvar_vcv": "VCV003429947.4", "classification": "Likely pathogenic (criteria provided, multiple submitters, no conflicts)", "syndrome": "RASopathy", "pmid": "17603483"},
    {"allele": "p.Val263Gly", "pos": 263, "rel_pos": 4, "wt_res": "VAL", "clinvar_vcv": "VCV000040607.21", "classification": "Likely pathogenic (reviewed by expert panel)", "syndrome": "Noonan syndrome", "pmid": "17603482"},
    {"allele": "p.Val263Ala", "pos": 263, "rel_pos": 4, "wt_res": "VAL", "clinvar_vcv": "VCV000040608.22", "classification": "Pathogenic/Likely pathogenic (criteria provided, multiple submitters, no conflicts)", "syndrome": "RASopathy", "pmid": "17603482"},
    {"allele": "p.Val263Asp", "pos": 263, "rel_pos": 4, "wt_res": "VAL", "clinvar_vcv": "VCV000496189.7", "classification": "Pathogenic/Likely pathogenic (criteria provided, multiple submitters, no conflicts)", "syndrome": "Noonan syndrome 3", "pmid": "17603482"},
    {"allele": "p.Leu613Val", "pos": 613, "rel_pos": 354, "wt_res": "LEU", "clinvar_vcv": "VCV000013960.32", "classification": "Pathogenic (reviewed by expert panel)", "syndrome": "Noonan syndrome 5", "pmid": "17603483"},
]

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "SEP": "pS", "TPO": "pT", "CSO": "C*",
}

# Atom-symmetry equivalence swaps for minimal ligand RMSD on symmetric phenyl/sulfonyl/piperidine atoms
WPN_SYM_SWAPS = [
    {},
    {"C8": "C12", "C12": "C8", "C9": "C11", "C11": "C9"},
    {"O2": "O3", "O3": "O2"},
    {"C5": "C14", "C14": "C5", "C6": "C13", "C13": "C6"},
]
WQN_SYM_SWAPS = [
    {},
    {"C8": "C12", "C12": "C8", "C9": "C11", "C11": "C9"},
    {"O2": "O3", "O3": "O2"},
    {"C3": "C5", "C5": "C3"},
]


@dataclass
class AtomRec:
    group_pdb: str
    chain: str
    comp: str
    seq: int
    label_seq: int | None
    ins_code: str
    atom_name: str
    element: str
    altloc: str
    occ: float
    bfactor: float
    xyz: np.ndarray


def download_cif(pdb_id: str) -> Path:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    path = CACHE_DIR / f"{pdb_id.upper()}.cif"
    if path.exists() and path.stat().st_size > 1000:
        return path
    ctx = ssl.create_default_context(cafile=certifi.where())
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.cif"
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, context=ctx, timeout=30) as resp:
                path.write_bytes(resp.read())
            time.sleep(0.15)
            return path
        except Exception:
            if attempt == 3:
                raise
            time.sleep(1.5 * (attempt + 1))
    return path


def parse_cif_metadata(lines: list[str]) -> dict[str, Any]:
    meta: dict[str, Any] = {
        "resolution_A": None,
        "r_work": None,
        "r_free": None,
        "space_group": "",
        "release_date": "",
    }
    for line in lines:
        s = line.strip()
        if s.startswith("_refine.ls_d_res_high "):
            val = s.split(None, 1)[1].strip("'\"")
            if val not in (".", "?"):
                meta["resolution_A"] = float(val)
        elif s.startswith("_reflns.d_resolution_high ") and meta["resolution_A"] is None:
            val = s.split(None, 1)[1].strip("'\"")
            if val not in (".", "?"):
                meta["resolution_A"] = float(val)
        elif s.startswith("_refine.ls_R_factor_R_work "):
            val = s.split(None, 1)[1].strip("'\"")
            if val not in (".", "?"):
                meta["r_work"] = float(val)
        elif s.startswith("_refine.ls_R_factor_R_free "):
            val = s.split(None, 1)[1].strip("'\"")
            if val not in (".", "?"):
                meta["r_free"] = float(val)
        elif s.startswith("_symmetry.space_group_name_H-M "):
            meta["space_group"] = s.split(None, 1)[1].strip("'\" ")
    return meta


def parse_struct_conn(lines: list[str]) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    n = len(lines)
    i = 0
    while i < n:
        s = lines[i].strip()
        if s == "loop_" and i + 1 < n and lines[i + 1].strip().startswith("_struct_conn."):
            j = i + 1
            cols = []
            while j < n and lines[j].strip().startswith("_struct_conn."):
                cols.append(lines[j].strip())
                j += 1
            buf: list[str] = []
            while j < n:
                ls = lines[j].strip()
                if not ls or ls.startswith("#") or ls.startswith("_") or ls == "loop_" or ls.startswith("data_"):
                    break
                if ls.startswith(";"):
                    j += 1
                    while j < n and not lines[j].startswith(";"):
                        j += 1
                    j += 1
                    continue
                buf.extend(shlex.split(ls, posix=True))
                while len(buf) >= len(cols):
                    rows.append(dict(zip(cols, buf[:len(cols)])))
                    buf = buf[len(cols):]
                j += 1
            break
        elif s.startswith("_struct_conn.") and len(s.split()) >= 2:
            # Single-record key-value table
            rec: dict[str, str] = {}
            j = i
            while j < n and lines[j].strip().startswith("_struct_conn."):
                parts = shlex.split(lines[j].strip(), posix=True)
                if len(parts) >= 2:
                    rec[parts[0]] = parts[1]
                j += 1
            if rec:
                rows.append(rec)
            break
        i += 1
    return rows


def parse_cif_atoms(path: Path) -> tuple[list[AtomRec], dict[str, Any], list[dict[str, str]]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    meta = parse_cif_metadata(lines)
    conns = parse_struct_conn(lines)

    raw_atoms: list[AtomRec] = []
    zero_occ_dropped = 0
    altloc_codes: set[str] = set()
    ins_codes: set[str] = set()
    cys38_sg_altlocs: list[dict[str, Any]] = []

    n = len(lines)
    i = 0
    while i < n:
        if lines[i].strip() == "loop_" and i + 1 < n and lines[i + 1].strip().startswith("_atom_site."):
            j = i + 1
            cols = []
            while j < n and lines[j].strip().startswith("_atom_site."):
                cols.append(lines[j].strip())
                j += 1
            col_idx = {c: idx for idx, c in enumerate(cols)}
            i_grp = col_idx["_atom_site.group_PDB"]
            i_ch = col_idx["_atom_site.auth_asym_id"]
            i_comp = col_idx["_atom_site.auth_comp_id"]
            i_seq = col_idx["_atom_site.auth_seq_id"]
            i_lseq = col_idx.get("_atom_site.label_seq_id")
            i_ins = col_idx.get("_atom_site.pdbx_PDB_ins_code")
            i_atom = col_idx["_atom_site.auth_atom_id"]
            i_el = col_idx["_atom_site.type_symbol"]
            i_alt = col_idx["_atom_site.label_alt_id"]
            i_occ = col_idx["_atom_site.occupancy"]
            i_b = col_idx["_atom_site.B_iso_or_equiv"]
            i_x = col_idx["_atom_site.Cartn_x"]
            i_y = col_idx["_atom_site.Cartn_y"]
            i_z = col_idx["_atom_site.Cartn_z"]
            i_mod = col_idx.get("_atom_site.pdbx_PDB_model_num")

            k = j
            while k < n:
                ls = lines[k].strip()
                if not ls or ls.startswith("#") or ls.startswith("_") or ls == "loop_":
                    break
                parts = ls.split()
                if len(parts) != len(cols):
                    raise ValueError(f"Malformed atom_site row in {path.name} at line {k+1}")
                if i_mod is not None and parts[i_mod] != "1":
                    k += 1
                    continue
                el = parts[i_el].upper()
                if el in ("H", "D"):
                    k += 1
                    continue
                occ = float(parts[i_occ])
                if occ <= 0.0:
                    zero_occ_dropped += 1
                    k += 1
                    continue
                alt = parts[i_alt]
                if alt not in (".", "?"):
                    altloc_codes.add(alt)
                ins = parts[i_ins] if i_ins is not None else "?"
                if ins not in (".", "?"):
                    ins_codes.add(ins)
                lseq_raw = parts[i_lseq] if i_lseq is not None else "."
                lseq = int(lseq_raw) if lseq_raw.lstrip("-").isdigit() else None
                rec = AtomRec(
                    group_pdb=parts[i_grp],
                    chain=parts[i_ch],
                    comp=parts[i_comp],
                    seq=int(parts[i_seq]),
                    label_seq=lseq,
                    ins_code=ins,
                    atom_name=parts[i_atom].strip("\"'"),
                    element=el,
                    altloc=alt,
                    occ=occ,
                    bfactor=float(parts[i_b]),
                    xyz=np.array([float(parts[i_x]), float(parts[i_y]), float(parts[i_z])], dtype=np.float64),
                )
                if rec.comp == "CYS" and rec.seq == 38 and rec.atom_name == "SG":
                    cys38_sg_altlocs.append({
                        "chain": rec.chain, "alt": rec.altloc, "occ": rec.occ,
                        "B": rec.bfactor, "xyz": rec.xyz.tolist()
                    })
                raw_atoms.append(rec)
                k += 1
            break
        i += 1

    # Primary altloc deduplication per (chain, comp, seq, ins_code, atom_name):
    # Prefer highest occupancy, tie-break '.', '?', 'A', then alphabetical
    grouped: dict[tuple[str, str, int, str, str], list[AtomRec]] = defaultdict(list)
    for a in raw_atoms:
        grouped[(a.chain, a.comp, a.seq, a.ins_code, a.atom_name)].append(a)

    def alt_rank(a: AtomRec) -> tuple[float, int, str]:
        pref = 0 if a.altloc in (".", "?") else (1 if a.altloc == "A" else 2)
        return (-a.occ, pref, a.altloc)

    clean_atoms: list[AtomRec] = []
    altloc_collapsed = 0
    for key, alist in grouped.items():
        alist.sort(key=alt_rank)
        clean_atoms.append(alist[0])
        if len(alist) > 1:
            altloc_collapsed += len(alist) - 1

    meta["zero_occ_dropped"] = zero_occ_dropped
    meta["altloc_codes"] = sorted(altloc_codes)
    meta["altloc_atoms_collapsed"] = altloc_collapsed
    meta["ins_codes"] = sorted(ins_codes)
    meta["cys38_sg_altlocs"] = cys38_sg_altlocs
    return clean_atoms, meta, conns


def fibonacci_sphere_np(n_points: int = 160) -> np.ndarray:
    i = np.arange(n_points, dtype=np.float64)
    golden_angle = math.pi * (3.0 - math.sqrt(5.0))
    y = 1.0 - (i / float(n_points - 1)) * 2.0
    r = np.sqrt(np.maximum(0.0, 1.0 - y * y))
    theta = golden_angle * i
    return np.stack([np.cos(theta) * r, y, np.sin(theta) * r], axis=1)


def compute_sasa_vectorized(
    coords: np.ndarray,
    elements: list[str],
    target_indices: list[int],
    probe_radius: float = 1.40,
    n_points: int = 160,
) -> dict[int, float]:
    """Sampled Shrake-Rupley SASA (A^2) on Fibonacci sphere."""
    if len(target_indices) == 0 or len(coords) == 0:
        return {}
    unit_pts = fibonacci_sphere_np(n_points)  # (N_pts, 3)
    radii = np.array([BONDI_RADII.get(el.upper(), 1.70) + probe_radius for el in elements], dtype=np.float64)
    radii_sq = radii * radii

    out: dict[int, float] = {}
    for idx in target_indices:
        c0 = coords[idx]
        r0 = radii[idx]
        # Neighbor filter
        diff = coords - c0
        dist_sq = np.einsum("ij,ij->i", diff, diff)
        max_r = r0 + radii
        mask = (dist_sq < max_r * max_r)
        mask[idx] = False
        nb_idx = np.nonzero(mask)[0]
        if nb_idx.size == 0:
            out[idx] = float(4.0 * math.pi * r0 * r0)
            continue
        pts = c0 + r0 * unit_pts  # (N_pts, 3)
        nb_coords = coords[nb_idx]  # (M, 3)
        nb_r2 = radii_sq[nb_idx]  # (M,)
        # Pairwise squared distances (N_pts, M)
        d = pts[:, None, :] - nb_coords[None, :, :]
        d2 = np.einsum("ijk,ijk->ij", d, d)
        buried = np.any(d2 < nb_r2[None, :], axis=1)
        exposed_frac = float(np.sum(~buried)) / float(n_points)
        out[idx] = float(4.0 * math.pi * r0 * r0 * exposed_frac)
    return out


def kabsch_align(mobile: np.ndarray, ref: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Return rotation R (3x3), translation t (3,), and RMSD aligning mobile -> ref: aligned = mobile @ R + t."""
    c_mob = mobile.mean(axis=0)
    c_ref = ref.mean(axis=0)
    P = mobile - c_mob
    Q = ref - c_ref
    H = P.T @ Q
    U, S, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, -1.0 if d < 0 else 1.0])
    R = U @ D @ Vt
    t = c_ref - c_mob @ R
    aligned = mobile @ R + t
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - ref) ** 2, axis=1))))
    return R, t, rmsd


def get_ca_map(atoms: list[AtomRec], chain: str, use_label_seq: bool = False) -> dict[int, np.ndarray]:
    out: dict[int, np.ndarray] = {}
    for a in atoms:
        if a.chain == chain and a.atom_name == "CA" and (a.group_pdb == "ATOM" or a.comp in ("SEP", "TPO", "CSO")):
            key = a.label_seq if (use_label_seq and a.label_seq is not None) else a.seq
            if 5 <= key <= 225:
                out[key] = a.xyz
    return out


def extract_complex_atoms(
    atoms: list[AtomRec],
    prot_ch: str,
    pep_ch: str,
    lig_ch: str,
    glue_comp: str,
    pep_seq_range: tuple[int, int] | None = None,
) -> tuple[list[AtomRec], list[AtomRec], list[AtomRec]]:
    prot: list[AtomRec] = []
    pep: list[AtomRec] = []
    lig: list[AtomRec] = []
    for a in atoms:
        if a.chain == prot_ch and (a.group_pdb == "ATOM" or a.comp == "CSO"):
            prot.append(a)
        elif a.chain == pep_ch and (a.group_pdb == "ATOM" or a.comp in ("SEP", "TPO")):
            if pep_seq_range is None or (pep_seq_range[0] <= a.seq <= pep_seq_range[1]):
                pep.append(a)
        elif glue_comp != "NONE" and a.chain == lig_ch and a.comp == glue_comp:
            lig.append(a)
    return prot, pep, lig


def symmetry_min_rmsd(
    lig_coords_aligned: dict[str, np.ndarray],
    ref_coords: dict[str, np.ndarray],
    glue: str,
) -> tuple[float, float]:
    """Compute (raw_atom_name_RMSD, symmetry_corrected_min_RMSD)."""
    common = sorted(set(lig_coords_aligned.keys()) & set(ref_coords.keys()))
    if not common:
        return float("nan"), float("nan")
    raw = float(np.sqrt(np.mean([np.sum((lig_coords_aligned[k] - ref_coords[k]) ** 2) for k in common])))
    swaps = WPN_SYM_SWAPS if glue == "WPN" else (WQN_SYM_SWAPS if glue == "WQN" else [{}])
    # Generate combinations of swaps (up to 8)
    combos: list[dict[str, str]] = [{}]
    for sw in swaps[1:]:
        new_combos = []
        for c in combos:
            new_combos.append(c)
            merged = dict(c)
            merged.update(sw)
            new_combos.append(merged)
        combos = new_combos
    best = raw
    for cmap in combos:
        sq = []
        for k in common:
            rk = cmap.get(k, k)
            if rk in ref_coords:
                sq.append(np.sum((lig_coords_aligned[k] - ref_coords[rk]) ** 2))
        if len(sq) == len(common):
            val = float(np.sqrt(np.mean(sq)))
            if val < best:
                best = val
    return raw, best


def analyze_copy(
    pdb_id: str,
    atoms: list[AtomRec],
    conns: list[dict[str, str]],
    prot_ch: str,
    pep_ch: str,
    lig_ch: str,
    glue: str,
    pser_seq: int,
    pep_seq_range: tuple[int, int] | None = None,
    n_points: int = 160,
) -> dict[str, Any]:
    prot, pep, lig = extract_complex_atoms(atoms, prot_ch, pep_ch, lig_ch, glue, pep_seq_range)

    # Check covalent bond between Cys38.SG and glue.C2
    struct_conn_found = False
    struct_conn_dist = None
    for c in conns:
        if c.get("_struct_conn.conn_type_id") != "covale":
            continue
        p1 = (c.get("_struct_conn.ptnr1_auth_asym_id"), c.get("_struct_conn.ptnr1_auth_comp_id"), c.get("_struct_conn.ptnr1_auth_seq_id"), c.get("_struct_conn.ptnr1_label_atom_id"))
        p2 = (c.get("_struct_conn.ptnr2_auth_asym_id"), c.get("_struct_conn.ptnr2_auth_comp_id"), c.get("_struct_conn.ptnr2_auth_seq_id"), c.get("_struct_conn.ptnr2_label_atom_id"))
        pair_set = {p1, p2}
        ligand_endpoints = {(a.chain, a.comp, str(a.seq), a.atom_name) for a in lig if a.atom_name == "C2"}
        if (prot_ch, "CYS", "38", "SG") in pair_set and pair_set & ligand_endpoints:
            struct_conn_found = True
            dv = c.get("_struct_conn.pdbx_dist_value", "")
            try:
                struct_conn_dist = float(dv)
            except ValueError:
                pass

    # Euclidean distance Cys38.SG <-> glue.C2
    cys38_sg = [a for a in prot if a.comp == "CYS" and a.seq == 38 and a.atom_name == "SG"]
    lig_c2 = [a for a in lig if a.atom_name == "C2"]
    sg_c2_dist = float(np.linalg.norm(cys38_sg[0].xyz - lig_c2[0].xyz)) if (cys38_sg and lig_c2) else None
    cl_absent = not any(a.element == "CL" for a in lig) if glue in {"WPN", "WQN"} else None

    # Peptide residue range & sequence
    pep_res = sorted(set((a.seq, a.comp) for a in pep))
    pep_rel_positions = [s - pser_seq for s, _ in pep_res]
    pep_seq_str = "".join(AA3_TO_1.get(c, "X") for _, c in pep_res)
    max_cterm_pos = max(pep_rel_positions) if pep_rel_positions else None
    min_nterm_pos = min(pep_rel_positions) if pep_rel_positions else None

    # SASA calculations
    # 1. Binary PPI BSA (protein + peptide without glue)
    prot_coords = np.array([a.xyz for a in prot], dtype=np.float64)
    prot_els = [a.element for a in prot]
    pep_coords = np.array([a.xyz for a in pep], dtype=np.float64)
    pep_els = [a.element for a in pep]

    # Compute peptide SASA alone vs in binary (prot+pep) vs in ternary (prot+pep+lig)
    sasa_pep_alone_map = compute_sasa_vectorized(pep_coords, pep_els, list(range(len(pep))), n_points=n_points)
    sasa_pep_alone = sum(sasa_pep_alone_map.values())

    bin_coords = np.vstack([prot_coords, pep_coords])
    bin_els = prot_els + pep_els
    pep_offset_bin = len(prot)
    sasa_pep_bin_map = compute_sasa_vectorized(
        bin_coords, bin_els, list(range(pep_offset_bin, pep_offset_bin + len(pep))), n_points=n_points
    )
    sasa_pep_bin = sum(sasa_pep_bin_map.values())
    pep_bsa_by_1433 = sasa_pep_alone - sasa_pep_bin

    # Compute ligand SASA metrics (if ligand present)
    lig_metrics: dict[str, Any] = {
        "lig_heavy_atoms": len(lig),
        "cl_eliminated": cl_absent,
        "struct_conn_covale": struct_conn_found,
        "struct_conn_dist_A": round(struct_conn_dist, 3) if struct_conn_dist is not None else None,
        "sg_c2_dist_A": round(sg_c2_dist, 3) if sg_c2_dist is not None else None,
        "sasa_lig_free_A2": None,
        "sasa_lig_with_1433_A2": None,
        "sasa_lig_with_pep_A2": None,
        "sasa_lig_ternary_A2": None,
        "bsa_glue_1433_A2": None,
        "bsa_glue_peptide_A2": None,
        "bsa_glue_pep_marginal_A2": None,
        "bsa_ternary_A2": None,
        "pct_lig_buried": None,
        "pep_sasa_buried_by_glue_A2": None,
        "glue_pep_contacts_4p5A": 0,
        "glue_pep_min_dist_A": None,
        "per_atom_lig_sasa_free": {},
        "per_atom_lig_sasa_ternary": {},
        "per_atom_lig_sasa_with_1433": {},
    }

    sasa_pep_tern_map = dict(sasa_pep_bin_map)
    if lig:
        lig_coords = np.array([a.xyz for a in lig], dtype=np.float64)
        lig_els = [a.element for a in lig]
        n_lig = len(lig)

        # Free ligand
        s_free = compute_sasa_vectorized(lig_coords, lig_els, list(range(n_lig)), n_points=n_points)
        # Ligand + 14-3-3 alone
        p_l_coords = np.vstack([prot_coords, lig_coords])
        p_l_els = prot_els + lig_els
        s_prot = compute_sasa_vectorized(p_l_coords, p_l_els, list(range(len(prot), len(prot) + n_lig)), n_points=n_points)
        # Ligand + peptide alone
        pep_l_coords = np.vstack([pep_coords, lig_coords])
        pep_l_els = pep_els + lig_els
        s_pep = compute_sasa_vectorized(pep_l_coords, pep_l_els, list(range(len(pep), len(pep) + n_lig)), n_points=n_points)
        # Full ternary: prot + pep + lig
        tern_coords = np.vstack([prot_coords, pep_coords, lig_coords])
        tern_els = prot_els + pep_els + lig_els
        lig_off = len(prot) + len(pep)
        s_tern = compute_sasa_vectorized(tern_coords, tern_els, list(range(lig_off, lig_off + n_lig)), n_points=n_points)
        sasa_pep_tern_map = compute_sasa_vectorized(
            tern_coords, tern_els, list(range(pep_offset_bin, pep_offset_bin + len(pep))), n_points=n_points
        )

        tot_free = sum(s_free.values())
        tot_prot = sum(s_prot.values())
        tot_pep = sum(s_pep.values())
        tot_tern = sum(s_tern.values())
        bsa_1433 = tot_free - tot_prot
        bsa_pep = tot_free - tot_pep
        bsa_pep_marg = tot_prot - tot_tern
        bsa_tern = tot_free - tot_tern
        pct_buried = 100.0 * bsa_tern / tot_free if tot_free > 0 else 0.0
        pep_buried_by_glue = sasa_pep_bin - sum(sasa_pep_tern_map.values())

        # Glue-peptide heavy-atom contacts <= 4.5 A
        dmat = np.linalg.norm(lig_coords[:, None, :] - pep_coords[None, :, :], axis=2)
        n_contacts = int(np.sum(dmat <= 4.5))
        min_d = float(np.min(dmat))

        lig_metrics.update({
            "sasa_lig_free_A2": round(tot_free, 2),
            "sasa_lig_with_1433_A2": round(tot_prot, 2),
            "sasa_lig_with_pep_A2": round(tot_pep, 2),
            "sasa_lig_ternary_A2": round(tot_tern, 2),
            "bsa_glue_1433_A2": round(bsa_1433, 2),
            "bsa_glue_peptide_A2": round(bsa_pep, 2),
            "bsa_glue_pep_marginal_A2": round(bsa_pep_marg, 2),
            "bsa_ternary_A2": round(bsa_tern, 2),
            "pct_lig_buried": round(pct_buried, 2),
            "pep_sasa_buried_by_glue_A2": round(pep_buried_by_glue, 2),
            "glue_pep_contacts_4p5A": n_contacts,
            "glue_pep_min_dist_A": round(min_d, 2),
            "per_atom_lig_sasa_free": {lig[i].atom_name: round(s_free[i], 3) for i in range(n_lig)},
            "per_atom_lig_sasa_with_1433": {lig[i].atom_name: round(s_prot[len(prot) + i], 3) for i in range(n_lig)},
            "per_atom_lig_sasa_ternary": {lig[i].atom_name: round(s_tern[lig_off + i], 3) for i in range(n_lig)},
        })

    # Per-residue peptide contacts & ΔSASA
    per_res_rows = []
    res_indices: dict[tuple[int, str], list[int]] = defaultdict(list)
    for idx, a in enumerate(pep):
        res_indices[(a.seq, a.comp)].append(idx)

    for (seq, comp), idxs in sorted(res_indices.items()):
        rel = seq - pser_seq
        s_alone = sum(sasa_pep_alone_map[i] for i in idxs)
        s_bin = sum(sasa_pep_bin_map[pep_offset_bin + i] for i in idxs)
        s_tern = sum(sasa_pep_tern_map[pep_offset_bin + i] for i in idxs)
        dsasa_by_1433 = s_alone - s_bin
        dsasa_by_glue = s_bin - s_tern
        if lig:
            rc = pep_coords[idxs]
            dm = np.linalg.norm(lig_coords[:, None, :] - rc[None, :, :], axis=2)
            cnt_45 = int(np.sum(dm <= 4.5))
            min_d_res = float(np.min(dm))
            nearest_lig_idx, nearest_res_local = np.unravel_index(int(np.argmin(dm)), dm.shape)
            nearest_lig_atom = lig[int(nearest_lig_idx)].atom_name
            nearest_pep_atom = pep[idxs[int(nearest_res_local)]].atom_name
        else:
            cnt_45 = 0
            min_d_res = None
            nearest_lig_atom = ""
            nearest_pep_atom = ""
        per_res_rows.append({
            "pdb_id": pdb_id,
            "prot_chain": prot_ch,
            "pep_chain": pep_ch,
            "glue": glue,
            "res_seq": seq,
            "rel_pos": rel,
            "res_name": comp,
            "res_1": AA3_TO_1.get(comp, "X"),
            "n_heavy_atoms": len(idxs),
            "sasa_alone_A2": round(s_alone, 2),
            "sasa_binary_A2": round(s_bin, 2),
            "sasa_ternary_A2": round(s_tern, 2),
            "dsasa_by_1433_A2": round(dsasa_by_1433, 2),
            "dsasa_by_glue_A2": round(dsasa_by_glue, 2),
            "contacts_glue_4p5A": cnt_45,
            "min_dist_glue_A": round(min_d_res, 2) if min_d_res is not None else "",
            "nearest_glue_atom": nearest_lig_atom,
            "nearest_pep_atom": nearest_pep_atom,
        })

    return {
        "prot_atoms": prot,
        "pep_atoms": pep,
        "lig_atoms": lig,
        "pep_resolved_n": len(pep_res),
        "pep_seq_resolved": pep_seq_str,
        "pep_min_rel_pos": min_nterm_pos,
        "pep_max_rel_pos": max_cterm_pos,
        "pep_sasa_alone_A2": round(sasa_pep_alone, 2),
        "pep_bsa_by_1433_A2": round(pep_bsa_by_1433, 2),
        "lig_metrics": lig_metrics,
        "per_res_rows": per_res_rows,
    }


def compute_atom_matched_mutant_comparison(
    wt_prot: list[AtomRec],
    wt_pep: list[AtomRec],
    wt_lig: list[AtomRec],
    mut_prot: list[AtomRec],
    mut_pep: list[AtomRec],
    mut_lig: list[AtomRec],
    label: str,
    n_points: int = 160,
) -> dict[str, Any]:
    """Separate side-chain truncation/disorder from conformational rearrangement
    by computing BSA on strictly atom-matched shared peptide residues & atoms."""
    wt_keys = {(a.seq, a.atom_name) for a in wt_pep}
    mut_keys = {(a.seq, a.atom_name) for a in mut_pep}
    shared_atom_keys = wt_keys & mut_keys
    shared_res_seqs = sorted({a.seq for a in wt_pep} & {a.seq for a in mut_pep})

    def bsa_subset(prot: list[AtomRec], pep_sub: list[AtomRec], lig: list[AtomRec]) -> dict[str, float]:
        lc = np.array([a.xyz for a in lig], dtype=np.float64)
        le = [a.element for a in lig]
        pc = np.array([a.xyz for a in prot], dtype=np.float64)
        pe = [a.element for a in prot]
        qc = np.array([a.xyz for a in pep_sub], dtype=np.float64)
        qe = [a.element for a in pep_sub]
        s_free = sum(compute_sasa_vectorized(lc, le, list(range(len(lig))), n_points=n_points).values())
        s_pep = sum(compute_sasa_vectorized(np.vstack([qc, lc]), qe + le, list(range(len(pep_sub), len(pep_sub) + len(lig))), n_points=n_points).values())
        s_prot = sum(compute_sasa_vectorized(np.vstack([pc, lc]), pe + le, list(range(len(prot), len(prot) + len(lig))), n_points=n_points).values())
        s_tern = sum(compute_sasa_vectorized(np.vstack([pc, qc, lc]), pe + qe + le, list(range(len(prot) + len(pep_sub), len(prot) + len(pep_sub) + len(lig))), n_points=n_points).values())
        return {
            "bsa_glue_peptide_A2": round(s_free - s_pep, 2),
            "bsa_glue_pep_marginal_A2": round(s_prot - s_tern, 2),
            "bsa_ternary_A2": round(s_free - s_tern, 2),
        }

    wt_matched_atoms = [a for a in wt_pep if (a.seq, a.atom_name) in shared_atom_keys]
    mut_matched_atoms = [a for a in mut_pep if (a.seq, a.atom_name) in shared_atom_keys]
    wt_shared_res = [a for a in wt_pep if a.seq in shared_res_seqs]
    mut_shared_res = [a for a in mut_pep if a.seq in shared_res_seqs]

    return {
        "comparison": label,
        "shared_residue_range": [min(shared_res_seqs), max(shared_res_seqs)],
        "n_shared_residues": len(shared_res_seqs),
        "n_shared_atoms": len(shared_atom_keys),
        "wt_full": bsa_subset(wt_prot, wt_pep, wt_lig),
        "mut_full": bsa_subset(mut_prot, mut_pep, mut_lig),
        "wt_shared_residues_full_sidechains": bsa_subset(wt_prot, wt_shared_res, wt_lig),
        "mut_shared_residues_full_sidechains": bsa_subset(mut_prot, mut_shared_res, mut_lig),
        "wt_strict_atom_matched": bsa_subset(wt_prot, wt_matched_atoms, wt_lig),
        "mut_strict_atom_matched": bsa_subset(mut_prot, mut_matched_atoms, mut_lig),
    }


def main() -> None:
    print("Downloading / loading 19 RCSB mmCIF structures...")
    parsed: dict[str, tuple[list[AtomRec], dict[str, Any], list[dict[str, str]]]] = {}
    for entry in STRUCTURE_PANEL:
        pdb = entry["pdb"]
        cif_path = download_cif(pdb)
        parsed[pdb] = parse_cif_atoms(cif_path)

    # Reference Kabsch frames: 31US (WT 14mer + WPN) and 31UT (WT 14mer + WQN)
    ref_ca_wpn = get_ca_map(parsed["31US"][0], "A")
    ref_ca_wqn = get_ca_map(parsed["31UT"][0], "A")
    _, _, ref_lig_wpn_atoms = extract_complex_atoms(parsed["31US"][0], "A", "P", "A", "WPN")
    _, _, ref_lig_wqn_atoms = extract_complex_atoms(parsed["31UT"][0], "A", "P", "A", "WQN")
    ref_lig_wpn_coords = {a.atom_name: a.xyz for a in ref_lig_wpn_atoms}
    ref_lig_wqn_coords = {a.atom_name: a.xyz for a in ref_lig_wqn_atoms}

    summary_rows: list[dict[str, Any]] = []
    all_contact_rows: list[dict[str, Any]] = []
    primary_results: dict[str, dict[str, Any]] = {}
    ncs_audit: list[dict[str, Any]] = []
    parser_hygiene: dict[str, Any] = {}
    covalent_audit: list[dict[str, Any]] = []

    for entry in STRUCTURE_PANEL:
        pdb = entry["pdb"]
        atoms, meta, conns = parsed[pdb]
        parser_hygiene[pdb] = {
            "resolution_A": meta["resolution_A"],
            "r_work": meta["r_work"],
            "r_free": meta["r_free"],
            "space_group": meta["space_group"],
            "zero_occ_dropped": meta["zero_occ_dropped"],
            "altloc_codes": meta["altloc_codes"],
            "altloc_atoms_collapsed": meta["altloc_atoms_collapsed"],
            "ins_codes": meta["ins_codes"],
            "cys38_sg_altlocs_n": len(meta["cys38_sg_altlocs"]),
        }

        res = analyze_copy(
            pdb, atoms, conns,
            entry["prot_ch"], entry["pep_ch"], entry["lig_ch"],
            entry["glue"], entry["pser_seq"], entry.get("pep_seq_range"), n_points=160,
        )
        primary_results[pdb] = res

        # Ligand RMSD after Kabsch alignment on conserved 14-3-3sigma CA (5..225)
        raw_rmsd = None
        sym_rmsd = None
        ca_rmsd = None
        if entry["glue"] in ("WPN", "WQN"):
            ref_ca = ref_ca_wpn if entry["glue"] == "WPN" else ref_ca_wqn
            ref_lig = ref_lig_wpn_coords if entry["glue"] == "WPN" else ref_lig_wqn_coords
            mob_ca = get_ca_map(atoms, entry["prot_ch"])
            shared_res = sorted(set(ref_ca.keys()) & set(mob_ca.keys()))
            mob_arr = np.array([mob_ca[r] for r in shared_res], dtype=np.float64)
            ref_arr = np.array([ref_ca[r] for r in shared_res], dtype=np.float64)
            R, t, ca_rmsd = kabsch_align(mob_arr, ref_arr)
            aligned_lig = {a.atom_name: a.xyz @ R + t for a in res["lig_atoms"]}
            raw_rmsd, sym_rmsd = symmetry_min_rmsd(aligned_lig, ref_lig, entry["glue"])

        lm = res["lig_metrics"]
        covalent_audit.append({
            "pdb_id": pdb,
            "glue": entry["glue"],
            "prot_chain": entry["prot_ch"],
            "lig_heavy_atoms": lm["lig_heavy_atoms"],
            "cl_eliminated": lm["cl_eliminated"],
            "struct_conn_covale": lm["struct_conn_covale"],
            "struct_conn_dist_A": lm["struct_conn_dist_A"],
            "sg_c2_dist_A": lm["sg_c2_dist_A"],
        })

        summary_rows.append({
            "pdb_id": pdb,
            "group": entry["group"],
            "client": entry["client"],
            "construct": entry["construct"],
            "glue": entry["glue"],
            "glue_name": entry["glue_name"],
            "resolution_A": meta["resolution_A"],
            "r_free": meta["r_free"],
            "prot_chain": entry["prot_ch"],
            "pep_chain": entry["pep_ch"],
            "pep_resolved_n": res["pep_resolved_n"],
            "pep_min_rel_pos": res["pep_min_rel_pos"],
            "pep_max_rel_pos": res["pep_max_rel_pos"],
            "pep_seq_resolved": res["pep_seq_resolved"],
            "lig_heavy_atoms": lm["lig_heavy_atoms"],
            "cl_eliminated": lm["cl_eliminated"],
            "struct_conn_covale": lm["struct_conn_covale"],
            "sg_c2_dist_A": lm["sg_c2_dist_A"] if lm["sg_c2_dist_A"] is not None else "",
            "sasa_lig_free_A2": lm["sasa_lig_free_A2"] if lm["sasa_lig_free_A2"] is not None else "",
            "sasa_lig_ternary_A2": lm["sasa_lig_ternary_A2"] if lm["sasa_lig_ternary_A2"] is not None else "",
            "bsa_glue_1433_A2": lm["bsa_glue_1433_A2"] if lm["bsa_glue_1433_A2"] is not None else "",
            "bsa_glue_peptide_A2": lm["bsa_glue_peptide_A2"] if lm["bsa_glue_peptide_A2"] is not None else "",
            "bsa_glue_pep_marginal_A2": lm["bsa_glue_pep_marginal_A2"] if lm["bsa_glue_pep_marginal_A2"] is not None else "",
            "bsa_ternary_A2": lm["bsa_ternary_A2"] if lm["bsa_ternary_A2"] is not None else "",
            "pct_lig_buried": lm["pct_lig_buried"] if lm["pct_lig_buried"] is not None else "",
            "pep_bsa_by_1433_A2": res["pep_bsa_by_1433_A2"],
            "pep_sasa_buried_by_glue_A2": lm["pep_sasa_buried_by_glue_A2"] if lm["pep_sasa_buried_by_glue_A2"] is not None else "",
            "glue_pep_contacts_4p5A": lm["glue_pep_contacts_4p5A"],
            "glue_pep_min_dist_A": lm["glue_pep_min_dist_A"] if lm["glue_pep_min_dist_A"] is not None else "",
            "ca_rmsd_vs_ref_A": round(ca_rmsd, 3) if ca_rmsd is not None else "",
            "lig_rmsd_raw_A": round(raw_rmsd, 3) if raw_rmsd is not None else "",
            "lig_rmsd_sym_A": round(sym_rmsd, 3) if sym_rmsd is not None else "",
        })

        for rr in res["per_res_rows"]:
            rr_full = dict(rr)
            rr_full["group"] = entry["group"]
            rr_full["client"] = entry["client"]
            rr_full["construct"] = entry["construct"]
            all_contact_rows.append(rr_full)

        # NCS / second-copy audit for multi-copy ASUs
        for (ap, aq, al) in entry.get("alt_copies", []):
            alt_res = analyze_copy(
                pdb, atoms, conns, ap, aq, al, entry["glue"], entry["pser_seq"], None, n_points=160
            )
            alm = alt_res["lig_metrics"]
            ncs_audit.append({
                "pdb_id": pdb,
                "construct": entry["construct"],
                "primary_chains": f"{entry['prot_ch']}+{entry['pep_ch']}",
                "alt_chains": f"{ap}+{aq}",
                "primary_pep_max_rel": res["pep_max_rel_pos"],
                "alt_pep_max_rel": alt_res["pep_max_rel_pos"],
                "primary_bsa_ternary_A2": lm["bsa_ternary_A2"],
                "alt_bsa_ternary_A2": alm["bsa_ternary_A2"],
                "delta_bsa_ternary_A2": round(alm["bsa_ternary_A2"] - lm["bsa_ternary_A2"], 2),
                "primary_bsa_glue_pep_A2": lm["bsa_glue_peptide_A2"],
                "alt_bsa_glue_pep_A2": alm["bsa_glue_peptide_A2"],
                "delta_bsa_glue_pep_A2": round(alm["bsa_glue_peptide_A2"] - lm["bsa_glue_peptide_A2"], 2),
                "alt_contacts_4p5A": alm["glue_pep_contacts_4p5A"],
                "alt_sg_c2_dist_A": alm["sg_c2_dist_A"],
            })

    # Also audit 4IHL second site (Chain B + pS233 230..237 + B:1F5) as sensitivity note
    res_4ihl_ps233 = analyze_copy(
        "4IHL", parsed["4IHL"][0], parsed["4IHL"][2], "B", "P", "B", "1F5", 233, (230, 238), n_points=160
    )

    # Full 6-metric 160- vs 960-point Fibonacci convergence audit on 31US, 31UT, 31VC
    print("Running 160- vs 960-point 6-metric SASA convergence audit...")
    convergence_audit: dict[str, Any] = {}
    all_area_deltas: list[float] = []
    all_pct_deltas: list[float] = []
    for pdb_chk, prot_c, pep_c, lig_c, g_c, ps in [
        ("31US", "A", "P", "A", "WPN", 259),
        ("31UT", "A", "P", "A", "WQN", 259),
        ("31VC", "A", "P", "A", "WPN", 218),
    ]:
        r160 = primary_results[pdb_chk]["lig_metrics"]
        r960 = analyze_copy(pdb_chk, parsed[pdb_chk][0], parsed[pdb_chk][2], prot_c, pep_c, lig_c, g_c, ps, None, n_points=960)["lig_metrics"]
        metrics = [
            "sasa_lig_free_A2", "sasa_lig_ternary_A2", "bsa_ternary_A2",
            "bsa_glue_1433_A2", "bsa_glue_peptide_A2", "pct_lig_buried",
        ]
        per_m = {}
        for m in metrics:
            d = round(r160[m] - r960[m], 3)
            per_m[m] = {"n160": r160[m], "n960": r960[m], "delta_160_minus_960": d, "abs_delta": round(abs(d), 3)}
            if m == "pct_lig_buried":
                all_pct_deltas.append(abs(d))
            else:
                all_area_deltas.append(abs(d))
        convergence_audit[pdb_chk] = per_m
    convergence_summary = {
        "audited_structures": ["31US", "31UT", "31VC"],
        "area_metrics_audited": ["sasa_lig_free_A2", "sasa_lig_ternary_A2", "bsa_ternary_A2", "bsa_glue_1433_A2", "bsa_glue_peptide_A2"],
        "area_abs_delta_min_A2": round(min(all_area_deltas), 3),
        "area_abs_delta_max_A2": round(max(all_area_deltas), 3),
        "pct_buried_abs_delta_min_pp": round(min(all_pct_deltas), 3),
        "pct_buried_abs_delta_max_pp": round(max(all_pct_deltas), 3),
        "details": convergence_audit,
    }

    # Atom-matched mutant comparisons: 31US vs 31UX (M265A) and 31US vs 31UV (T260A)
    print("Computing atom-matched mutant ablations (31US vs 31UX M265A & 31UV T260A)...")
    atom_matched_m265a = compute_atom_matched_mutant_comparison(
        primary_results["31US"]["prot_atoms"], primary_results["31US"]["pep_atoms"], primary_results["31US"]["lig_atoms"],
        primary_results["31UX"]["prot_atoms"], primary_results["31UX"]["pep_atoms"], primary_results["31UX"]["lig_atoms"],
        "31US (WT 14mer) vs 31UX (M265A 14mer)",
    )
    atom_matched_t260a = compute_atom_matched_mutant_comparison(
        primary_results["31US"]["prot_atoms"], primary_results["31US"]["pep_atoms"], primary_results["31US"]["lig_atoms"],
        primary_results["31UV"]["prot_atoms"], primary_results["31UV"]["pep_atoms"], primary_results["31UV"]["lig_atoms"],
        "31US (WT 14mer) vs 31UV (T260A 14mer)",
    )

    # Exit-vector exposure table on WPN (31US vs off-targets 31UZ/31VC/31VD/31VE) and WQN (31UT vs 31VF/31VG)
    exit_rows: list[dict[str, Any]] = []
    wpn_moiety = {
        "C1": "Warhead_carbonyl", "C2": "Warhead_alphaC_Cys38", "O1": "Warhead_carbonyl", "N1": "Warhead_amide",
        "C3": "Linker_CH2", "C4": "Piperidine_core", "C5": "Piperidine_core", "C6": "Piperidine_core",
        "C13": "Piperidine_core", "C14": "Piperidine_core", "N2": "Sulfonamide_N",
        "S1": "Sulfonamide", "O2": "Sulfonamide", "O3": "Sulfonamide",
        "C7": "Aryl_4BrPh", "C8": "Aryl_4BrPh", "C9": "Aryl_4BrPh", "C10": "Aryl_4BrPh", "C11": "Aryl_4BrPh", "C12": "Aryl_4BrPh", "BR1": "Aryl_4Br_para",
    }
    wqn_moiety = {
        "C1": "Warhead_carbonyl", "C2": "Warhead_alphaC_Cys38", "O1": "Warhead_carbonyl", "N1": "Azetidine_N",
        "C3": "Spiro_azetidine", "C4": "Spiro_center", "C5": "Spiro_azetidine", "C6": "Spiro_morpholine",
        "O4": "Spiro_morpholine_O", "C13": "Spiro_morpholine", "C14": "Spiro_morpholine", "N2": "Sulfonamide_N",
        "S1": "Sulfonamide", "O2": "Sulfonamide", "O3": "Sulfonamide",
        "C7": "Aryl_4BrPh", "C8": "Aryl_4BrPh", "C9": "Aryl_4BrPh", "C10": "Aryl_4BrPh", "C11": "Aryl_4BrPh", "C12": "Aryl_4BrPh", "BR1": "Aryl_4Br_para",
    }

    for glue, ref_pdb, off_pdbs, mmap in [
        ("WPN", "31US", ["31UZ", "31VC", "31VD", "31VE"], wpn_moiety),
        ("WQN", "31UT", ["31VF", "31VG"], wqn_moiety),
    ]:
        ref_lm = primary_results[ref_pdb]["lig_metrics"]
        ref_lig_atoms = primary_results[ref_pdb]["lig_atoms"]
        ref_pep_atoms = primary_results[ref_pdb]["pep_atoms"]
        ref_pep_xyz = np.array([a.xyz for a in ref_pep_atoms], dtype=np.float64)

        for a in ref_lig_atoms:
            an = a.atom_name
            sf = ref_lm["per_atom_lig_sasa_free"][an]
            s14 = ref_lm["per_atom_lig_sasa_with_1433"][an]
            st = ref_lm["per_atom_lig_sasa_ternary"][an]
            dsasa_craf = s14 - st
            # Off-target mean ternary SASA & delta
            off_sts = [primary_results[op]["lig_metrics"]["per_atom_lig_sasa_ternary"].get(an, np.nan) for op in off_pdbs]
            off_mean_st = float(np.nanmean(off_sts))
            # Nearest C-RAF residue
            dists = np.linalg.norm(ref_pep_xyz - a.xyz, axis=1)
            ni = int(np.argmin(dists))
            near_res = f"{ref_pep_atoms[ni].comp}{ref_pep_atoms[ni].seq} ({ref_pep_atoms[ni].seq - 259:+d}).{ref_pep_atoms[ni].atom_name}"
            exit_rows.append({
                "glue": glue,
                "ref_pdb": ref_pdb,
                "atom_name": an,
                "element": a.element,
                "moiety": mmap.get(an, "Core"),
                "sasa_free_A2": round(sf, 2),
                "sasa_with_1433_A2": round(s14, 2),
                "sasa_craf_ternary_A2": round(st, 2),
                "dsasa_buried_by_craf_A2": round(dsasa_craf, 2),
                "sasa_offtarget_mean_A2": round(off_mean_st, 2),
                "delta_sasa_offtarget_minus_craf_A2": round(off_mean_st - st, 2),
                "craf_min_dist_A": round(float(dists[ni]), 2),
                "nearest_craf_atom": near_res,
                "vector_class": (
                    "CRAF_hotspot_buried" if dsasa_craf >= 6.0
                    else ("Solvent_exit_vector" if st >= 12.0 else "Buried_1433_anchor")
                ),
            })

    # Human pathogenic RAF1 RASopathy 3D mapping on 31US (WPN) and 31UT (WQN) + 3IQJ (apo)
    print("Mapping 20 ClinVar-verified human RAF1 RASopathy alleles onto wild-type 31US/31UT...")
    rasopathy_rows: list[dict[str, Any]] = []

    def min_dist_res_to_set(pep_atoms: list[AtomRec], pos: int, target_atoms: list[AtomRec]) -> tuple[float | None, str]:
        ra = [a for a in pep_atoms if a.seq == pos]
        if not ra or not target_atoms:
            return None, ""
        rc = np.array([a.xyz for a in ra], dtype=np.float64)
        tc = np.array([a.xyz for a in target_atoms], dtype=np.float64)
        dm = np.linalg.norm(rc[:, None, :] - tc[None, :, :], axis=2)
        idx_r, idx_t = np.unravel_index(int(np.argmin(dm)), dm.shape)
        t_atom = target_atoms[int(idx_t)]
        t_lbl = f"{t_atom.comp}{t_atom.seq}.{t_atom.atom_name}"
        return round(float(dm[idx_r, idx_t]), 2), t_lbl

    us_prot, us_pep, us_lig = primary_results["31US"]["prot_atoms"], primary_results["31US"]["pep_atoms"], primary_results["31US"]["lig_atoms"]
    ut_prot, ut_pep, ut_lig = primary_results["31UT"]["prot_atoms"], primary_results["31UT"]["pep_atoms"], primary_results["31UT"]["lig_atoms"]
    us_cys38 = [a for a in us_prot if a.comp == "CYS" and a.seq == 38 and a.atom_name == "SG"]
    ut_cys38 = [a for a in ut_prot if a.comp == "CYS" and a.seq == 38 and a.atom_name == "SG"]

    # Map per-residue ΔSASA by glue in 31US and 31UT
    dsasa_us_map = {r["res_seq"]: r["dsasa_by_glue_A2"] for r in primary_results["31US"]["per_res_rows"]}
    dsasa_ut_map = {r["res_seq"]: r["dsasa_by_glue_A2"] for r in primary_results["31UT"]["per_res_rows"]}

    for al in RASOPATHY_ALLELES:
        pos = al["pos"]
        rel = al["rel_pos"]
        d_wpn, near_wpn = min_dist_res_to_set(us_pep, pos, us_lig)
        d_wqn, near_wqn = min_dist_res_to_set(ut_pep, pos, ut_lig)
        d_cys_us, _ = min_dist_res_to_set(us_pep, pos, us_cys38)
        d_1433_us, near_1433 = min_dist_res_to_set(us_pep, pos, us_prot)

        if rel == 0:
            tier = "Phosphosite_substitution"
            glue_impact = "Changes the native serine; phosphorylation and binding of the variant were not measured"
        elif rel < 0:
            tier = "Upstream_of_phosphosite"
            glue_impact = "Upstream residue; variant phosphorylation and structural effects are unknown"
        elif 1 <= rel <= 4:
            tier = "Downstream_peptide"
            glue_impact = "Downstream residue measured in the wild-type peptide; mutant geometry is unknown"
        else:
            tier = "Outside_peptide"
            glue_impact = "Outside the resolved peptide; no residue distance is available"

        rasopathy_rows.append({
            "allele": al["allele"],
            "raf1_pos": pos,
            "rel_to_pS259": rel,
            "clinvar_vcv": al["clinvar_vcv"],
            "clinvar_classification": al["classification"],
            "syndrome": al["syndrome"],
            "pmid": al["pmid"],
            "dist_to_WPN_31US_A": d_wpn if d_wpn is not None else "",
            "nearest_WPN_atom": near_wpn,
            "dist_to_WQN_31UT_A": d_wqn if d_wqn is not None else "",
            "nearest_WQN_atom": near_wqn,
            "dist_to_Cys38_SG_A": d_cys_us if d_cys_us is not None else "",
            "dist_to_1433_A": d_1433_us if d_1433_us is not None else "",
            "nearest_1433_atom": near_1433,
            "dsasa_by_WPN_31US_A2": dsasa_us_map.get(pos, ""),
            "dsasa_by_WQN_31UT_A2": dsasa_ut_map.get(pos, ""),
            "structural_tier": tier,
            "mechanistic_implication": glue_impact,
        })

    # Write CSV outputs
    def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
        if not rows:
            return
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    write_csv(ROOT / "craf_1433_sasa_summary.csv", summary_rows)
    write_csv(ROOT / "craf_1433_client_contacts.csv", all_contact_rows)
    write_csv(ROOT / "craf_1433_exit_vectors.csv", exit_rows)
    write_csv(ROOT / "craf_1433_rasopathy_3d.csv", rasopathy_rows)

    audit_json = {
        "n_structures": len(STRUCTURE_PANEL),
        "probe_radius_A": 1.40,
        "default_fibonacci_points": 160,
        "bondi_radii": BONDI_RADII,
        "convergence_160_vs_960": convergence_summary,
        "covalent_audit_summary": {
            "total_covalent_glues": 17,
            "explicit_struct_conn_covale_n": sum(1 for c in covalent_audit if c["glue"] in ("WPN", "WQN") and c["struct_conn_covale"]),
            "missing_struct_conn_covale_pdbs": [c["pdb_id"] for c in covalent_audit if c["glue"] in ("WPN", "WQN") and not c["struct_conn_covale"]],
            "all_17_cl_eliminated": all(c["cl_eliminated"] for c in covalent_audit if c["glue"] in ("WPN", "WQN")),
            "records": covalent_audit,
        },
        "atom_matched_mutant_ablations": {
            "M265A_31US_vs_31UX": atom_matched_m265a,
            "T260A_31US_vs_31UV": atom_matched_t260a,
        },
        "ncs_multi_copy_asu_sensitivity": ncs_audit,
        "cotyleninA_4IHL_pS233_site_control": {
            "prot_chain": "B",
            "pep_segment": "230..237 (pS233)",
            "bsa_ternary_A2": res_4ihl_ps233["lig_metrics"]["bsa_ternary_A2"],
            "bsa_glue_1433_A2": res_4ihl_ps233["lig_metrics"]["bsa_glue_1433_A2"],
            "bsa_glue_peptide_A2": res_4ihl_ps233["lig_metrics"]["bsa_glue_peptide_A2"],
            "bsa_glue_pep_marginal_A2": res_4ihl_ps233["lig_metrics"]["bsa_glue_pep_marginal_A2"],
            "pct_lig_buried": res_4ihl_ps233["lig_metrics"]["pct_lig_buried"],
            "glue_pep_contacts_4p5A": res_4ihl_ps233["lig_metrics"]["glue_pep_contacts_4p5A"],
        },
        "apo_3IQJ_quirk": "In PDB 3IQJ (1.15 A), 14-3-3sigma helix alpha3 residues 34-41 (EELS[CSO]EER) are deposited with auth_seq_id 255-262 (oxidized S-hydroxycysteine CSO at Cys38); C-RAF pS259 peptide is resolved only through +3N (Asn262), with +4V/+5H disordered in the absence of a molecular glue.",
        "parser_hygiene": parser_hygiene,
    }
    (ROOT / "craf_1433_forensics_audit.json").write_text(json.dumps(audit_json, indent=2), encoding="utf-8")

    # Print concise executive table to stdout
    print("\n=== 19-STRUCTURE SASA SUMMARY ===")
    for r in summary_rows:
        print(
            f"{r['pdb_id']} | {r['client']:24s} | {r['construct']:18s} | {r['glue']:4s} | "
            f"res={r['resolution_A']} | max+={r['pep_max_rel_pos']} | SG-C2={str(r['sg_c2_dist_A']):5s} | "
            f"BSA_tern={str(r['bsa_ternary_A2']):6s} | BSA_pep={str(r['bsa_glue_peptide_A2']):6s} | "
            f"marg={str(r['bsa_glue_pep_marginal_A2']):5s} | cnt4.5={r['glue_pep_contacts_4p5A']:3d} | "
            f"symRMSD={str(r['lig_rmsd_sym_A']):5s}"
        )
    print("\n=== CONVERGENCE 160 vs 960 ===")
    print(f"Area abs delta range: {convergence_summary['area_abs_delta_min_A2']} - {convergence_summary['area_abs_delta_max_A2']} A^2 | "
          f"% buried abs delta range: {convergence_summary['pct_buried_abs_delta_min_pp']} - {convergence_summary['pct_buried_abs_delta_max_pp']} pp")
    print("\n=== ATOM-MATCHED MUTANT ABLATIONS ===")
    print("M265A:", json.dumps(atom_matched_m265a, indent=2))
    print("T260A:", json.dumps(atom_matched_t260a, indent=2))
    print("\n=== NCS MULTI-COPY AUDIT ===")
    for n in ncs_audit:
        print(n)


if __name__ == "__main__":
    main()
