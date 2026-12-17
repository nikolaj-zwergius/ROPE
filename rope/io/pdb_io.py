
from pathlib import Path
from typing import Mapping

from numpy import ndarray
from rope.version import get_version
from rnaio import parse_header
from rope.model.records import BuildState


def output_pdb(
    line: str, line_index: int, align_residue: ndarray, buildstate: BuildState
) -> None:
    line_string = list(line)
    line_string[6:11]  = f"{buildstate.atom_count:5d}"
    line_string[17:20] = f"{buildstate.seq[buildstate.seq_index]:>3s}"
    line_string[22:26] = f"{buildstate.residue_count:4d}"
    line_string[30:38] = f"{align_residue[line_index][0]:8.3f}"
    line_string[38:46] = f"{align_residue[line_index][1]:8.3f}"
    line_string[46:54] = f"{align_residue[line_index][2]:8.3f}"
    buildstate.output.write("".join(line_string))


def output_ligand_pdb(
    line: str, align_atom: ndarray, ligand_index: int, build_state: BuildState
) -> str:
    line_string = list(line)
    line_string[6:11]  = f"{BuildState.atom_count:5d}"
    line_string[22:26] = f"{ligand_index:4d}"
    line_string[30:38] = f"{align_atom[0]:8.3f}"
    line_string[38:46] = f"{align_atom[1]:8.3f}"
    line_string[46:54] = f"{align_atom[2]:8.3f}"
    build_state.atom_count +=1
    return "".join(line_string)

def output_protein_pdb(
    line: str, align_atom: ndarray, ligand_index: int, build_state: BuildState,chain:str
) -> str:
    line_string = list(line)
    line_string[6:11]  = f"{build_state.atom_count:5d}"
    line_string[21]    = chain
    line_string[22:26] = f"{ligand_index:4d}"
    line_string[30:38] = f"{align_atom[0]:8.3f}"
    line_string[38:46] = f"{align_atom[1]:8.3f}"
    line_string[46:54] = f"{align_atom[2]:8.3f}"
    build_state.atom_count +=1
    return "".join(line_string)

def get_remarks(file: str | Path, ligands: Mapping[str, str]) -> list[str]:
    remarks = []
    remarks.append(f"REMARK Generated from {parse_header(file)[0]}\n")
    remarks.append(f"REMARK Ligand variants:\n")
    for i in ligands:
        remarks.append(f"REMARK {i} = {ligands[i]}\n")
    return remarks
