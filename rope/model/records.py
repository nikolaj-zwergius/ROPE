from dataclasses import dataclass
from typing import Any
from numpy import ndarray
from io import TextIOWrapper

@dataclass
class BuildState:
    """Mutable build coordinates, sequence position, and PDB output counters.

    The build writer updates this shared state as residues are emitted; atom
    and residue numbering default to 1, and ``seq_index`` defaults to 0.
    """

    build:list[ndarray]
    last_build:ndarray
    seq:str
    output:TextIOWrapper
    atom_count:int = 1
    residue_count:int = 1
    seq_index:int = 0
    
    

@dataclass
class BuildResult:
    """Compatibility record whose ``build`` field defaults to the ``bool`` type.

    It does not represent a build outcome or hold a boolean result value.
    """

    build: type[bool] = bool
