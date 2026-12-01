from __future__ import annotations
import numpy as np
from pathlib import Path
from rope.model.StructuralElement import StructuralElement
from motiflib import StructuralElement


class Nucleotide(StructuralElement):
    """Structural element parsed from the ``ATOM`` records in its PDB.

    Records are grouped by residue. The first parsed residue supplies the start
    sugar coordinates and is also retained in the per-residue build data.
    """

    def __init__(self, name: str, file: str | Path, symbol: str) -> None:
        super().__init__(name, file, symbol)
        self.generate_cords()

    def _generate_cords(
        self,
    ) -> tuple[
        np.ndarray,
        list[np.ndarray],
        list[list[str]],
        np.ndarray,
        list[dict[str, tuple[float, float, float]]],
        bool,
    ]:
        """Read all ``ATOM`` residues and collect their coordinates and source lines.

        The first residue's atom dictionary supplies the start sugar
        coordinates, while every residue (including the first) is retained in
        the build-coordinate, source-line, and atom-dictionary lists. The final
        residue's sugar atoms become ``last_coord``.

        Returns:
            The coordinate data consumed by :meth:`generate_cords`.

        Raises:
            FileNotFoundError: If the configured PDB file cannot be opened.
            ValueError: If a PDB residue identifier or coordinate is invalid.
        """
        start_res_id = None
        start_res_coord:dict[str,tuple[float,float,float]] = {}
        other_res_coord = []
        other_res_lines = []
        current_res_id = None
        try:
            with open(self.file, 'r') as f:
                for line in f:
                    if line.startswith('ATOM'):
                        if start_res_id is None:
                            start_res_id = int(line[22:26])
                        if int(line[22:26]) != current_res_id:
                                other_res_coord.append({})
                                other_res_lines.append([])
                                current_res_id = int(line[22:26])
                        other_res_coord[-1][line[12:16].strip()] = (float(line[30:38]), float(line[38:46]), float(line[46:54])) 
                        other_res_lines[-1].append(line)
                        if int(line[22:26]) == start_res_id:
                            start_res_coord[line[12:16].strip()] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            sugar_coord = self.get_sugar_cords(coords =start_res_coord)
            last_coord = self.get_sugar_cords(coords =other_res_coord[-1])
            other_res_coord_dict = other_res_coord
            for i in range(len(other_res_coord)):
                other_res_coord[i] = np.array(list(other_res_coord[i].values()), dtype=np.float32)
            
        except FileNotFoundError:
            print(f"File {self.file} not found. Please check the file path.")
            raise
            return None, None, None,None,None,False
        return sugar_coord, other_res_coord, other_res_lines, last_coord,other_res_coord_dict,True
