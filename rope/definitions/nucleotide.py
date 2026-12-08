
"""Initialize built-in nucleotides and choose the import-time ``N`` template.

The ambiguous nucleotide entry ``N`` is assigned one random A/C/G/U
configuration when this module is imported; it is not sampled again per use.
"""

from rope.model.Nucleotide import Nucleotide
from random import choices
from motiflib import NT_PATH
### Nucleotides
A=Nucleotide(name = 'A', file = NT_PATH/'A.pdb', symbol = 'A')
C=Nucleotide(name = 'C', file = NT_PATH/'C.pdb', symbol = 'C')
G=Nucleotide(name = 'G', file = NT_PATH/'G.pdb', symbol = 'G')
U=Nucleotide(name = 'U', file = NT_PATH/'U.pdb', symbol = 'U')

nucleotide_library:dict[str,Nucleotide] = {
                    A.symbol:A,
                    C.symbol:C,
                    G.symbol:G,
                    U.symbol:U,
                    "N":choices([A,C,G,U],k=1)[0],
                    "W":choices([A,U],k=1)[0],
                    "S":choices([C,G],k=1)[0]}

for nt in nucleotide_library.values():
    nt.generate_cords()