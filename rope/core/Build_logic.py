from platform import python_build
from io import TextIOWrapper
from numpy import ndarray, floating
from rope.utils.dim3_utils import umeyama
from motiflib import Motif3D, segmented_motif3D, inv_segmented_motif3D, MotifCache,IndexEntry
from rope.definitions.nucleotide import nucleotide_library
from rnaio import generate_np_pattern, trace_backbone, map_structure
from rope.core.module_mapper import module_mapper
from rope.io.pdb_io import output_pdb, output_ligand_pdb, get_remarks, output_protein_pdb

from rope.model.records import BuildState


def align_base_to_backbone(
    buildstate: BuildState,
    sugar_coords,
    res_index: int,
    alignment_variable: tuple[floating, ndarray, ndarray],
) -> None:
    c,R,t=alignment_variable
    sugar_residue = sugar_coords
    aligned_sugar = sugar_residue.dot(c*R)+t
    current_res =buildstate.seq[buildstate.seq_index]
    c2,R2,t2 = umeyama(nucleotide_library[current_res].start_cord,aligned_sugar)
    align_residue = nucleotide_library[current_res].build_cords[0].dot(c2*R2)+t2
    for line_index,line in enumerate(nucleotide_library[current_res].build_lines[0]):
        output_pdb(line,line_index,align_residue,buildstate)
        buildstate.atom_count += 1
    buildstate.build[buildstate.residue_count-1] = aligned_sugar
    buildstate.last_build = aligned_sugar

def ligand_addition(
    alignment_variable: tuple[floating, ndarray, ndarray],
    mod: Motif3D|segmented_motif3D,
    ligand_stack: list[tuple[ndarray, list[str]]],
) -> list[tuple[ndarray, list[str]]]:
    c,R,t = alignment_variable
    aligned_lines =mod.ligand_coords[0].dot(c*R)+t
    ligand_stack.append((aligned_lines,mod.ligand_lines[0]))
    return ligand_stack

def protein_addition(
    alignment_variable: tuple[floating, ndarray, ndarray],
    mod: Motif3D|segmented_motif3D,
    protein_stack: list[tuple[list[ndarray], list[str]]],
) -> list[tuple[ndarray, list[str]]]:
    c,R,t = alignment_variable
    aligned_lines = []
    for i in range(len(mod.protein_lines)):    
        aligned_lines.append(mod.protein_coord[i].dot(c*R)+t)
    protein_stack.append((aligned_lines,mod.protein_lines))
    return protein_stack

def ligand_printer(
    f: TextIOWrapper,
    ligand_stack: list[tuple[ndarray, list[str]]],
    build_state: BuildState,
    seq: str,
) -> None:
    ligand_index = len(seq)+(100-len(seq)%100)
    for ligand in ligand_stack:
        for index in range(len(ligand[0])):
            f.write(output_ligand_pdb(ligand[1][index],ligand[0][index],ligand_index,build_state))
        ligand_index +=1
    return

def protein_printer(
    f: TextIOWrapper,
    protein_stack: list[tuple[ndarray, list[str]]],
    build_state: BuildState,
    seq: str,
) -> None:
    current_chain = None
    chain_index = 66
    for ligand in protein_stack:
        line_index = 1
        for index in range(len(ligand[1])):
            for line_index in range(len(ligand[0][index])):
                line = ligand[1][index][line_index]
                if line[21] != current_chain:
                    chain_index += 1
                    current_chain = line[21]
                coord = ligand[0][index][line_index]
                f.write(output_protein_pdb(line,coord,index,build_state,chr(chain_index)))
        chain_index += 1
    return

def length_test(
    Structure: list[str],
    seq: str,
    cache: MotifCache,
    ligands: dict[str, str] | None,
) -> None:
    Structure_len = 1
    try:
        for i in range(1,len(Structure)):
            if Structure[i][0].isnumeric():
                Structure_len += len(cache.get_motif(Structure[i][1:],ligands).segments[int(Structure[i][0])])
                continue
            if Structure[i][0] == "i":
                Structure_len += len(cache.get_motif(Structure[i][2:],ligands).segments[int(Structure[i][1])])
                continue
            Structure_len += cache.get_motif(Structure[i],ligands).len
        assert Structure_len == len(seq)
    except AssertionError:
        print("Error: The length of the structure and sequence must be the same.")
        print(f"Length of structure: {Structure_len}, Length of sequence: {len(seq)}")
        exit(1)

def build_start(buildstate: BuildState) -> None:
    current_seq = buildstate.seq[buildstate.seq_index]
    for line in nucleotide_library[current_seq].build_lines[0]:
        buildstate.output.write("".join(line))
        buildstate.atom_count+=1
    last_build = nucleotide_library[current_seq].start_cord
    buildstate.build[buildstate.residue_count-1]=(last_build)
    buildstate.residue_count+=1
    buildstate.seq_index += 1
    buildstate.last_build = last_build

def build_non_seq_module(
    buildstate: BuildState,
    mod: Motif3D|segmented_motif3D|inv_segmented_motif3D,
    align_var: tuple[floating, ndarray, ndarray],
) -> None:
    for res_index,residue in enumerate(mod.build_cords):
        align_base_to_backbone(buildstate,mod.get_sugar_cords(res_index),res_index,align_var)
        #print(seq_index,seq[seq_index],residue_count)
        buildstate.residue_count += 1
        buildstate.seq_index += 1

def build_seq_module(
    buildstate: BuildState,
    mod: Motif3D|segmented_motif3D|inv_segmented_motif3D,
    align_value: tuple[floating, ndarray, ndarray],
) -> None:
    c,R,t = align_value
    assert type(mod.sequence) is str
    for res_index,residue in enumerate(mod.build_cords):
        aligned_sugar = mod.get_sugar_cords(res_index).dot(c*R)+t
        align_residue = residue.dot(c*R)+t
        if mod.sequence[res_index] == "N":
            align_base_to_backbone(buildstate,mod.get_sugar_cords(res_index),res_index,(c,R,t))
        else:
            for line_index,line in enumerate(mod.build_lines[res_index]):
                output_pdb(line,line_index,align_residue,buildstate)
                buildstate.atom_count += 1
        buildstate.build[buildstate.residue_count-1] = aligned_sugar
        buildstate.last_build = aligned_sugar
        buildstate.residue_count += 1
        buildstate.seq_index += 1




def RNAbuild(
    file: str,
    output: str,
    cache: MotifCache,
    index_library: dict[str, IndexEntry],
    ligands: dict[str, str] | None = None,
) -> None:
    """Assemble a PDB model from a blueprint, sequence, and module library.

    The blueprint is traced and mapped to library modules; each module is
    aligned to the preceding built residue (or its paired-residue anchor for
    helices). The output file is created or overwritten, with optional ligand
    remarks and ligand atoms included when ``ligands`` is provided.

    Args:
        file: Input blueprint path.
        output: Destination PDB path.
        cache: Module cache used to load structural elements.
        index_library: Indexed module metadata used by the mapper.
        ligands: Optional ligand identifiers passed to module lookup.
    Returns:
        None. Creates or overwrites ``output``.
    """
    pattern=generate_np_pattern(file)
    seq,base_pairs,_,_ = trace_backbone(pattern,header=False)
    mapping = map_structure(base_pairs)
    Structure:list = module_mapper(pattern,index_library)

    mod:Motif3D|segmented_motif3D|inv_segmented_motif3D    
    Helix = cache.get_motif("H2",ligands)
    ligand_stack = []
    protein_stack = []
    segment_stack={}
    with open(output, "w") as f:
        buildstate = BuildState(
            build = [ndarray((0,0))]*(len(seq)+1),
            last_build = ndarray((0,0)),
            seq=seq,
            output = f,
            )
        if ligands is not None:
            remarks = get_remarks(file,ligands)
            for remark in remarks:
                f.write(remark)
        for i in range(len(Structure)):
            if Structure[i] == "S":
                build_start(buildstate)

            elif Structure[i][0].isnumeric() or Structure[i][0]=="i":
                if Structure[i][0].isnumeric():
                    mod = cache.get_motif(Structure[i][1:],ligands)
                    offset = 0
                else:
                    mod = cache.get_motif(Structure[i][2:],ligands).inverted()
                    offset = 1
                
                seg_index = int(Structure[i][0+offset])
                if Structure[i][0+offset] == "0":
                    last = buildstate.last_build
                    if Structure[i][1+offset:] not in segment_stack:
                        segment_stack[Structure[i][1+offset:]] = []
                elif Structure[i][0+offset] == "1":
                    last = segment_stack[Structure[i][1+offset:]].pop(-1)
                else:
                    raise Exception



                assert type(mod) == inv_segmented_motif3D or type(mod) == segmented_motif3D
                mod.change_elements(seg_index)
                c,R,t = umeyama(mod.start_cord,last)
                build_seq_module(buildstate,mod,(c,R,t))
                mod.reset_elements()

                if Structure[i][0+offset] == "0":
                    segment_stack[Structure[i][1+offset:]].append(buildstate.last_build)
                    if mod.ligand:
                        ligand_stack = ligand_addition((c,R,t),mod,ligand_stack)
                elif Structure[i][1] =="0":
                    segment_stack[Structure[i][2:]].append(buildstate.last_build)
                    if mod.ligand:
                        ligand_stack = ligand_addition((c,R,t),mod,ligand_stack)
            elif Structure[i] == Helix.symbol:
                mod = cache.get_motif(Structure[i],ligands)
                last = buildstate.build[mapping[buildstate.residue_count-1]]
                c,R,t = umeyama(mod.start_cord,last)
                build_non_seq_module(buildstate,mod,(c,R,t))
            else:
                mod = cache.get_motif(Structure[i],ligands)
                c,R,t = umeyama(mod.start_cord,buildstate.last_build)
                if not mod.nonstandard:
                    build_seq_module(buildstate,mod,(c,R,t))
                else:
                    build_non_seq_module(buildstate,mod,(c,R,t))
                if mod.ligand:
                    ligand_stack =ligand_addition((c,R,t),mod,ligand_stack)
                if mod.protein:
                    protein_stack = protein_addition((c,R,t),mod,protein_stack)
            #try:print(mod)
            #except UnboundLocalError:pass

        ligand_printer(f,ligand_stack,buildstate,seq)
        protein_printer(f,protein_stack,buildstate,seq)
