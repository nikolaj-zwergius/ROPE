import os
from rope.definitions.rope_def import k_table, mutation_rate, change_base, kl_meta_list

from rnaio import generate_np_pattern, base_pairs_table,trace_backbone, one_letter_code, VALID_BASES, count_repeats, map_structure
import getopt,sys
import RNA
import random
from collections.abc import Callable
dir_path = os.path.dirname(os.path.realpath(__file__))
parent_dir_path = os.path.abspath(os.path.join(dir_path, os.pardir))

KLHandler = Callable[
[str, str, str, str, list[str], int],
tuple[str, str]
]


#random.seed(85639)
#random.seed(9)
def compute_ED(seq: str) -> tuple[float, str, float]:
    # create fold_compound data structure (required for all subsequently applied  algorithms)
    fc = RNA.fold_compound(seq)

    # compute MFE and MFE structure
    (mfe_struct, mfe) = fc.mfe()

    # rescale Boltzmann factors for partition function computation
    fc.exp_params_rescale(mfe)

    # compute partition function
    (pp, pf) = fc.pf()

    # compute centroid structure
    (centroid_struct, dist) = fc.centroid()

    # compute free energy of centroid structure
    centroid_en = fc.eval_structure(centroid_struct)

    # compute MEA structure
    (MEA_struct, MEA) = fc.MEA()

    # compute free energy of MEA structure
    MEA_en = fc.eval_structure(MEA_struct)

    # #print everything like RNAfold -p --MEA
    return mfe, fc.pr_structure(mfe_struct), fc.mean_bp_distance()

def mutate(mutation_rate: tuple[int, int, int, int]) -> str:
    new_base = random.choices(["A","C","G","U"],weights=mutation_rate)
    return new_base[0]

def load_bp_file(file):

    with open(file, "r") as f:
        name = f.readline().rstrip().lstrip(">")
        second_line = f.readline().rstrip()
        if second_line.startswith("@"):
            kl_meta = second_line.lstrip("@")
        else:
            kl_meta = ""
        pattern= generate_np_pattern(file)

    return name,kl_meta,pattern

def load_db_file(file):
    with open(file,"r") as f:
        name = f.readline().rstrip().lstrip(">")
        db = f.readline().strip()
        seq = f.readline().strip()

    return name, db, seq


def initlize_structure(file: str,db_file:bool=False) -> tuple[str, str, str, str, str, str]:
    """Read blueprint metadata and create a compatible randomized RNA sequence.

    Paired bases are chosen together where possible, using the repository's
    nucleotide pairing tables. Random choices are made through Python's
    module-level random generator. Returns name, original sequence,
    structure, randomized sequence, cleaned structure, and kissing-loop
    metadata.

    Args:
        file: Blueprint path with optional name and KL metadata headers.
    Returns:
        Name, initial sequence, initial structure, randomized sequence,
        cleaned structure, and KL metadata, as strings.
    """
    
    if not db_file:
        name,kl_meta,pattern = load_bp_file(file)    
        init_seq,init_struc,_,_ = trace_backbone(pattern,header=(name,kl_meta))
    else:
        name,init_struc,init_seq = load_db_file(file)
        kl_meta = ""
    stack = []
    stack1 = []
    seq = ""
    for i in range(len(init_seq)):
        if init_struc[i] in ["("]:
            new_base=mutate(mutation_rate[init_seq[i]])
            seq += new_base
            if init_seq[i] == "K":
                stack.append(k_table[new_base])
            else:
                stack.append(base_pairs_table[new_base])
        elif init_struc[i] in [")"]:
            test_base = stack.pop(-1)
            if test_base in one_letter_code[init_seq[i]]:
                seq += test_base
            else:
                new_base=mutate(mutation_rate[init_seq[i]])
                seq += new_base
        elif init_struc[i] in ["["]:
            new_base=mutate(mutation_rate[init_seq[i]])
            seq += new_base
            if init_seq[i] == "K":
                stack1.append(k_table[new_base])
            else:
                stack1.append(base_pairs_table[new_base])
        elif init_struc[i] in ["]"]:
            test_base = stack1.pop(-1)
            if test_base in one_letter_code[init_seq[i]]:
                seq += test_base
            else:
                new_base=mutate(mutation_rate[init_seq[i]])
                seq += new_base
        elif init_struc[i] in ["{"]:
            if init_seq[i] == "N":
                new_base=mutate((0,50,50,0))
            else:
                new_base=mutate(mutation_rate[init_seq[i]])
            seq += new_base
            if init_seq[i] == "K":
                stack1.append(k_table[new_base])
            else:
                stack1.append(base_pairs_table[new_base])
        elif init_struc[i] in ["}"]:
            test_base = stack1.pop(-1)
            if test_base in one_letter_code[init_seq[i]]:
                seq += test_base
            else:
                new_base=mutate(mutation_rate[init_seq[i]])
                seq += new_base
        else:
            new_base=mutate(mutation_rate[init_seq[i]])
            seq += new_base
    clean_struc=init_struc.replace("[",".").replace("{",".").replace("}",".").replace("]",".")
    return name,init_seq,init_struc,seq,clean_struc,kl_meta

def mutator(
    clean_struc: str,
    struc: str,
    seq: str,
    init_seq: str,
    N: int,
    mutate_weitg: tuple[int, int, int, int],
    mask_gen: Callable[..., str],
    rad_level: int | None = None,
) -> tuple[str, str, int | None]:
    """Try weighted sequence mutations that do not worsen fold distance.

    ``mask_gen`` selects mutable positions; ``N`` is the number of mutation
    attempts per iteration. The candidate-fold cache and module-level random
    generator are used as side effects. Returns the best predicted structure,
    sequence, and updated radius (or ``None`` when no radius was supplied).

    Args:
        clean_struc: Target structure used to score candidate folds.
        struc: Current predicted structure.
        seq: Current candidate sequence.
        init_seq: Original sequence, including locked-base markers.
        N: Number of mutation attempts per iteration.
        mutate_weitg: A/C/G/U mutation weights.
        mask_gen: Callable producing a position mask.
        rad_level: Optional mutable-position radius.
    Returns:
        Best predicted structure, sequence, and optional updated radius.
    """
    new_seq = [" "]*len(clean_struc)
    predic_fold=struc
    mutate_mask = mask_gen(clean_struc,struc,seq,rad_level)
    di1 =  RNA.hamming_distance(clean_struc,predic_fold)
    for i in range(N):
        for i in range(len(mutate_mask)):
            if init_seq[i] in VALID_BASES:
                new_seq[i] = init_seq[i]
                continue
            if mutate_mask[i] == "X" and i in bp_map:
                if init_seq[i] == "N":
                    new_base=mutate(mutate_weitg)
                    new_seq[i]=new_base
                else:
                    new_seq[i]=seq[i]
                if init_seq[i] == "K" or init_seq[bp_map[i]]=="K":
                    new_seq[bp_map[i]] = random.choice(k_table[new_seq[i]])
                else:
                    new_seq[bp_map[i]] = random.choice(base_pairs_table[new_seq[i]])
            elif mutate_mask[i] == "X" and clean_struc[i] == ".":
                new_base=mutate(mutate_weitg)
                new_seq[i]=new_base
            else:
                new_seq[i]=seq[i]
        new_seq_str = "".join(new_seq)
        if new_seq_str in tested_seq.keys():
            predic_fold2 = tested_seq[new_seq_str]
        else:
            predic_fold2 =  RNA.fold(new_seq_str)[0]
            tested_seq[new_seq_str] =  predic_fold2
        di2 =  RNA.hamming_distance(clean_struc,predic_fold2)
        
        if di2 <= di1:
            if rad_level != None and di2 < di1:
                rad_level -= 1
            elif rad_level != None:
                rad_level += 1
            di1 = di2
            predic_fold = predic_fold2
            seq = new_seq_str
            mutate_mask = dir_mutate_mask_gen(clean_struc,predic_fold,seq)
           
        elif rad_level != None:
            rad_level += 1
        new_seq = [""]*len(clean_struc)
        stack = []
        if rad_level != None and rad_level<1:
            rad_level = 1
        elif rad_level != None and rad_level >20:
            rad_level = 20
        ##print("rad:",rad_level)
    if rad_level != None:
        return predic_fold,seq,rad_level
    return predic_fold,seq,None

def dir_mutate_mask_gen_old(
    clean_struc: str, struc: str, seq: str, rad_level: int | None = None
) -> str:
    """Mark positions where the predicted fold differs from the target.

    A free-kissing-loop ``@`` matching a predicted dot is treated as
    acceptable. If ``rad_level`` is set, randomly reduce the mutable set to
    at most that many positions.

    Args:
        clean_struc: Target structure.
        struc: Current predicted structure.
        seq: Candidate sequence (not used in mask calculation).
        rad_level: Optional maximum number of mutable positions.
    Returns:
        A mask string containing ``X`` for mutable and ``-`` otherwise.
    """
    mutate_mask = []
    predic_fold = struc
    ##print(len(seq),len(clean_struc),len(RNA.fold(seq)[0]))
    for i in range(len(clean_struc)):
        if clean_struc[i] == predic_fold[i]:
            mutate_mask.append("-")
        elif clean_struc[i] == "@" and predic_fold[i] == ".":
            mutate_mask.append("-")
        else:
            mutate_mask.append("X")
    if rad_level == None:
        return "".join(mutate_mask)
    ids = []
    for i in range(len(mutate_mask)):
        if mutate_mask[i] == "X":
            ids.append(i)
    while len(ids) > rad_level:
        pick = random.choice(ids)
        mutate_mask[pick] = "-"
        ids.remove(pick)
    return "".join(mutate_mask)

def dir_mutate_mask_gen(
    clean_struc: str, struc: str, seq: str, rad_level: int | None = None
) -> str:
    """Mark positions where the predicted fold differs from the target.

    A free-kissing-loop ``@`` matching a predicted dot is treated as
    acceptable. If ``rad_level`` is set, randomly reduce the mutable set to
    at most that many positions.

    Args:
        clean_struc: Target structure.
        struc: Current predicted structure.
        seq: Candidate sequence (not used in mask calculation).
        rad_level: Optional maximum number of mutable positions.
    Returns:
        A mask string containing ``X`` for mutable and ``-`` otherwise.
    """
    mutate_mask = []
    predic_fold = struc

    control_mapped_bp = base_pair_mapper(clean_struc)
    test_mapped_bp = base_pair_mapper(predic_fold)
    mutate_mask = []
    for i in range(len(clean_struc)):
        if control_mapped_bp.get(i) != test_mapped_bp.get(i):
            mutate_mask.append("X")
        else:
            mutate_mask.append("-")
    
    return "".join(mutate_mask)

def neu_mutate_mask_gen(
    clean_struc: str, struc: str, seq: str, rad_level: int
) -> str:
    mutate_mask = []
    for i in range(len(clean_struc)-rad_level):
        mutate_mask.append("-")
    for i in range(rad_level):
        mutate_mask.append("X")
    random.shuffle(mutate_mask)
    return "".join(mutate_mask)

def base_pair_mapper(clean_struc: str) -> dict[int, int]:
    stack1 = []
    base_pair_map ={}
    for i in range(len(clean_struc)):
        if clean_struc[i] == "(":
            stack1.append(i)
        if clean_struc[i] == ")":
            mate = stack1.pop(-1)
            base_pair_map[mate] = i
            base_pair_map[i] = mate
    return base_pair_map

def penalty_score(
    seq: str, struc: str, bp_map: list[int]
) -> tuple[list[str], int]:
    new_seq,complement_zones, duplicate_zones, pattern_repeats, poly_repeats, restriction_sites = count_repeats(seq,bpmap=bp_map)
    PS = complement_zones+duplicate_zones+pattern_repeats+poly_repeats+restriction_sites
    ##print(new_seq)
    return new_seq, PS

def gc_ratio_calculator(seq: str) -> float:
    GC = 0
    AU = 0
    GC_ratio = 0
    for i in seq:
        if i in ["G","C"]:
            GC += 1
        else:
            AU += 1
    GC_ratio = GC/(AU+GC)*100
    return GC_ratio

def mutation_matrix_ps(
    clean_struc: str, seq: str, rad_level: int, init_seq: str
) -> tuple[list[str], int]:
    """Generate a penalty-aware mutation mask and the current repeat score.

    Candidate bases respect locked positions and pairing constraints where
    possible; the module-level radius caps the number of proposed changes.
    Random choices use Python's global random generator.

    Args:
        clean_struc: Target structure.
        seq: Current candidate sequence.
        rad_level: Penalty sensitivity passed through to mutation choices.
        init_seq: Original sequence and locked-base constraints.
    Returns:
        Mutation mask and current repeat penalty score.
    """
    ps_matrix, ps = penalty_score(seq,clean_struc,bp_map)
    ##print(init_seq)
    n_switch = False
    n_id = 0
    mutate_matrix = ["-"]*len(seq)
    GC_ratio = gc_ratio_calculator(seq)
    ##print(GC_ratio)

    for i in range(len(seq)):
        if init_seq[i] in VALID_BASES:
            continue
        if ps_matrix[i] in ["S","W","X","D"]:
            mutate_matrix[i] = mutate(mutation_rate[init_seq[i]])
            if i in bp_map:
                if init_seq[bp_map[i]] == "N":
                    pass
                elif init_seq[bp_map[i]] == "K" or init_seq[i] == "K":
                    pass
                elif mutate_matrix[i] not in base_pairs_table[init_seq[bp_map[i]]]:
                            mutate_matrix[i] = "-"
        elif ps_matrix[i] in ["G","U","C","A"]:
            match ps_matrix[i]:
                case "G":
                    if ps <= rad_level:
                        mutate_matrix[i] = mutate(change_base["G"])
                    mutate_matrix[i] = random.choice([mutate(change_base["G"]),"-"])
                case "U":
                    if ps <= rad_level:
                        mutate_matrix[i] = mutate(change_base["U"])
                    mutate_matrix[i] = random.choice([mutate(change_base["U"]),"-"])
                case "C":
                    if ps <= rad_level:
                        mutate_matrix[i] = mutate(change_base["C"])
                    mutate_matrix[i] = random.choice([mutate(change_base["C"]),"-"])
                case "A":
                    if ps <= rad_level:
                        mutate_matrix[i] = mutate(change_base["A"])
                    mutate_matrix[i] = random.choice([mutate(change_base["A"]),"-"])
            try:
                #print(mutate_matrix[i],base_pairs_table[bp_map[i]])
                if mutate_matrix[i] not in base_pairs_table[init_seq[bp_map[i]]]:
                            mutate_matrix[i] = "-"
            except:
                pass

        elif ps_matrix[i] == "P":
            mutate_matrix[i] = random.choices(["K","-"],(1,14),k=1)[0]
            if mutate_matrix[i] == "-":
                mutate_matrix[i] = random.choices(["M","-"],(1,4),k=1)[0]
            if mutate_matrix[i] == "M":
                mutate_matrix[i] = mutate((25,25,25,25))
            if mutate_matrix[i] == "K":
                if i in bp_map:
                    if init_seq[i] in VALID_BASES or init_seq[bp_map[i]] in VALID_BASES:
                        mutate_matrix[i] = "-"

        if seq[i] in ["G","U"] and i in bp_map and mutate_matrix[i] in "-":
            if i in bp_map:
                if init_seq[i] in VALID_BASES or init_seq[bp_map[i]] in VALID_BASES:
                    mutate_matrix[i] = "-"
            elif seq[bp_map[i]] in ["G","U"]:
                mutate_matrix[i] = random.choices(["K","A"],(9,1),k=1)[0]
                if mutate_matrix[i] == "K":
                    mutate_matrix[bp_map[i]] = "K"
                else:
                    mutate_matrix[bp_map[i]] = "U"
            elif seq[bp_map[i]] == "A":
                mutate_matrix[bp_map[i]] = random.choices(["-","B"],(99,1),k=1)[0]
            elif seq[bp_map[i]] == "C":
                mutate_matrix[bp_map[i]] = random.choices(["-","D"],(99,1),k=1)[0]
        #print(mutate_matrix,ps_matrix)
        if GC_ratio > 55 and seq[i] in ["G","C"] and mutate_matrix[i] == "i":
            mutate_matrix[i] = random.choices(["-","A","U"],(100-abs(GC_ratio-55),abs(55-GC_ratio)/2,abs(55-GC_ratio)/2))[0]
        elif GC_ratio < 55 and seq[i] in ["A","U"] and mutate_matrix[i] == "i":
            mutate_matrix[i] = random.choices(["-","G","C"],(100-abs(GC_ratio-55),abs(55-GC_ratio)/2,abs(55-GC_ratio)/2))[0]
        ##print(GC_ratio,"GC_HIGH",100-abs(GC_ratio-55),abs(55-GC_ratio)/2,abs(55-GC_ratio)/2,"GC_LOW",100-(55-GC_ratio),(55-GC_ratio)//2,(55-GC_ratio)//2)
    ids = []
    #print(mutate_matrix)
    
    for i in range(len(seq)):
        if mutate_matrix[i] == "-":
            continue
        if mutate_matrix[i] == seq[i]:
            mutate_matrix[i] = "-"

    
    for i in range(len(seq)):
        if mutate_matrix[i] != "-":
            ids.append(i)
    while len(ids) > FAV_RAD_LEVEL:
        pick = random.choice(ids)
        ids.remove(pick)
        mutate_matrix[pick] = "-"
    return mutate_matrix,ps

def mutator3(
    clean_struc: str,
    struc: str,
    seq: str,
    init_seq: str,
    mask: list[str],
    ps: int,
) -> tuple[str, str]:
    """Apply one penalty-aware mutation mask if fold and score constraints hold.

    Args:
        clean_struc: Target structure.
        struc: Current predicted fold.
        seq: Current sequence.
        init_seq: Original sequence and locked-base constraints.
        mask: Per-base mutation operations.
        ps: Current repeat penalty score.
    Returns:
        Accepted folded structure and sequence, or the unchanged inputs.
    """
    seq_list = list(seq)
    ps1 = ps
    predic_fold = struc
    di1 = RNA.hamming_distance(clean_struc,predic_fold)

    for i in range(len(mask)):
        if mask[i] == "K" and i in bp_map:
            seq_list[i],seq_list[bp_map[i]] = seq_list[bp_map[i]],seq_list[i]
        elif mask[i] == "K":
            continue
        elif mask[i] == "B":
            seq_list[i] = "G"
        elif mask[i] == "D":
            seq_list[i] = "U"
        elif mask[i] != "-":
            seq_list[i] = mask[i]
            if i in bp_map:
                if base_pairs_table[mask[i]] in one_letter_code[init_seq[i]]:
                    seq_list[bp_map[i]] = base_pairs_table[mask[i]]
    seq_string = "".join(seq_list)
    _,ps2 = penalty_score(seq_string,clean_struc,bp_map)
    if seq_string in tested_seq.keys():
        new_struc = tested_seq[seq_string]
    else:
        new_struc = RNA.fold(seq_string)[0]
        tested_seq[seq_string] = new_struc
    di2 = RNA.hamming_distance(clean_struc,new_struc)
    ##print(seq_string, gc_ratio_calculator(seq_string), "".join(mask))
    new_GC = gc_ratio_calculator(seq_string)
    old_GC = gc_ratio_calculator(seq)
    if ps1==0 and ps2 == 0:
        if di2 == di1:
            if abs(55-new_GC) < abs(55-old_GC):
                return new_struc,seq_string
    elif ps2 <= ps1:
        if di2 == di1:
            #if abs(55-new_GC) < abs(55-old_GC):
            return new_struc,seq_string
    #print(seq)
    return struc,seq

def problem_in_locked(
    problem_mask: str | list[str], init_seq: str, control: bool = True
) -> bool:
    locked_problem = False
    problems = 0
    locked_problems = 0
    for i in range(len(init_seq)):
        if problem_mask[i] != "-" and init_seq[i] != "N":
            locked_problems += 1
        if problem_mask[i] != "-":
            problems += 1
    #print(problem_mask)
    ##print(init_seq)
    #print(locked_problems,problems)
    if problems == 0 and not control:
        return False
    if locked_problems == problems:
        locked_problem = True
    return locked_problem

def mutator2(
    clean_struc: str, seq: str, init_seq: str, init_struc: str
) -> tuple[str, str]:
    """Iteratively mutate sequence until its predicted fold approaches target.

    Uses directional and randomized-radius masks and stops if all remaining
    mismatches are locked. The initialized structure is used for recovery
    after repeated unsuccessful rounds.

    Args:
        clean_struc: Target structure.
        seq: Initial candidate sequence.
        init_seq: Original sequence and locked-base constraints.
        init_struc: Initial structure used during recovery.
    Returns:
        The resulting candidate sequence and predicted structure.
    """
    rad_level = FAV_RAD_LEVEL
    struc = RNA.fold(seq)[0]
    

    num=0
    mask = dir_mutate_mask_gen(clean_struc,struc,seq)
    
    same = 0
    runs = 0
    locked_problems = False
    while RNA.hamming_distance(clean_struc,struc) != 0 and not locked_problems:
        off = 0
        old_seq = seq
        for i in range(len(mask)):
            if init_seq[i] in ["C","A","U","G"] and mask[i] == "X":
                off += 1
        if off != mask.count("X"):
            struc,seq,rad_level=mutator(clean_struc,struc,seq,init_seq,2,(15,35,35,15),dir_mutate_mask_gen,rad_level)
        struc,seq,rad_level=mutator(clean_struc,struc,seq,init_seq,1,(15,35,35,15),neu_mutate_mask_gen,rad_level)
        mask = dir_mutate_mask_gen(clean_struc,struc,seq)
        runs+=1
        problem_in_locked(mask,init_seq)
        if problem_in_locked(mask,init_seq) and runs>=100:
            locked_problems = True

        #print(RNA.hamming_distance(clean_struc,struc))
        #print(dir_mutate_mask_gen(clean_struc,struc,seq))
        #print(struc)
        if seq == old_seq:
            same += 1
        else:
            same = 0
        if same >= 50 and runs >= 100:
            return seq, struc
        if runs >= 5000:
            print("bad start re init")
            struc = RNA.fold(seq)[0]
            struc,seq,_ = mutator(clean_struc,struc,seq,init_seq,5,(0,50,50,0),dir_mutate_mask_gen)
            seq,struc, = mutator2(clean_struc,seq,init_seq,init_struc)


    return seq, struc

def inverse_fold(init_seq: str, struc: str) -> tuple[str, str]:

    # dont knwo why inverse_fold mutatest the initial sequence, so makeing a list and then joining it back to a string to avoid this problem, deepcopying the initial sequence also does not work, so making a list and then joining it back to a string is the only way to avoid this problem
    seq_list = list(init_seq)
    seq = "".join(seq_list)
    seq,dist = RNA.inverse_fold(seq,struc)
    #print(seq,seq.count("N"))
    #exit()
    if seq.count("N") > 0:
        seq_list = list(seq)
        for i in range(len(seq_list)):
            if seq_list[i] == "N":
                seq_list[i] = mutate((25,25,25,25))
        seq = "".join(seq_list)
    
    return seq, RNA.fold(seq)[0]

def GC_optimize(
    clean_struc: str, seq: str, init_seq: str, init_struc: str, struc: str
) -> tuple[str, str, list[str], int]:
    """Optimize sequence penalties and GC ratio while retaining fold quality.

    Iteratively applies mutation masks until the repeat penalty is zero and
    the GC ratio is at most 55.1%, or the existing locked-problem escape
    condition is reached. The mutable mask and final penalty score are also
    returned.

    Args:
        clean_struc: Target structure.
        seq: Candidate sequence to optimize.
        init_seq: Original sequence and locked-base constraints.
        init_struc: Original structure used by the legacy workflow.
        struc: Current predicted fold.
    Returns:
        Optimized sequence, fold, last mutation mask, and repeat penalty.
    """
    rad_level = FAV_RAD_LEVEL
    mask = []
    runs = 0
    same = 0
    ps = float("inf")
    
    while set(mask) != {"-"}  or gc_ratio_calculator(seq)>55.1 or ps>0:
        
        mask,ps = mutation_matrix_ps(clean_struc,seq,FAV_RAD_LEVEL,init_seq)
        #print(ps)
        pre_seq = seq
        struc,seq = mutator3(clean_struc,struc,seq,init_seq,mask,ps)
        test_mask,test_ps =penalty_score(seq,clean_struc,bp_map)
        #print(test_mask)
        #print(gc_ratio_calculator(seq),set(mask),test_ps)
        runs += 1
        if pre_seq in tested_seq:
            same += 1
        if runs%100 == 0:
            #print("mutator2:\n")
            #print(runs,same,ps,gc_ratio_calculator(seq))
            #print(test_mask,test_ps)
            #print(seq)
            #print(problem_in_locked(test_mask,init_seq))
            pass
        if runs == same and ps == 0 and set(mask) == {"-"} and runs > 5000 and problem_in_locked(test_mask,init_seq) :
            break

    return seq, struc, mask,ps

def kl_finder(init_struc: str, seq: str, kl_meta: str) -> tuple[list[tuple[int, int]], list[tuple[int, int]]]:
    stack = []
    meta_stack = []
    kl_id = []
    kl_found = False
    kl_start = float("inf")
    for i in range(len(init_struc)):
        if set(seq[i:i+6]).issubset(set("ACGU")) == True:
            continue
        if init_struc[i] == "[" and kl_found == False:
            kl_start = i
            stack.append((i,i+6))
            kl_found = True
        elif i == kl_start+6:
            kl_found = False
        elif init_struc[i] == "]" and kl_found == False:
            kl_start = i
            kl_id.append((stack.pop(-1),(i,i+6)))
            kl_found = True
        elif i == kl_start+6:
            kl_found = False
        if init_struc[i] == "@" and kl_found == False:
            meta_stack.append((i,i+6))
            kl_found = True
            kl_start = i
        elif i == kl_start+6:
            kl_found = False
    
    if len(kl_meta) != len(meta_stack):
        raise ValueError(
        f"Expected {len(meta_stack)} free kissing loops from the blueprint " +
        f"but received {len(kl_meta)} metadata entries.")
    
    return kl_id,meta_stack


def kl_mutator(
    clean_struc: str,
    init_struc: str,
    seq: str,
    init_seq: str,
    mask: list[str],
    ps: int,
) -> tuple[str, str]:
    """Try kissing-loop sequence replacements from the loaded KL library.

    Kissing-loop regions are identified from bracket/metadata spans and
    candidate loops are rejected when adjacent duplex energies exceed
    ``KL_OFF``. Uses module-level loop data, metadata, fold cache, and random
    state; returns the selected sequence and its ViennaRNA fold.

    Args:
        clean_struc: Target structure for penalty evaluation.
        init_struc: Original structure locating KL spans.
        seq: Sequence whose KL segments are being replaced.
        init_seq: Original sequence (retained for the handler interface).
        mask: Mutation mask (retained for the handler interface).
        ps: Current penalty score (retained for the handler interface).
    Returns:
        Candidate sequence and its predicted structure.
    """
    kl_id,meta_stack = kl_finder(init_struc,seq,kl_meta)
    string_list = list(seq)
    meta_kls = dict(zip(kl_meta,meta_stack))
    ps = 1
    di = 1
    x = 0
    while ps > 0 and di > 0 and len(kl_id)>0:
        #print("starting KL round:",x)
        kl_rejected = True
        while kl_rejected:
            kl_rejected = False
            kl_used = []
            for i in kl_id:
                kl = random.choice(kls)

                string_list[i[0][0]:i[0][1]] = kl[1][1:-1]
                string_list[i[1][0]:i[1][1]] = kl[2][1:-1]
                kl_used.append(kl[1])
                kl_used.append(kl[2])
            used_meta = []
            for i in meta_kls:
                if kl_meta_list[i] in used_meta:
                    continue
                kl = random.choice(kls)
                string_list[meta_kls[i][0]:meta_kls[i][1]] = kl[1][1:-1]
                used_meta.append(i)
                kl_used.append(kl[1])
                try:
                    if kl_meta_list[i] not in used_meta:
                        string_list[meta_kls[kl_meta_list[i]][0]:meta_kls[kl_meta_list[i]][1]] = kl[2][1:-1]
                        kl_used.append(kl[2])
                except KeyError:
                    pass


            for i in range(len(kl_used)):
                for j in range(len(kl_used[i:])):
                    energy = RNA.duplexfold(kl_used[i],kl_used[j]).energy
                    #print(kl_used[i],kl_used[j],energy)
                    if energy > KL_OFF and j == i+1:
                        kl_rejected = True
        seq = "".join(string_list)
        _,ps = penalty_score(seq,clean_struc,bp_map)
        if ps == 0:
            di = RNA.hamming_distance(clean_struc,RNA.fold(seq)[0])
            #print("di = ",di,"PS = ",0)
        else:
            #print("ps != 0",dump)
            pass
        x += 1
        if x > 4068:
            raise Exception("tested all kls")
    return seq, RNA.fold(seq)[0]

def revolver(
    file: str, kl_handler: KLHandler = kl_mutator
,db_file:bool = False) -> tuple[str, str, float, str, float, str, str]:
    """Design a sequence for the blueprint and report folding/quality metrics.

    Initializes module-level caches and tuning state, then runs sequence
    initialization, fold repair, GC/penalty optimization, and the supplied
    kissing-loop handler. Returns sequence, predicted structure, MFE,
    formatted MFE structure, ensemble diversity, problem mask, and original
    sequence. Random mutation and diagnostic output are observable side
    effects.

    Args:
        file: Blueprint path to design against.
        kl_handler: Final KL-sequence optimization callback.
    Returns:
        Designed sequence, predicted structure, MFE, formatted MFE structure,
        ensemble diversity, problem mask, and original sequence.
    """
    
    global bp_map
    global tested_seq
    global FAV_RAD_LEVEL
    global KL_OFF
    global kl_meta
    
    ##print(init_seq)
    FAV_RAD_LEVEL = 15

    KL_MIN = -7.2
    KL_MAX = -10.8
    KL_OFF = -6.0
    inverse_folding = False ## setting this to false will use the old mutator to generate a sequence instead of inverse folding
    global tested_seq
    tested_seq = {}
    global kls
    kls = []
    #print(f"{parent_dir_path}/data/kl_list")
    with open(f"{parent_dir_path}/data/kl_list","r") as f:
         for line in f:
             line_list = line.split(",")
             line_list[0] = line_list[0]
             line_list[2] = line_list[2].strip("\n")
             if float(line_list[0]) >= KL_MAX and float(line_list[0]) <= KL_MIN:
                 kls.append(line_list)

    name,init_seq,init_struc,seq,clean_struc,kl_meta= initlize_structure(file,db_file)
    kl_finder(init_struc,seq,kl_meta)
    print("Setup done")
    bp_map = map_structure(clean_struc) 
    #print(init_seq)
    if set(init_seq) == set(VALID_BASES):
        mfe,feq,ed =compute_ED(seq)
        problem=dir_mutate_mask_gen(clean_struc,clean_struc,seq)
        return seq, clean_struc,mfe,feq,ed,problem,init_seq

    if inverse_folding == True:
        print("starting inverse folding")
        #print(init_seq)
        seq, struc = inverse_fold(init_seq,clean_struc)
        
    else:
        struc = RNA.fold(seq)[0]
        print("Starting mutator 1")
        #print(init_seq)
        struc,seq,_ = mutator(clean_struc,struc,seq,init_seq,5,(0,50,50,0),dir_mutate_mask_gen)

    print("Starting mutator 2")
    #print(init_seq)
    seq,struc = mutator2(clean_struc,seq,init_seq,init_struc)

    print("GC optimization")
    seq,struc,mask,ps = GC_optimize(clean_struc,seq,init_seq,init_struc,struc)
    if seq.count("K") > 0:
        raise Exception("GC")
    print("starting KL finder")
    seq,struc = kl_handler(clean_struc,init_struc,seq,init_seq,mask,ps)

    print("compute ED")
    mfe,feq,min_ed =compute_ED(seq)
    print("Final check of structure")
    problem=dir_mutate_mask_gen(clean_struc,struc,seq)

    print("DONE")
    return seq, struc,mfe,feq,min_ed,problem,init_seq


import cProfile
import pstats
profiler = cProfile.Profile()


if __name__ == "__main__":
    try:
        opts = sys.argv

    except getopt.GetoptError:
            print("Usage: python -m rope.core.revolvr <blueprint-file>")
            sys.exit()
    try:
        revolver(opts[1])

    except IndexError:
        print("No input file was provided.")
