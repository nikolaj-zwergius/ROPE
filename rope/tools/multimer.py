
import argparse
import concurrent.futures
from pathlib import Path
from rope.utils.cli_helper import WideFormatter
import sys
from rope.utils.temp_files import cleanup_temp_files, make_temp_files
from rope.core.revolvr import revolver,KLHandler, compute_ED, dir_mutate_mask_gen
from rope.io.structure_printers import save_multimer_output
from rnaio import trace_analysis_out,parse_header,trace_seq_into_backbone,trace_backbone,generate_np_pattern
from rope.utils.kl_sample_gen import load_compatibility_file, generate_kl_sample
from rope.definitions.rope_def import kl_meta_list
import RNA
import random
from itertools import permutations
from copy import deepcopy
from rope.model.klsite import KLsite
from math import factorial




def multimer_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
    description="Make multiple blueprints that interact with each other",
    prog="rope-multimer",
    formatter_class=WideFormatter
    )

    parser.add_argument(
        "file",
        metavar="input file",
        help="Input blueprint file"
    )

    parser.add_argument(
        "-r",
        nargs="?",
        default=1,
        metavar="Runs",
        help="Number of runs per input file"
    )

    parser.add_argument(
        "-w",
        nargs="?",
        const=1,
        metavar="Workers/threads",
        help="Number of workers/threads assigned to the job"
    )

    return parser


def kl_check_bypass(
    clean_struc: str,
    init_struc: str,
    seq: str,
    init_seq: str,
    mask: str,
    ps: int,
) -> tuple[str, str]:
    return seq, RNA.fold(seq)[0]


def find_meta_kl(traces,meta_string) -> list[KLsite]:
    meta_index = 0
    kl_sites = []
    for trace_id, trace in enumerate(traces):
        for id, ch in enumerate(trace):
            if trace[id:id+6] != "@@@@@@":
                continue
            
            meta_id:str = meta_string[meta_index]
            if meta_id.isalpha():
                side = 0
                site_id = int(kl_meta_list[meta_id])
            else:
                side = 1
                site_id = int(meta_id)

            meta_index += 1
            kl_sites.append(KLsite(id,side,site_id,trace_id,"180"))
    return kl_sites

def find_normal_kl(traces,seq) -> list[KLsite]:
    start_id = 10
    kl_sites:list[KLsite] = []
    kl_stack = []
    for trace_id, trace in enumerate(traces):
        for id, ch in enumerate(trace):
            if trace[id:id+6] == "[[[[[[" and set(seq[trace_id][id:id+6]) == {"N"}:
                kl_sites.append(KLsite(id,0,start_id,trace_id,"180"))
                kl_stack.append(start_id)
                start_id += 1
            elif trace[id:id+6] == "]]]]]]" and set(seq[trace_id][id:id+6]) == {"N"}:
                kl_sites.append(KLsite(id,1,kl_stack.pop(),trace_id,"180"))
    return kl_sites


def multimer_revolver(
    temp_files: list[str], kl_handler: KLHandler = kl_check_bypass
) -> tuple[list[str], list[str], list[float], list[float], list[float], list[str], list[str]]:
    """Design mutually compatible sequences for the supplied temporary blueprints.

    Returns parallel per-blueprint lists of sequences, structures, energies,
    frequencies, ensemble diversities, problem masks, and initial sequences.
    """


    meta_kl_pattern = []
    
    
    patterns = []
    traces = []
    init_seqs = []
    for temp_file in temp_files:
        pattern = generate_np_pattern(temp_file)
        patterns.append(pattern)
        head = parse_header(temp_file)[1]
        meta_kl_pattern.append(head)
        traces.append(trace_backbone(pattern,header=head)[1])
        init_seqs.append(trace_backbone(pattern,header=head))
    pure_trace = deepcopy(traces)

    meta_string = "".join(meta_kl_pattern)

    kl_sites = find_meta_kl(traces,meta_string)
    kl_sites.extend(find_normal_kl(traces,init_seqs))

    seen_id = []
    for site in kl_sites:
        if site.id not in seen_id:
            seen_id.append(site.id)


    kl_number = len(seen_id)
    compat,kl_lookup = load_compatibility_file()
    sample = generate_kl_sample(kl_number,compat)


    init_results = []
    for j, file in enumerate(temp_files):        
        init_results.append(revolver(file, kl_handler=kl_handler,kl_check_skip=True)) ## seq, struc,mfe,feq,min_ed,problem,init_seq




    seq = []
    for j in range(len(init_results)):
        seq.append(list(init_results[j][0]))

    
    best_score = float("inf")
    best_seqs = []

    max_permutaions = factorial(kl_number)
    permutations = set()
    target_perm = min(100,max_permutaions)
  

    while len(permutations) < target_perm and kl_number>0:
        permutations.add(tuple(random.sample(sample, k=len(sample))))
    total_eval = 0
    early = [0,0,0,0]
    for candidate in permutations:
      
        test_seqs = []
        test_eds = []
        test_feq =[]
        assignments = {}
        
        slot = 0
        for site in kl_sites:
            if (site.id,site.side) in assignments:
                continue
            elem = candidate[slot]
            if site.side == 0:
                partner = 1
            else:
                partner = 0
            assignments[(site.id,site.side)] = list(kl_lookup[elem][0][3:9])
            assignments[(site.id,partner)] = list(kl_lookup[elem][1][3:9])
            slot += 1


        for site in kl_sites:
            seq[site.trace_id][site.start:site.start+6] = assignments[(site.id,site.side)]

        score = 0
        for j, trace in enumerate(traces):
            total_eval += 1
            seq_list = seq[j]
            test_seqs.append("".join(seq_list))
            mfe,feq,ed = compute_ED("".join(seq_list))
            test_eds.append(ed)
            test_feq.append(feq)

            score = 1/float(feq)*float(ed)  
            if score >= best_score:
                early[j] += 1
                break

        if score < best_score:
            best_score = score
            best_seqs = test_seqs.copy()

    if kl_number == 0:
        for i, trace in enumerate(traces):
            best_seqs.append(seq[i])

    print(f"Permutaions: {target_perm}")
    print(f"Evaluations: {total_eval}")
    print(f"Early terminations: {early}")

            




    multimer_seq = []
    multimer_struc = []
    multimer_mfe = []
    multimer_feq = []
    multimer_ed = []
    multimer_problem = []
    multimer_init_seq = []
    for i, result in enumerate(init_results):
        seq_string = "".join(best_seqs[i])
        mfe,feq,ed = compute_ED(seq_string)
        struc, mfe = RNA.fold(seq_string)

        ## seq, struc,mfe,feq,min_ed,problem,init_seq
        
        clean_struct = pure_trace[i].replace("[",".").replace("{",".").replace("}",".").replace("]",".")
        problem = dir_mutate_mask_gen(clean_struct,struc,seq_string)

        multimer_seq.append(seq_string)
        multimer_struc.append(struc)
        multimer_mfe.append(mfe)
        multimer_feq.append(feq)
        multimer_ed.append(ed)
        multimer_problem.append(problem)
        multimer_init_seq.append(result[-1])


    return multimer_seq, multimer_struc, multimer_mfe, multimer_feq, multimer_ed, multimer_problem, multimer_init_seq


def multimer_run_revolver_task(task: tuple[list[str], int, str, int]) -> None:
    """Run and save one multimer prediction task in a worker process."""
    temp_files, run_index, folder, output_id = task

    patterns = []
    for temp_file in temp_files:
        pattern = generate_np_pattern(temp_file)
        patterns.append(pattern)

            
    multimer_seq, multimer_struc, multimer_mfe, multimer_feq, multimer_ed, multimer_problem, multimer_init_seq = multimer_revolver(temp_files, kl_handler=kl_check_bypass)

    score = 0
    for i in range(len(multimer_feq)):
        score += 1/multimer_feq[i]*multimer_ed[i]

    for i in range(len(patterns)):
        new_pattern = trace_seq_into_backbone(multimer_seq[i], str(temp_files[i]))
        analysis_values = trace_analysis_out(None, None, out=False, input_grid=new_pattern)
        assert analysis_values is not None
        save_multimer_output(
            output_dir=Path(folder) / f"id_{output_id}" / f"score_{score:.2f}_run_{run_index}",
            run_index=run_index,
            input_file=str(temp_files[i]),
            seq=multimer_seq[i],
            struc=multimer_struc[i],
            mfe=multimer_mfe[i],
            feq=multimer_feq[i],
            ed=multimer_ed[i],
            problem_mask=multimer_problem[i],
            init_seq=multimer_init_seq[i],
            analysis_values=analysis_values,
        )


def run_multimers(
    file: str,
    runs: int = 1,
    output_root: str | Path = "multimer_output",
    max_workers: int | None = None,
) -> None:
    """Run multimer predictions in parallel under a shared output identifier.

    The input is a multi-blueprint text file with each blueprint introduced by
    a ``>`` header. Temporary blueprint files are removed even if a worker fails.
    """
    output_id = random.getrandbits(8)
    blueprints = []
    blueprint_names = []
    index = -1
    with open(file) as input_file:
        for line in input_file:
            if line.startswith(">"):
                blueprints.append([])
                blueprint_names.append(line.strip(">").strip())
                index += 1
            else:
                blueprints[index].append(line)

    temp_files = make_temp_files(blueprints, blueprint_names, temp_id=str(output_id))
    tasks = [
        (temp_files, run_index, str(output_root), output_id)
        for run_index in range(runs)
    ]
    try:
        with concurrent.futures.ProcessPoolExecutor(max_workers=max_workers) as executor:
            for _ in executor.map(multimer_run_revolver_task, tasks):
                pass
    finally:
        cleanup_temp_files(temp_files)


def main() -> None:
    args = multimer_parser().parse_args(sys.argv[1:])
    max_workers = int(args.w) if args.w else None
    run_multimers(args.file, runs=int(args.r), max_workers=max_workers)
    






if __name__ == "__main__":
      main()
