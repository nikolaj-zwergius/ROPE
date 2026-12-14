import sys
import os
from pathlib import Path
import concurrent.futures
import rope.core.revolvr as revolvr
from rnaio import trace_analysis_out, trace_seq_into_backbone
from rope.io.structure_printers import save_revolver_output, save_revolver_output_db
from rope.utils.cli_helper import WideFormatter
import argparse

def batch_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
    prog="rope-fold",
    description="Batch sequence prediction from blueprint",
    formatter_class=WideFormatter
    )
    
    parser.add_argument(
        "file",
        nargs="?",
        metavar="input file",
        help="Input file. If none is provided, all valid files in the current folder will be processed."
    )

    parser.add_argument(
        "-r",
        nargs="?",
        const=1,
        metavar="Runs",
        help="Number of runs per input file"
    )

    parser.add_argument(
        "-w",
        nargs="?",
        const= 1,
        metavar="Workers/threads",
        help="Number of workers/threads assigned to the job"
    )

    parser.add_argument(
        "-d",
        action="store_true",
        help="set if the input file is a dotbracket file with sequnce restraint"
        
    )


    return parser

def _run_revolver_task(task: tuple[str, int, str,bool]) -> None:
    file_path, run_index, output_root,db_file = task
    input_path = Path(file_path)
    output_dir = Path(output_root) / input_path.stem

    seq, struc, mfe, feq, ed, problem,init_seq = revolvr.revolver(str(input_path),db_file=db_file)
    if db_file:
        save_revolver_output_db(output_dir, run_index, str(input_path), seq, struc, mfe, feq, ed,init_seq)
        return
    new_pattern = trace_seq_into_backbone(seq, str(input_path))
    analysis_values = trace_analysis_out(None, None, out=False, input_grid=new_pattern)
    assert analysis_values is not None
    save_revolver_output(output_dir, run_index, str(input_path), seq, struc, mfe, feq, ed, problem,init_seq,analysis_values)


def run_revolvers(files: list[str], runs_per_file: int = 1, output_root: str|Path = "revolver_outputs", max_workers: int|None = None,db_file:bool = False) -> None:
    root_dir = Path(output_root)
    root_dir.mkdir(parents=True, exist_ok=True)
    tasks = []
    for file_path in files:
        input_path = Path(file_path)
        if not input_path.is_file():
            raise FileNotFoundError(f"Input file not found: {input_path}")
        for run_index in range(1, runs_per_file + 1):
            tasks.append((str(input_path), run_index, str(root_dir),db_file))
    print(f"Running revolver on {len(files)} files with {runs_per_file} runs each, using {max_workers or 'default'} workers.")
    with concurrent.futures.ProcessPoolExecutor(max_workers=max_workers) as executor:
        for _ in executor.map(_run_revolver_task, tasks):
            pass

def main() -> None:
    wd = os.getcwd()
    out_folder = Path(wd+"/revolver_outputs")

    args = batch_parser().parse_args(sys.argv[1:])
    file_args = []
    runs = 1
    max_workers = None
    db_file = False
    if args.d:
        db_file = True
    if args.w:
        max_workers = int(args.w)
    if args.r:
        runs = int(args.r)
    if args.file is None or args.file == "*":
        for file in os.listdir():
            if not file.endswith(".txt"):
                continue
            else:
                file_args.append(file)
    else:
        file_args.append(args.file)
    print("starting")
    run_revolvers(file_args, runs_per_file=runs, max_workers=max_workers,output_root=out_folder,db_file=db_file)
    print("done")
    
if __name__ == "__main__":
    main()
