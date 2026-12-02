
from rope.core.trace_logic import generate_np_pattern,trace_backbone
from rope.utils.dim3_utils import umeyama
from rope.core.Build_logic import RNAbuild




def run_RNAbuild(blueprint_file: str, output_path: str) -> None:
    RNAbuild(blueprint_file, output_path)

umeyama = umeyama