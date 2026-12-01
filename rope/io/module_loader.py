from pathlib import Path
from typing import Any

from rope.io.toml_io import load_toml
from rope.model.Module import Module, segmented_motif3D
from rope.definitions.rope_def import ROOT


def load_module(path: str | Path, wanted_variant: str) -> Module | segmented_motif3D:
    """Load a module definition and its requested variant from the RNA library.

    Relative ``path`` values are resolved under the library's module directory.
    The TOML's ``module.type`` selects a regular or segmented module. The
    ``default`` table is used for the requested ``"default"`` variant when no
    matching entry exists; other missing variants raise ``KeyError``. An
    unrecognized module type raises ``TypeError``.
    """
    path =  ROOT/"data/RNA_lib/modules"/path
    toml = load_toml(path/"module.toml")
    meta: dict[str, Any] = toml.get("metadata",{})
    module: dict[str, Any] = toml.get("module",{})
    variant: dict[str, Any] = toml.get("variant",{}).get(wanted_variant,{})
    if variant == {}:
        defualt = toml.get("default",{})
        if wanted_variant == "default":
            variant = defualt
        if variant == {}:
            raise KeyError("Invalid ligand given")

    name = meta.get("name","")
    symbol = module.get("symbol","")
    sequence= module.get("sequence",None)
    priority = int(module.get("priority",0))
    nonstandard = bool(module.get("nonstandard",False))
    file = path/variant.get("file","")
    module_type= module.get("type")
    ligand = variant.get("ligand",None)


    if module_type == "module":
        mod =Module(name,file,symbol,sequence,priority,nonstandard,ligand)
    elif module_type == "segmented":
        sequence = module.get("segments",[])
        spacer = module.get("spacer",[])
        mod = segmented_motif3D(name,file,symbol,sequence,spacer,priority,ligand)
    else:
        raise TypeError("No valid type for module is given")
    return mod