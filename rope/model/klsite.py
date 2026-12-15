

from dataclasses import dataclass


@dataclass(frozen=True)
class KLsite():
    start: int
    side: int
    id: int
    trace_id:int
    type: str