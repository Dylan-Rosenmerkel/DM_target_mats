"""Resumable workflow DAG. A Step declares inputs, a run() that launches a backend job, and parse()."""
from dataclasses import dataclass, field
from typing import Callable
from .cache import RunCache


@dataclass
class Step:
    name: str
    inputs: dict
    run: Callable[[dict], dict]          # returns raw outputs (paths, logs)
    parse: Callable[[dict], dict]        # returns parsed results (gap, energies, ...)
    deps: list = field(default_factory=list)


class Workflow:
    def __init__(self, steps, cache: RunCache):
        self.steps, self.cache = steps, cache

    def execute(self):
        results = {}
        for st in self.steps:                         # steps are given in topological order
            inp = dict(st.inputs, **{d: results[d] for d in st.deps})
            k = self.cache.key(st.name, inp)
            hit = self.cache.get(k)
            if hit and hit.get("status") == "done":
                results[st.name] = hit["parsed"]; continue
            raw = st.run(inp); parsed = st.parse(raw)
            self.cache.put(k, {"status": "done", "raw": raw, "parsed": parsed})
            results[st.name] = parsed
        return results
