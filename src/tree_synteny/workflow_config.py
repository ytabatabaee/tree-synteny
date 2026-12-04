"""Configuration for the dependency-scheduled HAL workflow."""

import json
from dataclasses import asdict, dataclass, field
from pathlib import Path


def _natural(name, value, minimum=0, optional=False):
    if value is None and optional:
        return
    if type(value) is not int or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")


@dataclass(frozen=True)
class Terminal:
    method: str = "halsynteny"
    min_block_size: int | None = None
    max_anchor_distance: int | None = None
    chain_min_score: int | None = None
    linear_gap: str | None = None
    net_min_space: int | None = None
    net_min_fill: int | None = None
    net_min_score: int | None = None
    include_haplotypes: bool = False

    def __post_init__(self):
        if self.method not in ("halsynteny", "chain-net"):
            raise ValueError("terminal.method must be halsynteny or chain-net")
        for key, value in asdict(self).items():
            if key not in {"method", "linear_gap", "include_haplotypes"}:
                _natural(f"terminal.{key}", value, optional=True)
        if self.linear_gap not in (None, "medium", "loose"):
            raise ValueError("terminal.linear_gap must be medium, loose, or null")
        if not isinstance(self.include_haplotypes, bool):
            raise TypeError("terminal.include_haplotypes must be a boolean")
        if self.method == "halsynteny" and any(
            value is not None for value in
            (self.chain_min_score, self.linear_gap, self.net_min_space, self.net_min_fill,
             self.net_min_score)
        ):
            raise ValueError("chain and net parameters require terminal.method=chain-net")
        if self.method == "halsynteny" and self.include_haplotypes:
            raise ValueError("terminal.include_haplotypes requires terminal.method=chain-net")
        if self.method == "chain-net" and (self.min_block_size is not None
                                           or self.max_anchor_distance is not None):
            raise ValueError("halSynteny parameters require terminal.method=halsynteny")


@dataclass(frozen=True)
class Reconciliation:
    block_gap_policy: str = "inherited"
    max_merge_gap: int = 0
    max_child_gap: int = 0
    boundary_tolerance: int = 1

    def __post_init__(self):
        if self.block_gap_policy not in ("inherited", "bounded"):
            raise ValueError("reconciliation.block_gap_policy must be inherited or bounded")
        for key in ("max_merge_gap", "max_child_gap", "boundary_tolerance"):
            _natural(f"reconciliation.{key}", getattr(self, key))


@dataclass(frozen=True)
class Filters:
    min_anchor_span_bp: int = 1
    min_leaf_aligned_bp: int = 1
    min_species: int = 1

    def __post_init__(self):
        for key, value in asdict(self).items():
            _natural(f"filters.{key}", value, 1)


@dataclass(frozen=True)
class Resource:
    cpus: int | None = None
    memory: str | None = None
    time: str | None = None

    def __post_init__(self):
        _natural("execution.slurm.cpus", self.cpus, 1, optional=True)
        for key in ("memory", "time"):
            value = getattr(self, key)
            if value is not None and (
                not isinstance(value, str) or not value or any(c.isspace() for c in value)
            ):
                raise ValueError(f"execution.slurm.{key} must be a Slurm resource string")


@dataclass(frozen=True)
class Slurm:
    partition: str | None = None
    account: str | None = None
    default: Resource = field(default_factory=Resource)
    terminal: Resource | None = None
    project: Resource | None = None
    reconcile: Resource | None = None
    finalize: Resource | None = None
    sequence: Resource | None = None

    def __post_init__(self):
        for key in ("partition", "account"):
            value = getattr(self, key)
            if value is not None and (
                not isinstance(value, str) or not value or any(c.isspace() for c in value)
            ):
                raise ValueError(f"execution.slurm.{key} must be a Slurm name")

    def resources(self, stage):
        override = getattr(self, stage) or Resource()
        return Resource(override.cpus or self.default.cpus or 1,
                        override.memory or self.default.memory, override.time or self.default.time)


@dataclass(frozen=True)
class Execution:
    workers: int = 1
    slurm: Slurm = field(default_factory=Slurm)

    def __post_init__(self):
        _natural("execution.workers", self.workers, 1)


@dataclass(frozen=True)
class Output:
    mode: str = "full"

    def __post_init__(self):
        if self.mode not in ("full", "compact"):
            raise ValueError("output.mode must be full or compact")


@dataclass(frozen=True)
class WorkflowConfig:
    terminal: Terminal = field(default_factory=Terminal)
    reconciliation: Reconciliation = field(default_factory=Reconciliation)
    filters: Filters = field(default_factory=Filters)
    execution: Execution = field(default_factory=Execution)
    output: Output = field(default_factory=Output)

    def science(self):
        return {k: asdict(getattr(self, k)) for k in ("terminal", "reconciliation", "filters")}


def _fields(value, cls):
    if not isinstance(value, dict):
        raise TypeError(f"{cls.__name__} configuration must be a JSON object")
    extra = value.keys() - cls.__dataclass_fields__.keys()
    if extra:
        raise ValueError(f"unknown {cls.__name__} settings: {', '.join(sorted(extra))}")
    return value


def load_config(path):
    raw = _fields(json.loads(Path(path).read_text()) if path else {}, WorkflowConfig)
    exec_args = dict(_fields(raw.get("execution", {}), Execution))
    slurm_args = dict(_fields(exec_args.pop("slurm", {}), Slurm))
    for key in ("default", "terminal", "project", "reconcile", "finalize", "sequence"):
        if key in slurm_args:
            slurm_args[key] = Resource(**_fields(slurm_args[key], Resource))
    return WorkflowConfig(
        Terminal(**_fields(raw.get("terminal", {}), Terminal)),
        Reconciliation(**_fields(raw.get("reconciliation", {}), Reconciliation)),
        Filters(**_fields(raw.get("filters", {}), Filters)),
        Execution(**exec_args, slurm=Slurm(**slurm_args)),
        Output(**_fields(raw.get("output", {}), Output)),
    )
