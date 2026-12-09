#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Distributed Python SLURM Array Worker and Dispatcher

Provides an internal ``python -m pyseqrna.utils.slurm_worker`` entry point and
a blocking ``run_python_slurm_tasks`` dispatcher that distributes arbitrary
picklable Python callables (per-sample BAM/FASTQ analyses or per-contrast
enrichment/visualization shards) across HPC compute nodes as a single SLURM
job array via ``CommandExecutor``.

Features:
    - Single SLURM array submission (``0-(N-1)%max_parallel``) across compute nodes
    - Headless ``MPLBACKEND=Agg`` and ``SLURM_CPUS_PER_TASK`` BLAS thread capping
    - Atomic ``.tmp`` -> ``.pkl`` per-task output serialization on shared storage
    - Seamless integration with ``CommandExecutor`` log verification and ``DryRunManager``

:Created: December 8, 2026
:Updated: December 8, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import os
from pathlib import Path
import pickle
import re
import shlex
import shutil
import sys
from typing import TYPE_CHECKING, Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple, Union
import uuid

if TYPE_CHECKING:
    from .command_executor import CommandExecutor
    from .dry_run_manager import DryRunManager


def _configure_worker_runtime_env() -> None:
    """Configure headless plotting and cap numerical thread pools to SLURM allocation."""
    os.environ.setdefault("MPLBACKEND", "Agg")
    raw_cpus = os.environ.get("SLURM_CPUS_PER_TASK", "").strip()
    match = re.match(r"^\d+", raw_cpus)
    thread_cap = str(max(1, int(match.group(0)))) if match and int(match.group(0)) > 0 else "1"
    for env_var in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        os.environ.setdefault(env_var, thread_cap)


def _clean_base_task_label(raw_key: str, index: int) -> str:
    """Normalize an arbitrary task key into a bounded filesystem-safe base stem."""
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", str(raw_key).strip()).strip(".")
    if not cleaned:
        cleaned = f"task_{index}"
    if len(cleaned) > 80:
        cleaned = f"{cleaned[:68]}_{index}"
    return cleaned


def _sanitize_slurm_task_label(
    raw_key: str,
    index: int,
    used: set[str],
    reserved: Optional[set[str]] = None,
) -> str:
    """Convert an arbitrary sample or contrast key into a unique collision-free SLURM task label."""
    cleaned = _clean_base_task_label(raw_key, index)
    if cleaned not in used:
        used.add(cleaned)
        return cleaned

    stem = cleaned[:68]
    suffix = index
    candidate = f"{stem}_{suffix}"
    while candidate in used or (reserved is not None and candidate in reserved):
        suffix += 1
        candidate = f"{stem}_{suffix}"
    used.add(candidate)
    return candidate


def run_python_slurm_tasks(
    tasks: Mapping[str, Tuple[Callable[..., Any], Sequence[Any], Mapping[str, Any]]],
    outdir: Union[str, Path],
    tool_name: str,
    slurm_config: Optional[Dict[str, str]] = None,
    command_executor: Optional[CommandExecutor] = None,
    logger: Optional[Any] = None,
    dry_run_manager: Optional[DryRunManager] = None,
    job_name: str = "pyseqRNA",
    dependency: str = "",
) -> Dict[str, Any]:
    """
    Execute picklable Python callables across SLURM compute nodes and return their results.

    Each entry in ``tasks`` maps ``task_key -> (callable_fn, args_seq, kwargs_dict)``.
    Tasks are serialized to a shared temporary directory inside ``outdir``, executed via
    ``CommandExecutor.execute_slurm`` (which automatically uses a SLURM job array when
    ``len(tasks) > 1``), and waited on synchronously before deserializing results.

    Args:
        tasks: Mapping of task identifier to ``(func, args, kwargs)``.
        outdir: Shared filesystem directory for logs and temporary task manifests.
        tool_name: Stage/tool identifier for SLURM scripts and wrapper logs.
        slurm_config: SLURM resource dictionary (partition, cpus, memory, array_max_parallel, etc.).
        command_executor: Optional existing ``CommandExecutor`` instance.
        logger: Optional ``logging.Logger`` or ``LogManager`` instance.
        dry_run_manager: Optional ``DryRunManager`` for dry-run simulation.
        job_name: Base SLURM job name prefix.
        dependency: Optional upstream SLURM job ID dependency string.

    Returns:
        Dict[str, Any]: Mapping of original ``task_key`` to each callable's return value.
    """
    if not tasks:
        return {}

    from .command_executor import CommandExecutor
    from .log_manager import LogManager

    raw_logger = getattr(logger, "logger", logger) if logger is not None else LogManager().logger
    executor = command_executor or CommandExecutor(logger=raw_logger)

    if dry_run_manager is not None and dry_run_manager.is_enabled():
        simulated_cmds = {
            str(key): f"{shlex.quote(sys.executable)} -m pyseqrna.utils.slurm_worker [{tool_name}:{key}]" for key in tasks
        }
        dry_run_manager.simulate_command_execution(
            stage_name=tool_name,
            commands=simulated_cmds,
            execution_type="slurm",
        )
        return {}

    out_path = Path(outdir).resolve()
    out_path.mkdir(parents=True, exist_ok=True)
    work_dir = out_path / f".slurm_pyworker_{tool_name}_{os.getpid()}_{uuid.uuid4().hex[:8]}"
    work_dir.mkdir(parents=True, exist_ok=True)

    manifest_path = work_dir / "tasks.pkl"
    worker_script = Path(__file__).resolve()
    indexed_tasks: List[Tuple[str, Callable[..., Any], Tuple[Any, ...], Dict[str, Any]]] = []
    result_paths: List[Tuple[str, Path]] = []
    commands: Dict[str, str] = {}
    used_labels: set[str] = set()

    try:
        task_items = list(tasks.items())
        reserved_labels = {_clean_base_task_label(str(k), i) for i, (k, _spec) in enumerate(task_items)}
        for idx, (task_key, spec) in enumerate(task_items):
            func, args, kwargs = spec
            key_str = str(task_key)
            safe_label = _sanitize_slurm_task_label(key_str, idx, used_labels, reserved=reserved_labels)
            result_file = work_dir / f"result_{idx}.pkl"
            indexed_tasks.append((key_str, func, tuple(args), dict(kwargs)))
            result_paths.append((key_str, result_file))
            commands[safe_label] = (
                f"{shlex.quote(sys.executable)} {shlex.quote(str(worker_script))} "
                f"{shlex.quote(str(manifest_path))} {idx} {shlex.quote(str(result_file))}"
            )
        if len(commands) != len(indexed_tasks):
            raise RuntimeError(
                f"Internal SLURM worker label collision: expected {len(indexed_tasks)} unique task commands, got {len(commands)}"
            )

        saved_sys_path = [str(Path(p).resolve()) if p == "" else str(p) for p in sys.path]
        tasks_payload = pickle.dumps(indexed_tasks, protocol=pickle.HIGHEST_PROTOCOL)
        tmp_manifest = work_dir / "tasks.pkl.tmp"
        with open(tmp_manifest, "wb") as handle:
            pickle.dump((saved_sys_path, tasks_payload), handle, protocol=pickle.HIGHEST_PROTOCOL)
        os.replace(tmp_manifest, manifest_path)

        effective_config = dict(slurm_config or {})
        # Python task dispatchers require materialized worker results before continuing.
        effective_config["wait_for_completion"] = "true"

        pending_jobs = executor.execute_slurm(
            commands=commands,
            tool_name=tool_name,
            job_name=job_name,
            outdir=str(out_path),
            dependency=dependency,
            slurm_config=effective_config,
        )
        if pending_jobs:
            raise RuntimeError(
                f"{tool_name} SLURM Python worker tasks returned pending job IDs "
                f"({', '.join(pending_jobs.values())}) before results were materialized."
            )

        collected: Dict[str, Any] = {}
        missing_keys: List[str] = []
        for key_str, result_file in result_paths:
            if not result_file.is_file():
                missing_keys.append(key_str)
                continue
            with open(result_file, "rb") as handle:
                collected[key_str] = pickle.load(handle)

        if missing_keys:
            raise RuntimeError(
                f"{tool_name} SLURM Python worker completed without output payload for: {', '.join(missing_keys)}"
            )

        return collected
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


def main(argv: Optional[Sequence[str]] = None) -> int:
    """CLI entry point executed on compute nodes for a single SLURM array element."""
    _configure_worker_runtime_env()
    args = list(sys.argv[1:] if argv is None else argv)
    if len(args) < 3:
        print(
            "Usage: python -m pyseqrna.utils.slurm_worker <manifest.pkl> <task_index> <result.pkl>",
            file=sys.stderr,
        )
        return 2

    manifest_path = Path(args[0])
    task_index = int(args[1])
    result_path = Path(args[2])

    package_root = str(Path(__file__).resolve().parents[2])
    if package_root not in sys.path:
        sys.path.insert(0, package_root)

    with open(manifest_path, "rb") as handle:
        envelope = pickle.load(handle)

    if isinstance(envelope, tuple) and len(envelope) == 2 and isinstance(envelope[1], (bytes, bytearray)):
        saved_sys_path, tasks_payload = envelope
        for entry in reversed(saved_sys_path):
            if isinstance(entry, str) and entry and entry not in sys.path:
                sys.path.insert(0, entry)
        indexed_tasks = pickle.loads(tasks_payload)
    else:
        indexed_tasks = envelope

    if task_index < 0 or task_index >= len(indexed_tasks):
        raise IndexError(f"Task index {task_index} out of range for manifest with {len(indexed_tasks)} task(s)")

    _task_key, func, call_args, call_kwargs = indexed_tasks[task_index]
    outcome = func(*call_args, **call_kwargs)

    result_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_result = result_path.with_suffix(result_path.suffix + f".{os.getpid()}.tmp")
    with open(tmp_result, "wb") as handle:
        pickle.dump(outcome, handle, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(tmp_result, result_path)
    return 0


__author__ = "Naveen Duhan"


if __name__ == "__main__":
    raise SystemExit(main())
