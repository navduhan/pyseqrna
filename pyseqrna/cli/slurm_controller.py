#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Self-Submitting SLURM Controller Helper

When ``pyseqrna --slurm`` is invoked from an HPC login shell (where ``SLURM_JOB_ID``
is unset and ``--dryrun`` is disabled), this helper validates required input paths
and SLURM controller reachability upfront, submits the coordinator workflow itself
as a dedicated SLURM batch job, prints the job ID and log location, and exits cleanly.

:Created: December 8, 2026
:Updated: December 8, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import shlex
import shutil
import sys
from typing import Any, Dict, List, Optional, Sequence
import uuid

from ..utils.command_executor import CommandExecutor
from ..utils.file_manager import FileManager
from ..utils.log_manager import LogManager

CONTROLLER_BOOTSTRAP_MARKER = ".pyseqrna_controller_bootstrap"


def should_submit_slurm_controller(args: argparse.Namespace) -> bool:
    """Return True when the CLI should submit the main workflow coordinator to SLURM."""
    if not bool(getattr(args, "slurm", False)):
        return False
    if bool(getattr(args, "dryrun", False)):
        return False
    if not bool(getattr(args, "slurm_submit_controller", True)):
        return False
    if os.environ.get("SLURM_JOB_ID"):
        return False
    if os.environ.get("PYSEQRNA_CONTROLLER_SUBMITTED"):
        return False
    return True


def _validate_controller_inputs(args: argparse.Namespace) -> None:
    """Fail fast on missing required input paths before queueing a SLURM coordinator job."""
    checks = (
        ("input_file", getattr(args, "input_file", None), True),
        ("samples_path", getattr(args, "samples_path", None), False),
        ("reference_genome", getattr(args, "reference_genome", None), True),
        ("feature_file", getattr(args, "feature_file", None), True),
    )
    missing = []
    for label, raw_path, must_be_file in checks:
        if not raw_path:
            missing.append(f"{label} (not set)")
            continue
        path_obj = Path(str(raw_path))
        if not path_obj.exists():
            missing.append(f"{label}: {path_obj}")
        elif must_be_file and not path_obj.is_file():
            missing.append(f"{label} (not a file): {path_obj}")
        elif not must_be_file and not path_obj.is_dir():
            missing.append(f"{label} (not a directory): {path_obj}")
    if missing:
        raise FileNotFoundError(
            "Cannot submit PySeqRNA SLURM controller because required input path(s) were not found: " + "; ".join(missing)
        )


def submit_slurm_controller(
    args: argparse.Namespace,
    argv: Optional[Sequence[str]] = None,
    logger: Optional[Any] = None,
) -> int:
    """
    Submit the full PySeqRNA pipeline run as a SLURM coordinator job.

    Args:
        args: Parsed full-pipeline CLI namespace.
        argv: Original CLI arguments (defaults to ``sys.argv[1:]``).
        logger: Optional ``LogManager`` or ``logging.Logger`` instance.

    Returns:
        int: Process exit code (``0`` on successful submission/completion).
    """
    _validate_controller_inputs(args)

    raw_logger = getattr(logger, "logger", logger) if logger is not None else LogManager().logger
    timeout_hours = float(getattr(args, "slurm_wait_timeout_hours", 72.0) or 72.0)
    timeout_seconds = max(1, int(timeout_hours * 3600))
    executor = CommandExecutor(logger=raw_logger, slurm_wait_timeout_seconds=timeout_seconds)

    partition = getattr(args, "slurm_partition", None) or os.environ.get("SLURM_JOB_PARTITION") or "compute"
    executor.validate_slurm_environment(partition=partition)

    requested_outdir = Path(str(getattr(args, "outdir", "pySeqRNA_results") or "pySeqRNA_results")).resolve()
    outdir_preexisted = requested_outdir.exists()
    resume_stage = str(getattr(args, "resume", "all") or "all")
    force_overwrite = bool(getattr(args, "force", False))

    if outdir_preexisted and resume_stage == "all":
        resolved_dir = FileManager(logger=raw_logger).create_main_output_directory(
            str(requested_outdir),
            dry_run=False,
            force_overwrite=force_overwrite,
            allow_prompt=sys.stdin.isatty(),
        )
        outdir = Path(resolved_dir).resolve()
        if outdir != requested_outdir:
            outdir_preexisted = False
    else:
        outdir = requested_outdir

    logs_dir = outdir / "logs"
    bootstrap_token = uuid.uuid4().hex

    raw_argv = list(sys.argv[1:] if argv is None else argv)
    forwarded_argv: List[str] = [
        tok for tok in raw_argv if tok not in {"--slurm-submit-controller", "--slurm-wait-controller"}
    ]
    if outdir != requested_outdir:
        forwarded_argv.extend(["--outdir", str(outdir)])
    forwarded_argv.append("--no-slurm-submit-controller")

    cwd_quoted = shlex.quote(os.getcwd())
    cli_cmd = " ".join(shlex.quote(tok) for tok in [sys.executable, "-m", "pyseqrna", *forwarded_argv])
    inner_command = (
        f"cd {cwd_quoted} && export PYSEQRNA_CONTROLLER_SUBMITTED=1 "
        f"&& export PYSEQRNA_CONTROLLER_BOOTSTRAP={shlex.quote(bootstrap_token)} && {cli_cmd}"
    )

    req_threads = getattr(args, "threads", None)
    req_task_cpus = int(getattr(args, "slurm_cpus_per_task", 0) or 0)
    controller_cpus = max(1, int(req_threads if req_threads is not None else (req_task_cpus or 4)))

    req_mem = getattr(args, "memory", None)
    req_task_mem = int(getattr(args, "slurm_memory_per_task", 0) or 0)
    controller_mem = max(8, int(req_mem if req_mem is not None else (req_task_mem or 16)))

    wait_controller = bool(getattr(args, "slurm_wait_controller", False))
    slurm_config: Dict[str, str] = {
        "partition": str(partition),
        "time": str(getattr(args, "slurm_time", None) or "72:00:00"),
        "cpus": str(controller_cpus),
        "memory": str(controller_mem),
        "ntasks": "1",
        "use_array": "false",
        "wait_for_completion": "true" if wait_controller else "false",
        "wait_timeout_seconds": str(timeout_seconds),
    }
    for attr, key in (("slurm_account", "account"), ("slurm_email", "email"), ("slurm_qos", "qos")):
        val = getattr(args, attr, None)
        if val:
            slurm_config[key] = str(val)

    submit_config = dict(slurm_config)
    submit_config["wait_for_completion"] = "false"

    try:
        logs_dir.mkdir(parents=True, exist_ok=True)
        (logs_dir / CONTROLLER_BOOTSTRAP_MARKER).write_text(f"{bootstrap_token}\n", encoding="utf-8")
        job_ids = executor.execute_slurm(
            commands={"pyseqrna": inner_command},
            tool_name="controller",
            job_name="pyseqrna",
            outdir=str(outdir),
            slurm_config=submit_config,
        )
    except Exception:
        has_controller_log = (logs_dir / "pyseqrna_controller.slurm.out").exists()
        top_entries = {p.name for p in outdir.iterdir()} if outdir.is_dir() else set()
        if not outdir_preexisted and not has_controller_log and not (top_entries - {"logs"}):
            shutil.rmtree(outdir, ignore_errors=True)
        raise

    out_log = logs_dir / "pyseqrna_controller.slurm.out"
    job_id = job_ids.get("pyseqrna", "submitted")
    if wait_controller:
        print(
            f"Submitted PySeqRNA as SLURM controller job {job_id}; waiting for completion (logs in {out_log})",
            flush=True,
        )
        check_interval = int(os.environ.get("PYSEQRNA_SLURM_CHECK_INTERVAL", slurm_config.get("check_interval", 60)))
        initial_delay = int(os.environ.get("PYSEQRNA_SLURM_INITIAL_DELAY", slurm_config.get("initial_delay", 10)))
        executor._wait_for_slurm_jobs(
            job_ids,
            logs_dir,
            "controller",
            check_interval=max(1, check_interval),
            initial_delay=max(0, initial_delay),
            max_wait_seconds=timeout_seconds,
            submission_tokens=dict(executor._last_submission_tokens),
        )
        print(f"PySeqRNA SLURM controller completed; logs in {out_log}", flush=True)
    else:
        print(f"Submitted PySeqRNA as SLURM controller job {job_id}; output in {out_log}", flush=True)
    return 0


__author__ = "Naveen Duhan"
