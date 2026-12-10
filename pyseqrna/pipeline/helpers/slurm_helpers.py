#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA SLURM Resource Scheduling and Execution Record Helpers

This module provides SLURM configuration generation, sample-parallel resource sizing
for local and HPC array tasks, blocking job wait wrappers, internal telemetry tracking,
and structured JSON reproducibility run-record serialization for ``Pipeline``.

Features:
    - ``slurm.ini`` writing and partition validation via ``ResourceManager`` and ``CommandExecutor``
    - Stage-aware per-task CPU and memory defaults for sample-level SLURM job arrays
    - Blocking SLURM job completion polling with configurable wall-clock timeout
    - Reproducibility ``pyseqrna_run_record.json`` and report-config metadata serialization

Dependencies:
    - Python packages: datetime, json, numpy, pathlib, platform, subprocess, typing
    - Internal modules: pyseqrna.__version__

Classes / Functions / Exceptions:
    - SlurmHelpersMixin: Mixin supplying SLURM scheduling and run-record methods to ``Pipeline``.

:Created: December 15, 2025
:Updated: September 28, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from datetime import datetime
import json
import os
from pathlib import Path
import platform
import subprocess
from typing import TYPE_CHECKING, Any, Dict, List, Optional, Tuple, Union

import numpy as np

from ...__version__ import __version__

if TYPE_CHECKING:
    from ...utils import CheckpointManager, CommandExecutor, LogManager, ResourceManager
    from ...utils.dry_run_manager import DryRunManager
    from ..pipeline import _RawLoggerAdapter


_REPORT_CONFIG_KEYS: Tuple[str, ...] = (
    "threads",
    "memory",
    "local_jobs",
    "resume_policy",
    "dryrun",
    "force_paired",
    "force_single_end",
    "species",
    "organism_type",
    "source",
    "ensembl_assembly",
    "ensembl_version",
    "xref_file",
    "go_obo_file",
    "add_gene_names",
    "quality_tool",
    "quality_trim",
    "skip_quality",
    "trimming_tool",
    "skip_trim",
    "alignment_tool",
    "skip_alignment",
    "alignment_stats",
    "alignment_stats_source",
    "quant_method",
    "quantification_tool",
    "quantification_annotation",
    "downstream_count_source",
    "quant_overlap_mode",
    "quant_stranded",
    "quant_min_mapq",
    "quant_multimap_mode",
    "skip_quantification",
    "mmg_min_count",
    "mmg_percent_sample",
    "mmg_feature",
    "mmg_min_overlap",
    "mmg_fraction_overlap",
    "mmg_include_ambiguous_unique",
    "mmg_collapse_contained_groups",
    "mmg_stranded",
    "mmg_export_fasta",
    "normalize_counts",
    "normalization_method",
    "skip_normalization_plots",
    "run_clustering",
    "cluster_target",
    "cluster_method",
    "cluster_count",
    "cluster_metric",
    "cluster_linkage",
    "cluster_top_variable",
    "cluster_scale",
    "run_coexpression",
    "coexpression_tool",
    "diffexp_tool",
    "diffexp_normalization",
    "diffexp_abundance",
    "diffexp_dispersion",
    "diffexp_test",
    "diffexp_shrinkage",
    "diffexp_filter_by_expr",
    "skip_diffexp",
    "fdr_threshold",
    "log2fc_threshold",
    "pvalue_threshold",
    "subset",
    "pca_plot",
    "tsne_plot",
    "volcano_plot",
    "ma_plot",
    "deg_heatmap",
    "heatmap_top_genes",
    "sample_qc_plot",
    "rle_plot",
    "de_diagnostic_plots",
    "volcano_label_top_n",
    "venn",
    "upset",
    "upset_min_intersection",
    "upset_max_intersections",
    "venn_comparisons",
    "venn_label",
    "stringtie_summary_plot",
    "gene_ontology",
    "kegg_pathway",
    "reactome_pathway",
    "interpro_domains",
    "anatomy_ontology",
    "skip_functional_annotation",
    "go_pvalue_threshold",
    "kegg_pvalue_threshold",
    "go_fdr_threshold",
    "kegg_fdr_threshold",
    "enrichment_direction",
    "run_gsea",
    "slurm",
    "slurm_partition",
    "slurm_account",
    "slurm_time",
    "slurm_email",
    "slurm_qos",
    "slurm_array_max_parallel",
    "slurm_cpus_per_task",
    "slurm_memory_per_task",
    "slurm_wait_timeout_hours",
    "slurm_submit_controller",
    "slurm_wait_controller",
    "config_file",
    "param_dir",
)


class SlurmHelpersMixin:
    """
    Mixin providing SLURM job scheduling, parallel resource sizing, and run-record serialization.
    """

    logger: Union[LogManager, _RawLoggerAdapter]
    resource_manager: ResourceManager
    command_executor: CommandExecutor
    checkpoint_manager: Optional[CheckpointManager]
    dry_run_manager: DryRunManager
    input_file: str
    samples_path: str
    reference_genome: str
    feature_file: str
    output_dir: str
    threads: int
    memory: int
    local_jobs: int
    slurm: bool
    slurm_partition: Optional[str]
    slurm_account: Optional[str]
    slurm_time: Optional[str]
    slurm_email: Optional[str]
    slurm_qos: Optional[str]
    slurm_array_max_parallel: int
    slurm_cpus_per_task: int
    slurm_memory_per_task: int
    slurm_wait_timeout_hours: float
    resume: str
    resume_policy: str
    dryrun: bool
    quality_tool: str
    trimming_tool: str
    alignment_tool: str
    transcript_assembler: str
    quant_method: str
    normalization_method: str
    diffexp_tool: str
    enable_multimapped_groups: bool
    enable_transcript_assembly: bool

    def _setup_slurm_config(self) -> None:
        """Generate ``slurm.ini`` in the output directory and validate the SLURM environment."""
        try:
            self.logger.info("Setting up SLURM configuration")
            memory_mb = self.threads * 8000

            slurm_config_path = self.resource_manager.write_slurm_ini(
                partition=self.slurm_partition if self.slurm_partition else "NA",
                cpus=self.threads,
                memory=memory_mb,
                ntasks=1,
                account=self.slurm_account if self.slurm_account else "",
                time=self.slurm_time if self.slurm_time else "24:00:00",
                email=self.slurm_email if self.slurm_email else "",
                qos=self.slurm_qos if self.slurm_qos else "",
                output_dir=self.output_dir,
            )

            self.logger.info(f"SLURM configuration created: {slurm_config_path}")

            slurm_params = []
            if self.slurm_partition:
                slurm_params.append(f"partition={self.slurm_partition}")
            if self.slurm_account:
                slurm_params.append(f"account={self.slurm_account}")
            if self.slurm_time:
                slurm_params.append(f"time={self.slurm_time}")
            if self.slurm_email:
                slurm_params.append(f"email={self.slurm_email}")
            if self.slurm_qos:
                slurm_params.append(f"qos={self.slurm_qos}")

            if slurm_params:
                self.logger.info(f"SLURM parameters: {', '.join(slurm_params)}")

            if not self.dryrun:
                self.command_executor.validate_slurm_environment(partition=self.slurm_partition)

        except Exception as exc:
            self.logger.error(f"SLURM configuration setup failed: {exc}")
            raise

    def _get_slurm_config(self) -> Dict[str, str]:
        """Return SLURM settings dictionary used by modules that submit internal jobs."""
        config = {
            "partition": self.slurm_partition or "compute",
            "time": self.slurm_time or "24:00:00",
            "memory": str(self.memory or 16),
            "cpus": str(self.threads or 1),
            "ntasks": "1",
            "wait_timeout_seconds": str(int(float(self.slurm_wait_timeout_hours) * 3600)),
        }
        if self.slurm_account:
            config["account"] = self.slurm_account
        if self.slurm_email:
            config["email"] = self.slurm_email
        if self.slurm_qos:
            config["qos"] = self.slurm_qos
        return config

    def _get_sample_parallel_resources(self, stage_name: str, task_count: int) -> Tuple[int, Dict[str, str]]:
        """
        Return per-task CPU threads and SLURM config for sample-parallel stages.

        Pipeline-level ``threads`` and ``memory`` are reserved for single jobs such
        as index building. Sample-level arrays use explicit per-task resources so
        users can control scheduler pressure predictably.

        Args:
            stage_name: Stage or tool identifier used for default resource lookup.
            task_count: Number of sample-level tasks scheduled in the batch.

        Returns:
            Tuple[int, Dict[str, str]]: ``(cpus_per_task, execution_config_dict)``.
        """
        base_config = self._get_slurm_config()
        if not self.slurm:
            local_jobs = max(1, min(self.local_jobs, max(1, int(task_count or 1))))
            cpus_per_task = max(1, int(self.threads or 1) // local_jobs)
            base_config.update({"local_jobs": str(local_jobs), "cpus": str(cpus_per_task)})
            self.logger.info(
                f"{stage_name} local resources: {task_count} task(s), "
                f"local_jobs={local_jobs}, threads_per_task={cpus_per_task}"
            )
            return cpus_per_task, base_config

        default_cpus, default_memory = self._get_stage_slurm_defaults(stage_name)
        cpus_per_task = max(1, int(self.slurm_cpus_per_task or default_cpus))
        memory_per_task = max(1, int(self.slurm_memory_per_task or default_memory))
        max_parallel = max(1, int(self.slurm_array_max_parallel or 10))
        max_parallel = min(max_parallel, max(1, task_count))

        base_config.update(
            {
                "cpus": str(cpus_per_task),
                "memory": str(memory_per_task),
                "array_max_parallel": str(max_parallel),
            }
        )

        self.logger.info(
            f"{stage_name} SLURM array resources: {task_count} task(s), "
            f"max_parallel={max_parallel}, cpus_per_task={cpus_per_task}, "
            f"memory_per_task={memory_per_task}GB"
        )
        return cpus_per_task, base_config

    def _get_stage_slurm_defaults(self, stage_name: str) -> Tuple[int, int]:
        """Return default ``(cpus, memory_gb)`` per sample-array task for a given stage."""
        stage = stage_name.lower()
        if "fastqc" in stage:
            return 2, 8
        if any(
            token in stage
            for token in (
                "trimming_stats",
                "trim_stats",
                "alignment_stats",
                "pyfeatcount",
                "htseq",
                "pymmg",
                "multimapped_groups",
                "annotation",
                "gene_ontology",
                "pathway_enrichment",
                "reactome",
                "interpro",
                "anatomy",
                "visualization",
            )
        ):
            return 2, 8
        if "featurecounts" in stage:
            return 4, 16
        if "trim" in stage or "trimmomatic" in stage or "flexbar" in stage:
            return 4, 16
        if "bam_preparation" in stage:
            return 8, 32
        if "stringtie" in stage or "transcript_assembly" in stage:
            return 8, 32
        if "star" in stage and "alignment" in stage:
            return 8, 64
        if any(tool in stage for tool in ("hisat2", "bowtie2", "bwa", "minimap2")):
            return 8, 32
        return 4, 16

    def wait_for_slurm_jobs(self, job_ids: Dict[str, str], tool_name: str) -> None:
        """
        Wait for submitted SLURM jobs to complete before advancing downstream stages.

        Args:
            job_ids: Mapping of sample/task name to submitted SLURM job ID.
            tool_name: Name of the tool or stage for log routing and diagnostics.
        """
        logs_dir = Path(self.output_dir) / "logs"
        if tool_name == "coexpression":
            logs_dir = Path(self.output_dir) / "5.Coexpression" / "logs"

        if not self.dryrun:
            logs_dir.mkdir(parents=True, exist_ok=True)

        check_interval = int(getattr(self, "slurm_check_interval", 60) or 60)
        initial_delay = int(getattr(self, "slurm_initial_delay", 10) or 10)
        timeout_hours = getattr(self, "slurm_wait_timeout_hours", 72.0)
        max_wait_seconds = int(float(timeout_hours) * 3600) if timeout_hours else None

        self.command_executor._wait_for_slurm_jobs(
            job_ids=job_ids,
            logs_dir=logs_dir,
            tool_name=tool_name,
            check_interval=check_interval,
            initial_delay=initial_delay,
            max_wait_seconds=max_wait_seconds,
        )

    def _record_internal_operation(self, operation_type: str, details: str) -> None:
        """
        Record an internal pipeline operation in ``DryRunManager`` for execution reporting.

        Args:
            operation_type: Operation label (e.g., ``'gene_ontology_start'``).
            details: Human-readable description of the operation.
        """
        if hasattr(self, "dry_run_manager") and self.dry_run_manager:
            operation_record = {
                "operation": "pipeline_internal",
                "operation_type": operation_type,
                "details": details,
                "stage": "pipeline",
                "timestamp": self.dry_run_manager._get_timestamp(),
            }
            if self.dryrun:
                self.dry_run_manager.simulated_operations.append(operation_record)
            else:
                self.dry_run_manager.executed_operations.append(operation_record)

    def _convert_numpy_for_json(self, obj: Any) -> Any:
        """Recursively convert NumPy and ``Path`` values into JSON-serializable Python primitives."""
        if isinstance(obj, dict):
            return {
                (
                    str(key) if not isinstance(key, (str, int, float, bool)) and key is not None else key
                ): self._convert_numpy_for_json(value)
                for key, value in obj.items()
            }
        if isinstance(obj, (list, tuple)):
            return [self._convert_numpy_for_json(item) for item in obj]
        if isinstance(obj, set):
            return [self._convert_numpy_for_json(item) for item in sorted(obj, key=str)]
        if isinstance(obj, np.bool_):
            return bool(obj)
        if isinstance(obj, np.integer):
            return int(obj)
        if isinstance(obj, np.floating):
            return float(obj)
        if isinstance(obj, np.ndarray):
            return [self._convert_numpy_for_json(item) for item in obj.tolist()]
        if isinstance(obj, Path):
            return str(obj)
        return obj

    def _git_metadata(self) -> Dict[str, Any]:
        """Return lightweight repository git metadata for run-record provenance."""
        repo_dir = Path(__file__).resolve().parents[3]

        def _query_git(args: List[str]) -> Optional[str]:
            """Execute a read-only git command and return stripped stdout on success."""
            try:
                result = subprocess.run(
                    ["git", *args],
                    cwd=str(repo_dir),
                    stdout=subprocess.PIPE,
                    stderr=subprocess.DEVNULL,
                    text=True,
                    check=False,
                    timeout=10,
                )
            except Exception:
                return None
            if result.returncode != 0:
                return None
            return result.stdout.strip() or None

        commit = _query_git(["rev-parse", "HEAD"])
        branch = _query_git(["rev-parse", "--abbrev-ref", "HEAD"])
        dirty = bool(_query_git(["status", "--porcelain"]))
        if commit is None:
            stamp_file = repo_dir / ".git_commit_info.json"
            if stamp_file.is_file():
                try:
                    stamped = json.loads(stamp_file.read_text(encoding="utf-8"))
                    commit = stamped.get("commit")
                    branch = branch or stamped.get("branch")
                    dirty = bool(stamped.get("dirty", False))
                except Exception:
                    pass
        return {
            "commit": commit,
            "branch": branch,
            "dirty": dirty,
        }

    def _record_reused_stage(self, stage_name: str, metadata: Optional[Dict[str, Any]]) -> None:
        """Record the stored settings and provenance of a checkpoint-reused stage for run-record auditing."""
        reused = getattr(self, "_reused_stages", None)
        if not isinstance(reused, dict):
            reused = {}
            setattr(self, "_reused_stages", reused)
        meta = metadata or {}
        reused[stage_name] = {
            "tool": meta.get("tool") or meta.get("method"),
            "completion_time": meta.get("completion_time"),
            "settings_fingerprint": meta.get("settings_fingerprint"),
            "output_file": meta.get("output_file"),
        }

    def _collect_stage_provenance(self) -> Dict[str, Any]:
        """Extract recorded provenance and settings fingerprints across completed checkpoint stages."""
        ckpt = getattr(self, "checkpoint_manager", None)
        if ckpt is None:
            return {}
        reused = getattr(self, "_reused_stages", None) or {}
        provenance: Dict[str, Any] = {}
        for stage_name, meta in (ckpt.stage_metadata or {}).items():
            if not isinstance(meta, dict):
                continue
            provenance[stage_name] = {
                "tool": meta.get("tool") or meta.get("method"),
                "completion_time": meta.get("completion_time"),
                "settings_fingerprint": meta.get("settings_fingerprint"),
                "output_file": meta.get("output_file"),
                "reused_in_current_attempt": stage_name in reused,
            }
        return provenance

    def _write_run_record(self, success: bool, error: Optional[str] = None) -> Path:
        """Write ``pyseqrna_run_record.json`` and an immutable per-attempt record under ``run_records/``."""
        record_dir_str = getattr(self, "preview_output_dir", self.output_dir) if self.dryrun else self.output_dir
        output_dir = Path(record_dir_str)
        output_dir.mkdir(parents=True, exist_ok=True)
        record_name = "pyseqrna_dry_run_record.json" if self.dryrun else "pyseqrna_run_record.json"
        run_record_path = output_dir / record_name
        now_dt = datetime.now()
        attempt_id = f"{now_dt.strftime('%Y%m%dT%H%M%S_%f')}_pid{os.getpid()}"
        attempt_record_path: Optional[Path] = None
        if not self.dryrun:
            history_dir = output_dir / "run_records"
            history_dir.mkdir(parents=True, exist_ok=True)
            attempt_record_path = history_dir / f"pyseqrna_run_record_{attempt_id}.json"

        payload = {
            "schema_version": 1,
            "pipeline": "pyseqrna",
            "pyseqrna_version": __version__,
            "attempt_id": attempt_id,
            "attempt_record_file": str(attempt_record_path) if attempt_record_path is not None else None,
            "success": bool(success),
            "error": error,
            "timestamp": now_dt.isoformat(),
            "platform": {
                "system": platform.system(),
                "release": platform.release(),
                "machine": platform.machine(),
                "python": platform.python_version(),
            },
            "git": self._git_metadata(),
            "inputs": {
                "input_file": self.input_file,
                "samples_path": self.samples_path,
                "reference_genome": self.reference_genome,
                "feature_file": self.feature_file,
            },
            "execution": {
                "output_dir": str(output_dir),
                "threads": self.threads,
                "memory_gb": self.memory,
                "local_jobs": self.local_jobs,
                "slurm": self.slurm,
                "slurm_partition": self.slurm_partition,
                "slurm_wait_timeout_hours": self.slurm_wait_timeout_hours,
                "resume": self.resume,
                "resume_policy": self.resume_policy,
                "dryrun": self.dryrun,
            },
            "tools": {
                "quality": self.quality_tool,
                "trimming": self.trimming_tool,
                "alignment": self.alignment_tool,
                "transcript_assembly": self.transcript_assembler,
                "quantification": self.quant_method,
                "normalization": self.normalization_method,
                "diffexp": self.diffexp_tool,
            },
            "effective_settings": self._report_config(),
            "reused_stages": getattr(self, "_reused_stages", {}) or {},
            "stage_provenance": self._collect_stage_provenance(),
            "completed_stages": self.checkpoint_manager.get_completed_stages() if self.checkpoint_manager else [],
            "executed_operations": self.dry_run_manager.executed_operations if self.dry_run_manager else [],
        }

        serialized = json.dumps(self._convert_numpy_for_json(payload), indent=2, sort_keys=True)
        if attempt_record_path is not None:
            attempt_record_path.write_text(serialized, encoding="utf-8")
        run_record_path.write_text(serialized, encoding="utf-8")
        self.logger.info(f"Wrote structured run record: {run_record_path}")
        return run_record_path

    def _report_config(self) -> Dict[str, Any]:
        """Collect user-facing pipeline configuration attributes for comprehensive reports."""
        config = {key: getattr(self, key, None) for key in _REPORT_CONFIG_KEYS}
        config["run_multimapped_groups"] = self.enable_multimapped_groups
        config["run_transcript_assembly"] = getattr(self, "enable_transcript_assembly", False)
        return config


__author__ = "Naveen Duhan"
