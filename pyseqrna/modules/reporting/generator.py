#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Unified Run Report Generator for PySeqRNA
=========================================

Coordinates filesystem inspection, stage health evaluation, dashboard metric
calculation, and multi-format report export (HTML, Markdown, JSON, DOCX, and
PDF) for PySeqRNA pipeline runs.

Classes:
    ReportGenerator - Filesystem-driven multi-format report generator.

Functions:
    generate_report - Convenience wrapper creating and running ``ReportGenerator``.

:Created: May 20, 2021
:Updated: October 31, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from pathlib import Path
import platform
from typing import Any, Dict, Iterable, List, Optional, Sequence

from ...utils.checkpoint_manager import CheckpointManager
from .constants import (
    IMAGE_EXTENSIONS,
    METHOD_EXPLANATIONS,
    ReportContext,
    ReportGenerationError,
    STAGE_COMPLETION_EVIDENCE,
    STAGE_NARRATIVES,
    TABLE_EXTENSIONS,
)
from .html_renderer import ReportHtmlRendererMixin
from .inventory import ReportInventoryMixin
from .text_renderers import ReportTextRenderersMixin


class ReportGenerator(
    ReportInventoryMixin,
    ReportHtmlRendererMixin,
    ReportTextRenderersMixin,
):
    """Generate HTML, Markdown, JSON, DOCX, and PDF reports for a PySeqRNA run."""

    def __init__(
        self,
        output_dir: str | Path,
        report_dir: str | Path | None = None,
        title: str = "PySeqRNA Analysis Report",
        input_file: Optional[str] = None,
        samples_path: Optional[str] = None,
        reference_genome: Optional[str] = None,
        feature_file: Optional[str] = None,
        config: Optional[Dict[str, Any]] = None,
        max_preview_rows: int = 20,
        logger: Optional[Any] = None,
    ) -> None:
        """
        Initialize a filesystem-driven ``ReportGenerator`` for a PySeqRNA run directory.

        Args:
            output_dir: Root PySeqRNA pipeline output directory to inspect.
            report_dir: Target directory for generated reports (defaults to ``<output_dir>/7.Report``).
            title: Display title used in report headers.
            input_file: Optional path to the input sample sheet.
            samples_path: Optional path to the raw FASTQ directory.
            reference_genome: Optional path to the reference genome FASTA.
            feature_file: Optional path to the reference GTF/GFF annotation.
            config: Optional pipeline configuration dictionary.
            max_preview_rows: Maximum number of rows rendered in tabular previews.
            logger: Optional logger instance for warning/status notifications.
        """
        self.output_dir = Path(output_dir).resolve()
        self.report_dir = Path(report_dir).resolve() if report_dir else self.output_dir / "7.Report"
        self.title = title
        self.input_file = input_file
        self.samples_path = samples_path
        self.reference_genome = reference_genome
        self.feature_file = feature_file
        self.config = config or {}
        self.max_preview_rows = max(1, int(max_preview_rows))
        self.logger = logger

    def generate(self, formats: Iterable[str] | str = ("html", "md", "json")) -> Dict[str, str]:
        """
        Generate the requested report formats and return a mapping of format name to output path.

        Args:
            formats: Iterable or comma-separated string of formats (``html``, ``md``, ``json``, ``docx``, ``pdf``).

        Returns:
            Dictionary mapping each generated format key to its output file path string.
        """
        parsed_formats = self.parse_formats(formats)
        if not parsed_formats:
            raise ReportGenerationError("At least one report format is required.")

        self.report_dir.mkdir(parents=True, exist_ok=True)
        context = self._build_context()

        written: Dict[str, str] = {}
        if "json" in parsed_formats:
            written["json"] = self._write_json(context)
        if "md" in parsed_formats:
            written["md"] = self._write_markdown(context)
        if "html" in parsed_formats:
            written["html"] = self._write_html(context)
        if "docx" in parsed_formats:
            written["docx"] = self._write_docx(context)
        if "pdf" in parsed_formats:
            written["pdf"] = self._write_pdf(context)

        return written

    @staticmethod
    def parse_formats(formats: Iterable[str] | str) -> List[str]:
        """
        Normalize, deduplicate, and validate requested report format identifiers.

        Args:
            formats: Comma-separated string or iterable of format strings.

        Returns:
            Ordered list of validated lowercase format identifiers.
        """
        if isinstance(formats, str):
            raw_formats = formats.split(",")
        else:
            raw_formats = []
            for fmt in formats:
                raw_formats.extend(str(fmt).split(","))

        normalized: List[str] = []
        allowed = {"html", "md", "json", "docx", "pdf"}
        for fmt in raw_formats:
            name = str(fmt).strip().lower()
            if not name:
                continue
            if name not in allowed:
                raise ReportGenerationError(
                    f"Unsupported report format '{name}'. Supported formats: {', '.join(sorted(allowed))}"
                )
            if name not in normalized:
                normalized.append(name)
        return normalized

    def _build_context(self) -> ReportContext:
        """Assemble a complete ``ReportContext`` from checkpoint, sample sheet, and disk inventory."""
        checkpoint = self._load_checkpoint()
        sample_table = self._load_sample_table(self.input_file)
        inventory = self._build_inventory()
        previews = self._build_previews(inventory)
        quantitative_tables = self._build_quantitative_tables(inventory)
        return ReportContext(
            output_dir=self.output_dir,
            report_dir=self.report_dir,
            title=self.title,
            input_file=self.input_file,
            samples_path=self.samples_path,
            reference_genome=self.reference_genome,
            feature_file=self.feature_file,
            config=self.config,
            checkpoint=checkpoint,
            sample_table=sample_table,
            inventory=inventory,
            previews=previews,
            quantitative_tables=quantitative_tables,
        )

    def _stage_summary(self, context: ReportContext) -> List[Dict[str, Any]]:
        """Evaluate completion status, health badges, tools, and action notes across all pipeline stages."""
        checkpoint = context.checkpoint if isinstance(context.checkpoint, dict) else {}
        raw_details = checkpoint.get("stage_metadata", {})
        details = raw_details if isinstance(raw_details, dict) else {}
        raw_completed = checkpoint.get("completed_stages", [])
        completed = set(raw_completed) if isinstance(raw_completed, (list, tuple, set)) else set()
        stage_order = list(CheckpointManager.AVAILABLE_STAGES.keys())
        summary = []
        for stage in stage_order:
            raw_meta = details.get(stage, {})
            metadata = raw_meta if isinstance(raw_meta, dict) else {}
            files = [item for item in context.inventory if item["stage"] == stage]
            evidence_pool = (
                [item for item in context.inventory if item["stage"] in {"alignment", "bam_preparation"}]
                if stage == "bam_preparation" and not files
                else files
            )
            artifact_complete = self._stage_has_completion_evidence(stage, evidence_pool)
            is_complete = stage in completed or artifact_complete
            health, health_reason = self._stage_health(
                stage,
                is_complete,
                evidence_pool,
                metadata,
                artifact_complete,
                stage in completed,
            )
            summary.append(
                {
                    "stage": stage,
                    "label": CheckpointManager.AVAILABLE_STAGES.get(stage, stage.replace("_", " ").title()),
                    "status": "complete" if is_complete else "not completed",
                    "health": health,
                    "health_reason": health_reason,
                    "tool": metadata.get("tool")
                    or metadata.get("method")
                    or metadata.get("engine")
                    or metadata.get("quant_method")
                    or self._tool_from_config(stage, context.config)
                    or "built-in",
                    "completion_time": metadata.get("completion_time", "not recorded"),
                    "output": self._clean_output_label(stage, files, metadata),
                    "summary_stats": self._clean_summary_stats(metadata.get("summary_stats", {})),
                    "metadata": metadata,
                    "narrative": STAGE_NARRATIVES.get(stage, "PySeqRNA analysis stage."),
                    "method_explanation": self._method_explanation(metadata, stage, context.config),
                    "action_items": self._action_items(stage, is_complete, evidence_pool, metadata),
                    "checkpoint_complete": stage in completed,
                    "artifact_complete": artifact_complete,
                }
            )
        return summary

    def _stage_has_completion_evidence(self, stage: str, files: Sequence[Dict[str, Any]]) -> bool:
        """Infer report-stage completion from concrete output file evidence on disk."""
        if not files:
            return False
        evidence = STAGE_COMPLETION_EVIDENCE.get(stage, ())
        searchable = " ".join(f"{item.get('relative_path', '')} {item.get('name', '')}".lower() for item in files)
        return any(token.lower() in searchable for token in evidence)

    def _stage_health(
        self,
        stage: str,
        completed: bool,
        files: List[Dict[str, Any]],
        metadata: Dict[str, Any],
        artifact_complete: bool = False,
        checkpoint_complete: bool = False,
    ) -> tuple[str, str]:
        """Return a ``(health_code, reason)`` tuple summarizing stage completeness and artifact presence."""
        _ = stage
        if not completed:
            return "skip", "Stage was not completed or was skipped."
        if metadata.get("dry_run"):
            return "info", "Stage was completed in dry-run mode."
        if artifact_complete and not checkpoint_complete:
            return (
                "pass",
                "Report detected expected output files even though the checkpoint did not mark this stage complete.",
            )
        if not files and not metadata.get("output_file") and not metadata.get("output_directory"):
            return "warn", "Checkpoint is complete, but no output files were detected."
        if metadata.get("summary_stats") or files:
            return "pass", "Stage completed and reportable outputs were detected."
        return "info", "Stage completed, but limited metadata was available."

    def _action_items(
        self,
        stage: str,
        completed: bool,
        files: List[Dict[str, Any]],
        metadata: Dict[str, Any],
    ) -> List[str]:
        """Generate concise reviewer action notes and verification suggestions for a pipeline stage."""
        _ = metadata
        if not completed:
            return ["Confirm whether this stage was intentionally skipped or should be rerun."]

        notes: List[str] = []
        names = " ".join(item["name"].lower() for item in files)
        rels = " ".join(item["relative_path"].lower() for item in files)
        combined = f"{names} {rels}"

        if stage in {"quality", "quality_trim"} and "fastqc" not in combined:
            notes.append("No FastQC output was detected; verify quality control outputs if this stage was expected.")
        if stage == "trimming" and not any(token in combined for token in ["trim", "trimmomatic", "flexbar"]):
            notes.append("No trimming report was detected; verify trimmed FASTQ files and trimming statistics.")
        if stage == "alignment" and not any(
            token in combined for token in [".bam", "alignment_stats", "alignment_statistics"]
        ):
            notes.append(
                "No BAM or alignment statistics file was detected; inspect aligner output before downstream interpretation."
            )
        if stage == "quantification" and "raw_counts" not in combined:
            notes.append(
                "No raw count matrix was detected; downstream normalization and differential expression may be unavailable."
            )
        if (
            stage == "normalization"
            and "normalized" not in combined
            and not any(token in combined for token in ["rpkm", "tpm", "fpkm", "cpm", "median", "tmm"])
        ):
            notes.append("No normalized count matrix was detected; PCA, clustering, and heatmaps may be limited.")
        if stage == "differential" and "filtered_degs" not in combined:
            notes.append("No filtered DEG table was detected; check thresholds or differential expression output files.")
        if stage == "visualization" and not any(
            item["extension"] in {".png", ".pdf", ".svg", ".jpg", ".jpeg"} for item in files
        ):
            notes.append("No visualization image files were detected for this stage.")
        if stage in {"gene_ontology", "pathway_enrichment"} and not files:
            notes.append("No enrichment outputs were detected; this may be expected if functional annotation was skipped.")

        if not notes:
            notes.append("Review the listed output files and summary statistics for biological interpretation.")
        return notes

    def _dashboard_metrics(self, context: ReportContext, stage_summary: List[Dict[str, Any]]) -> List[List[str]]:
        """Build top-level run KPI rows summarizing samples, stage completion, warnings, and disk footprint."""
        total_stages = len(stage_summary)
        completed = sum(1 for stage in stage_summary if stage["status"] == "complete")
        warned = sum(1 for stage in stage_summary if stage["health"] == "warn")
        skipped = sum(1 for stage in stage_summary if stage["health"] == "skip")
        total_size_mb = sum(item.get("size_kb", 0) for item in context.inventory) / 1024.0
        size_display = f"{total_size_mb / 1024.0:.2f} GB" if total_size_mb >= 1024.0 else f"{total_size_mb:.1f} MB"
        plot_count = sum(1 for item in context.inventory if item["extension"] in IMAGE_EXTENSIONS)
        table_count = sum(1 for item in context.inventory if item["extension"] in TABLE_EXTENSIONS)
        sample_count = context.sample_table.shape[0] if context.sample_table is not None else "not provided"
        deg_note = "Detected tabular result tables."
        if "differential_deg" in context.quantitative_tables:
            deg_rows = context.quantitative_tables["differential_deg"]["rows"]
            deg_note = f"{deg_rows} pairwise DE contrasts summarized."
        return [
            ["Samples", str(sample_count), "Biological samples in study design."],
            ["Stages complete", f"{completed}/{total_stages}", "Completed pipeline stages."],
            ["Warnings", str(warned), "Stages requiring output verification."],
            ["Skipped stages", str(skipped), "Optional stages not executed."],
            ["Figures", f"{plot_count:,}", "Publication PNG/SVG figures generated."],
            ["Result tables", f"{table_count:,}", deg_note],
            ["Run footprint", size_display, "Total size across stage directories."],
        ]

    @staticmethod
    def _clean_path_display(raw_value: Optional[str]) -> str:
        """Display a concise filename or folder name instead of verbose host/cluster paths."""
        if not raw_value:
            return "not provided"
        text = str(raw_value).strip()
        if not text:
            return "not provided"
        p = Path(text)
        return p.name or text

    def _clean_output_label(self, stage: str, files: Sequence[Dict[str, Any]], metadata: Dict[str, Any]) -> str:
        """Build a concise folder + deliverable count summary for a stage without raw paths."""
        stage_folders = {
            "quality": "1.Quality_and_trimming/fastqc_results",
            "trimming": "1.Quality_and_trimming",
            "quality_trim": "1.Quality_and_trimming/trim_fastqc_results",
            "alignment": "2.Alignment",
            "bam_preparation": "2.Alignment (coordinate-sorted BAM + BAI)",
            "alignment_stats": "2.Alignment/alignment_stats",
            "transcript_assembly": "2.Alignment/transcript_assembly",
            "multimapped_groups": "3.Quantification/multimapped_groups",
            "quantification": "3.Quantification",
            "normalization": "4.Normalization",
            "sample_clustering": "5.Clustering",
            "coexpression": "5.Coexpression",
            "differential": "4.Differential_Expression",
            "visualization": "5.Visualization",
            "gene_ontology": "6.Functional_Annotation",
            "pathway_enrichment": "6.Functional_Annotation",
        }
        folder = stage_folders.get(stage, "")
        if files:
            n_plots = sum(1 for f in files if f.get("extension") in IMAGE_EXTENSIONS)
            n_tables = sum(1 for f in files if f.get("extension") in TABLE_EXTENSIONS)
            parts = []
            if n_tables:
                parts.append(f"{n_tables} table{'s' if n_tables != 1 else ''}")
            if n_plots:
                parts.append(f"{n_plots} figure{'s' if n_plots != 1 else ''}")
            if not parts:
                parts.append(f"{len(files)} artifact{'s' if len(files) != 1 else ''}")
            return f"{folder} ({', '.join(parts)})" if folder else ", ".join(parts)
        raw_out = metadata.get("output_directory") or metadata.get("output_file")
        if isinstance(raw_out, str) and raw_out.strip():
            return folder or self._clean_path_display(raw_out)
        return folder or "not executed"

    def _format_stat_scalar(self, val: Any) -> Any:
        """Format a single scalar inside summary_stats with path sanitization and thousand separators."""
        if isinstance(val, str):
            if ("/" in val or "\\" in val) and not val.startswith(("http://", "https://")):
                return self._clean_path_display(val)
            return val
        if isinstance(val, bool):
            return val
        if isinstance(val, int):
            return f"{val:,}"
        if isinstance(val, float):
            return f"{val:,.2f}" if abs(val) >= 10.0 else round(val, 4)
        return val

    def _clean_summary_stats(self, stats: Any) -> Dict[str, Any]:
        """Sanitize checkpoint summary_stats, replacing raw filesystem paths with clean basenames."""
        if not isinstance(stats, dict):
            return {}
        cleaned: Dict[str, Any] = {}
        for key, val in stats.items():
            label = str(key).replace("_", " ").strip().title()
            if isinstance(val, dict):
                parts = [f"{k}: {self._format_stat_scalar(v)}" for k, v in val.items()]
                cleaned[label] = " · ".join(parts)
            elif isinstance(val, (list, tuple)):
                items = [str(self._format_stat_scalar(v)) for v in val]
                cleaned[label] = ", ".join(items[:24]) + (f" (+{len(items) - 24} more)" if len(items) > 24 else "")
            else:
                cleaned[label] = self._format_stat_scalar(val)
        return cleaned

    def _stage_deliverable_rollup(
        self,
        context: ReportContext,
        stage_summary: Sequence[Dict[str, Any]],
    ) -> List[List[str]]:
        """Summarize generated deliverables per completed stage without raw file-path lists."""
        rows: List[List[str]] = []
        for stage in stage_summary:
            files = [item for item in context.inventory if item["stage"] == stage["stage"]]
            if not files and stage["status"] != "complete":
                continue
            n_figs = sum(1 for f in files if f["extension"] in IMAGE_EXTENSIONS)
            n_tbls = sum(1 for f in files if f["extension"] in TABLE_EXTENSIONS)
            n_other = max(0, len(files) - n_figs - n_tbls)
            size_mb = sum(float(f.get("size_kb", 0.0)) for f in files) / 1024.0
            size_txt = f"{size_mb / 1024.0:.2f} GB" if size_mb >= 1024.0 else f"{size_mb:.1f} MB"
            top_folder = str(files[0]["relative_path"]).split("/")[0] if files else stage["output"].split(" ")[0]
            rows.append(
                [
                    stage["label"],
                    top_folder,
                    str(n_tbls),
                    str(n_figs),
                    str(n_other),
                    size_txt if files else "in-place",
                ]
            )
        return rows

    def _tool_from_config(self, stage: str, config: Dict[str, Any]) -> Optional[str]:
        """Look up the configured tool or method name for a given pipeline stage."""
        key_map = {
            "quality": "quality_tool",
            "quality_trim": "quality_tool",
            "trimming": "trimming_tool",
            "alignment": "alignment_tool",
            "quantification": "quant_method",
            "normalization": "normalization_method",
            "sample_clustering": "cluster_method",
            "coexpression": "coexpression_tool",
            "differential": "diffexp_tool",
        }
        configured = config.get(key_map.get(stage, ""))
        if configured:
            return str(configured)
        defaults = {
            "bam_preparation": "samtools",
            "alignment_stats": "alignment_stats",
            "multimapped_groups": "pymmg",
            "sample_clustering": "hierarchical",
            "coexpression": "pycoexpression",
            "visualization": "matplotlib / seaborn",
            "gene_ontology": "ORA + Preranked GSEA",
            "pathway_enrichment": "KEGG / Reactome ORA + GSEA",
        }
        return defaults.get(stage)

    def _method_explanation(self, metadata: Dict[str, Any], stage: str, config: Dict[str, Any]) -> str:
        """Return a canonical plain-language explanation for the tool/method used by a stage."""
        tool = (
            metadata.get("tool")
            or metadata.get("method")
            or metadata.get("engine")
            or metadata.get("quant_method")
            or self._tool_from_config(stage, config)
            or "built-in"
        )
        return METHOD_EXPLANATIONS.get(
            str(tool).lower(),
            "No method-specific explanation was recorded for this stage.",
        )

    def _input_summary(self, context: ReportContext) -> Dict[str, Any]:
        """Convert input summary rows into a key-value dictionary for JSON export."""
        return {key: value for key, value in self._input_rows(context)}

    def _input_rows(self, context: ReportContext) -> List[List[str]]:
        """Assemble ordered `[label, value]` pairs summarizing run inputs using clean basenames."""
        checkpoint = context.checkpoint
        stage_summary = self._stage_summary(context)
        completed_count = sum(1 for stage in stage_summary if stage["status"] == "complete")
        rows = [
            ["Run folder", self._clean_path_display(str(context.output_dir))],
            ["Sample sheet", self._clean_path_display(context.input_file)],
            ["FASTQ source", self._clean_path_display(context.samples_path)],
            ["Reference genome", self._clean_path_display(context.reference_genome)],
            ["Genome annotation", self._clean_path_display(context.feature_file)],
            ["Completed stages", f"{completed_count}/{len(stage_summary)}"],
            ["Dry run", str(checkpoint.get("dry_run_completed", context.config.get("dryrun", "False")))],
            ["Threads", str(context.config.get("threads", "not recorded"))],
            ["Memory (GB)", str(context.config.get("memory", "not recorded"))],
        ]
        for key in [
            "quality_tool",
            "trimming_tool",
            "alignment_tool",
            "quant_method",
            "normalization_method",
            "diffexp_tool",
            "diffexp_normalization",
            "diffexp_abundance",
            "diffexp_dispersion",
            "diffexp_test",
            "fdr_threshold",
            "log2fc_threshold",
            "pvalue_threshold",
            "gene_ontology",
            "kegg_pathway",
            "species",
            "organism_type",
        ]:
            if key in context.config and context.config[key] is not None:
                rows.append([key.replace("_", " ").title(), str(context.config[key])])
        if context.sample_table is not None:
            rows.append(["Samples detected", str(context.sample_table.shape[0])])
        return rows

    def _system_info(self) -> Dict[str, str]:
        """Collect host OS and Python runtime metadata for JSON report provenance."""
        return {
            "os": f"{platform.system()} {platform.release()}",
            "python": platform.python_version(),
        }

    def _log(self, level: str, message: str) -> None:
        """Emit a message at ``level`` through ``self.logger`` when configured."""
        if self.logger is not None and hasattr(self.logger, level):
            getattr(self.logger, level)(message)


def generate_report(
    output_dir: str | Path,
    formats: Iterable[str] | str = ("html", "md", "json"),
    report_dir: str | Path | None = None,
    **kwargs: Any,
) -> Dict[str, str]:
    """
    Convenience wrapper to instantiate ``ReportGenerator`` and write requested report formats.

    Args:
        output_dir: Root PySeqRNA pipeline output directory.
        formats: Iterable or comma-separated string of report formats.
        report_dir: Optional custom destination directory for generated reports.
        **kwargs: Additional keyword arguments forwarded to ``ReportGenerator``.

    Returns:
        Dictionary mapping each generated format key to its output file path string.
    """
    return ReportGenerator(output_dir=output_dir, report_dir=report_dir, **kwargs).generate(formats=formats)


__all__ = [
    "ReportGenerator",
    "generate_report",
]

__author__ = "Naveen Duhan"
