#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Main Entry Point

This module serves as the main entry point for the PySeqRNA package,
parsing subcommand arguments and launching the pipeline or specific analyses.

:Created: May 20, 2021
:Updated: December 2, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import sys
import traceback

from .__version__ import __email__, __version__
from .cli.argument_manager import ArgumentManager


def should_print_banner(argv=None) -> bool:
    """Return True when the CLI should print the startup banner."""
    args = argv if argv is not None else sys.argv[1:]
    help_flags = {"-h", "--help", "--version"}
    return not any(arg in help_flags for arg in args)


def print_pyseqrna_banner():
    """Print the PySeqRNA banner with system information."""
    import platform
    import psutil

    os_name = platform.system()
    os_version = platform.release()
    python_version = platform.python_version()
    cpu_count_physical = psutil.cpu_count(logical=False)
    cpu_count_logical = psutil.cpu_count(logical=True)
    memory = psutil.virtual_memory()
    total_memory_gb = memory.total / (1024**3)
    available_memory_gb = memory.available / (1024**3)
    memory_used_percent = memory.percent

    banner = f"""
           ----------------------------------------------------------
                                PySeqRNA {__version__}
                Written by Naveen Duhan ({__email__}),
     Kaundal Artificial Intelligence & Advanced Bioinformatics Lab (KAABiL),
                           Utah State University,
            Released under the terms of GNU General Public License v3
           ----------------------------------------------------------

           System Information
           -----------------
           OS: {os_name} {os_version}
           Python Version: {python_version}
           CPU Cores: {cpu_count_physical} (Physical), {cpu_count_logical} (Logical)
           Total Memory: {total_memory_gb:.1f} GB
           Memory Available: {available_memory_gb:.1f} GB
           Memory Used: {memory_used_percent:.1f}%
            ----------------------------------------------------------
    """
    print(banner, flush=True)


def main():
    """Main entry point for PySeqRNA."""
    pyseqrna_logger = None
    try:
        subcommand = sys.argv[1] if len(sys.argv) > 1 else None
        is_diffexp_subcommand = subcommand == "diffexp"
        is_pydiffexp_subcommand = subcommand == "pydiffexp"
        is_pyfeatcount_subcommand = subcommand == "pyfeatcount"
        is_pymmg_subcommand = subcommand == "pymmg"
        is_pycoexpression_subcommand = subcommand == "pycoexpression"
        is_alignment_subcommand = subcommand == "alignment"
        is_quantification_subcommand = subcommand == "quantification"
        is_normalization_subcommand = subcommand == "normalization"
        is_visualization_subcommand = subcommand == "visualization"
        is_annotation_subcommand = subcommand == "annotation"
        is_clustering_subcommand = subcommand == "clustering"
        is_report_subcommand = subcommand == "report"

        print_runtime_banners = should_print_banner()
        if print_runtime_banners:
            print_pyseqrna_banner()

        argument_manager = ArgumentManager()

        if print_runtime_banners:
            from .utils.log_manager import LogManager

            pyseqrna_logger = LogManager(print_end_banner=print_runtime_banners)

        if is_pydiffexp_subcommand:
            from .cli.commands.pydiffexp_cmd import run_pydiffexp_subcommand

            sys.exit(run_pydiffexp_subcommand(sys.argv[2:], pyseqrna_logger))

        if is_pyfeatcount_subcommand:
            args = argument_manager.parse_pyfeatcount_args()
            from .cli.commands.pyfeatcount_cmd import run_pyfeatcount_subcommand

            sys.exit(run_pyfeatcount_subcommand(args, pyseqrna_logger))

        if is_pymmg_subcommand:
            args = argument_manager.parse_pymmg_args()
            from .cli.commands.pymmg_cmd import run_pymmg_subcommand

            sys.exit(run_pymmg_subcommand(args, pyseqrna_logger))

        if is_pycoexpression_subcommand:
            args = argument_manager.parse_pycoexpression_args()
            from .cli.commands.pycoexpression_cmd import run_pycoexpression_subcommand

            sys.exit(run_pycoexpression_subcommand(args, pyseqrna_logger))

        if is_diffexp_subcommand:
            args = argument_manager.parse_diffexp_args()
            from .cli.commands.diffexp import run_diffexp_subcommand

            sys.exit(run_diffexp_subcommand(args, pyseqrna_logger))

        if is_alignment_subcommand:
            args = argument_manager.parse_alignment_args()
            from .cli.commands.alignment import run_alignment_subcommand

            sys.exit(run_alignment_subcommand(args, pyseqrna_logger))

        if is_quantification_subcommand:
            args = argument_manager.parse_quantification_args()
            from .cli.commands.quantification import run_quantification_subcommand

            sys.exit(run_quantification_subcommand(args, pyseqrna_logger))

        if is_normalization_subcommand:
            args = argument_manager.parse_normalization_args()
            from .cli.commands.normalization import run_normalization_subcommand

            sys.exit(run_normalization_subcommand(args, pyseqrna_logger))

        if is_visualization_subcommand:
            args = argument_manager.parse_visualization_args()
            from .cli.commands.visualization import run_visualization_subcommand

            sys.exit(run_visualization_subcommand(args, pyseqrna_logger))

        if is_annotation_subcommand:
            args = argument_manager.parse_annotation_args()
            from .cli.commands.annotation import run_annotation_subcommand

            sys.exit(run_annotation_subcommand(args, pyseqrna_logger))

        if is_clustering_subcommand:
            args = argument_manager.parse_clustering_args()
            from .cli.commands.clustering import run_clustering_subcommand

            sys.exit(run_clustering_subcommand(args, pyseqrna_logger))

        if is_report_subcommand:
            args = argument_manager.parse_report_args()
            from .cli.commands.report import run_report_subcommand

            sys.exit(run_report_subcommand(args, pyseqrna_logger))

        args = argument_manager.parse_args()

        if args.organism:
            from .utils.supported_species import SupportedSpecies

            SupportedSpecies().display_organisms()

        if args.species:
            from .utils.supported_species import SupportedSpecies

            species_validator = SupportedSpecies(logger=pyseqrna_logger.logger if pyseqrna_logger is not None else None)
            species_validator.validate_options(args)

        from .cli.slurm_controller import should_submit_slurm_controller, submit_slurm_controller

        if should_submit_slurm_controller(args):
            sys.exit(submit_slurm_controller(args, sys.argv[1:], logger=pyseqrna_logger))

        from .pipeline.pipeline import Pipeline
        from .utils.pipeline_config import PipelineConfig

        pipeline_cfg = PipelineConfig.from_namespace(args)
        pipeline = Pipeline.from_config(pipeline_cfg, logger=pyseqrna_logger)

        success = pipeline.run()
        sys.exit(0 if success else 1)

    except Exception as e:
        traceback.print_exc()
        print(f"\nPySeqRNA failed: {e}", file=sys.stderr)
        sys.exit(1)
    finally:
        if pyseqrna_logger is not None:
            pyseqrna_logger.close_logger()


__author__ = "Naveen Duhan"


if __name__ == "__main__":
    main()
