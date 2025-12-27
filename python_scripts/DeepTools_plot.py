#!/usr/bin/env python3
"""
DeepTools analysis for BigWig files
Example: python DeepTools_plot.py --input_dir input_bigwigs/ --output_dir output_plots/ --ref_bed genes.bed
Conda env: atac
Log file: deeptools_plot.log
"""

import subprocess
import logging
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse
from dataclasses import dataclass
import os

# set parameters for deeptools
param_matrix = {
    "ext_size": 2000,
    "body_length": 4000
}
param_plot = {
    "dpi": 300,
    "heatmap_height": 56,
    "heatmap_width": 8
}



@dataclass
class Config:
    input_dir: Path
    output_dir: Path
    ref_bed: Path
    sample_groups: list = None
    env_path: str = 'atac'
    suffix: str = '_average.bigwig'
    threads: int = 32
    max_workers: int = 2
    activate_script: str = "~/miniconda3/etc/profile.d/conda.sh"

    def __post_init__(self):
        self.input_dir = Path(self.input_dir)
        self.output_dir = Path(self.output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)

def run_command_in_conda(config: Config, command: list):
    """Run a command in a specific conda environment."""
    cmd = f". {config.activate_script} && conda activate {config.env_path} && " + " ".join(command)
    logging.info(f"Running command: {cmd}")
    try:
        subprocess.run(cmd, shell=True, check=True, executable='/bin/bash', stderr=subprocess.PIPE)
        return True
    except subprocess.CalledProcessError as e:
        logging.error(f"Error executing command: {cmd}")
        logging.error(f"Error message: {e.stderr.decode()}")
        return False

def get_bigwig_files(config: Config,sample_groups: list):
    if sample_groups:
        return [file for group in sample_groups for file in config.input_dir.glob(f"{group}*{config.suffix}")]
    else:   
        return list(config.input_dir.glob(f"*{config.suffix}"))

def create_matrix_commands(config: Config, bigwig_files: list, matrix_dir: Path):
    ext_size = 2000
    body_length = 4000
    return [
        ["computeMatrix", "scale-regions",
         "-R", str(config.ref_bed),
         "-p", str(config.threads),
         "-b", str(ext_size),
         "-a", str(ext_size),
         "--regionBodyLength", str(body_length),
         "-S"] + [str(file) for file in bigwig_files] + [
         "--skipZeros",
         "-o", str(matrix_dir / "matrix_body_RPGC.gz")],
        ["computeMatrix", "reference-point",
         "-R", str(config.ref_bed),
         "-p", str(config.threads),
         "-S"] + [str(file) for file in bigwig_files] + [
         "-b", str(ext_size),
         "-a", str(ext_size),
         "--missingDataAsZero",
         "--skipZeros",
         "--sortRegions", "descend",
         "-o", str(matrix_dir / "matrix_TSS_RPGC.gz")]
    ]

def create_plot_commands(matrix_dir: Path):
    commands = []
    for type in ["TSS", "body"]:
        commands.extend([
            ["plotProfile",
         "-m", str(matrix_dir / f"matrix_{type}_RPGC.gz"),
         "-out", str(matrix_dir / f"{type}_profile_perGroup_RPGC.pdf"),
         "--dpi", "300",
         "--plotHeight", "10",
         "--plotWidth", "12",
         "--perGroup"],
        ["plotHeatmap",
         "-m", str(matrix_dir / f"matrix_{type}_RPGC.gz"),
         "-out", str(matrix_dir / f"Gene_{type}_RPGC_heatmap.pdf"),
         "--sortRegions", "descend",
         "--colorMap", "Purples", "Oranges", "Blues", "Greens",
         "--heatmapHeight", "56",
         "--heatmapWidth", "8",
         "--dpi", "300"]
        ])
    return commands

def run_deeptools_analysis(config: Config):
    matrix_dir = config.output_dir / "matrix"
    matrix_dir.mkdir(parents=True, exist_ok=True)

    bigwig_files = get_bigwig_files(config,config.sample_groups)
    matrix_commands = create_matrix_commands(config, bigwig_files, matrix_dir)
    plot_commands = create_plot_commands(matrix_dir)

    if config.calculate_matrix:
        with ThreadPoolExecutor(max_workers=config.max_workers) as executor:
            futures = [executor.submit(run_command_in_conda, config, cmd) for cmd in matrix_commands]
            for future in as_completed(futures):
                future.result()
    for cmd in plot_commands:
        run_command_in_conda(config, cmd)


def main():
    parser = argparse.ArgumentParser(description="Generate plots using DeepTools.")
    parser.add_argument("-I", "--input_dir", required=True, help="Input directory containing BigWig files")
    parser.add_argument("-O", "--output_dir", required=True, help="Output directory for plots")
    parser.add_argument("-R", "--ref_bed",default="/home/shycheng/genome/Schitosoma_jp/reName_chr/sjaV3_Hu/annotation/genes.bed",help="Reference BED file")
    parser.add_argument("-S", "--sample_groups", default=None, nargs="+", help="Sample groups to process")
    parser.add_argument("--suffix", default="_average.bigwig", help="Suffix of input BigWig files")
    parser.add_argument("--env_path", default='atac', help="Name of the conda environment")
    parser.add_argument("--threads", type=int, default=32, help="Number of threads for computeMatrix")
    parser.add_argument("--max_workers", type=int, default=2, help="Maximum number of concurrent processes")
    parser.add_argument("--calculate_matrix", action="store_true", help="Calculate matrix")
    parser.add_argument("--log", default="deeptools_plot.log", help="Log file path")
    args = parser.parse_args()

    logging.basicConfig(filename=args.log, level=logging.INFO,
                        format='%(asctime)s - %(levelname)s - %(message)s')

    config = Config(input_dir=args.input_dir, output_dir=args.output_dir, ref_bed=args.ref_bed,sample_groups=args.sample_groups,
                    env_path=args.env_path, suffix=args.suffix, threads=args.threads, max_workers=args.max_workers,
                    calculate_matrix=args.calculate_matrix)
    
    run_deeptools_analysis(config)

if __name__ == "__main__":
    main()


