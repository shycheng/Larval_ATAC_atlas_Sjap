#!/usr/bin/env python3
"""
BigWig average generation
Example: python DeepTools_cmd.py --input_dir input_bams/ --output_dir output_bigwigs/ --sample_groups group1 group2
Conda env: atac
Log file: deeptools_cmd.log
"""

import subprocess
import logging
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import argparse
from dataclasses import dataclass, field

@dataclass # a class to store the configuration
class Config:
    input_dir: Path
    output_dir: Path
    env_path: str = 'atac'
    suffix: str = '.bw'
    bin_size: int = 25
    threads: int = 8
    max_workers: int = 4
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

# Part 1: Bigwig average
def get_bigwig_files(group_name,config: Config):
    return list(config.input_dir.glob(f"{group_name}*{config.suffix}"))

def process_bigwig_group(group_name: str, config: Config):
    """Generate average BigWig file for a group of samples."""
    bigwig_files = get_bigwig_files(group_name, config)
    output_file = config.output_dir / f"{group_name}_average.bigwig"
    
    cmd = ["bigwigAverage", "-o", str(output_file), "--binSize", str(config.bin_size),
           "--numberOfProcessors", str(config.threads)]
    cmd.extend(["-b"] + [str(bigwig) for bigwig in bigwig_files])
    
    success = run_command_in_conda(config, cmd)
    return group_name, str(output_file) if success else None

def process_all_groups(sample_groups: list, config: Config):
    """Process all sample groups concurrently."""
    with ProcessPoolExecutor(max_workers=config.max_workers) as executor:
        futures = [executor.submit(process_bigwig_group, group, config) for group in sample_groups]
        
        for future in as_completed(futures):
            group_name, output_file = future.result()
            if output_file:
                print(f"Completed processing {group_name}. Output file: {output_file}")
            else:
                print(f"Failed to process {group_name}")


def main():
    parser = argparse.ArgumentParser(description="Generate average BigWig files using DeepTools.")
    parser.add_argument("-S", "--sample_groups", nargs="+", required=True, help="Sample groups to process")
    parser.add_argument("-I", "--input_dir", required=True, help="Input directory containing BigWig files")
    parser.add_argument("-O", "--output_dir", required=True, help="Output directory for average BigWig files")
    parser.add_argument("--suffix", default=".filtered.bw", help="Suffix of input BigWig files")
    parser.add_argument("--env_path", default='atac', help="Path to the conda environment")
    parser.add_argument("--max_workers", type=int, default=4, help="Maximum number of concurrent processes")
    parser.add_argument("--log", default="deeptools_cmd.log", help="Log file path")
    args = parser.parse_args()

    logging.basicConfig(filename=args.log, level=logging.INFO,
                        format='%(asctime)s - %(levelname)s - %(message)s')

    config = Config(input_dir=args.input_dir, output_dir=args.output_dir, 
                    env_path=args.env_path, suffix=args.suffix, max_workers=args.max_workers)
    
    process_all_groups(args.sample_groups, config)
    

if __name__ == "__main__":
    main()

