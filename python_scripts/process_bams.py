#! /usr/bin/env python3
"""
Process BAM files for ATAC-seq analysis.

Usage:
    python process_bams.py --input_dir data/bam --output_dir data/processed_bam --group_names group1 group2 --steps sort filter merge

Arguments:
    -I, --input_dir         The input directory containing BAM files.
    -O, --output_dir        The directory to store processed BAM files.
    --group_names           Space-separated group names for merging.
    --steps                 Steps to process: choose from sort, filter, merge.
    -s, --suffix            The file suffix of BAM files (default: bam).
    -t, --threads           Number of threads to use (default: 8).
    -n, --max_workers       Maximum number of concurrent workers (default: 4).
    --conda_env_name        Name of the Conda environment to use (default: atac).
"""

# Standard library imports
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor, as_completed
import logging
import argparse
from dataclasses import dataclass, field
from typing import List
from tqdm import tqdm

# Third-party imports
from unitils import setup_logging, run_command

@dataclass
class Config:   
    input_dir: Path
    output_dir: Path
    suffix: str = "bam"
    threads: int = 8
    max_workers: int = 4
    filter_flag: str = "template_length >= 20 or template_length <= -20"
    bin_size: int = 10
    normalize_using: str = "RPKM"
    steps: List[str] = field(default_factory=lambda: ["sort", "filter", "merge"])
    group_names: List[str] = field(default_factory=list)
    conda_env_name: str = "atac"

    def __post_init__(self):
        self.input_dir = Path(self.input_dir)
        self.output_dir = Path(self.output_dir)
        self._validate_and_setup_directories()

    def _validate_and_setup_directories(self):
        if not self.input_dir.exists():
            raise ValueError(f"Input directory {self.input_dir} does not exist")
        self.output_dir.mkdir(parents=True, exist_ok=True)
        logging.info(f"Output directory {self.output_dir} created/verified")

    def get_input_files(self):
        return list(self.input_dir.glob(f"*.{self.suffix}"))

    def get_output_path(self, filename):
        return self.output_dir / filename
 
def execute_sambamba(command, output_path, threads, conda_env_name, sort=True):
    cmd = ["sambamba"] + command + ["-t", str(threads)]
    success = run_command(conda_env_name, cmd)
    if success:
        # check if the output file is indexed
        if not Path(str(output_path) + ".bai").exists():
            index_bam(output_path, threads,conda_env_name)
    if sort:
        sort_bam(output_path, output_path.parent, threads, conda_env_name)
    return success  

def sort_bam(bam_file, output_dir, threads, conda_env_name=None):
    sorted_bam = output_dir / f"{bam_file.stem}_sorted.bam"
    command = ["sort", "-o", str(sorted_bam), str(bam_file)]
    return execute_sambamba(command, sorted_bam, threads, conda_env_name, sort=False)


def index_bam(bam_file, threads, conda_env_name=None):
    cmd = ["sambamba", 
           "index", 
           str(bam_file),
           "-t", str(threads)]
    return run_command(conda_env_name, cmd)

def filter_bam(bam_file, output_dir, threads, conda_env_name=None, **kwargs):
    filtered_bam = output_dir / f"{bam_file.stem}_filtered.bam"
    command = ["view", "-f", "bam", "-F",f"'{kwargs['filter_flag']}'", "-o", str(filtered_bam), str(bam_file)]
    return execute_sambamba(command, filtered_bam, threads, conda_env_name, sort=kwargs["sort"])

def merge_bams(bam_files, output_dir, output_name, threads, conda_env_name=None, sort=True):
    merged_bam = output_dir / f"{output_name}_merged.bam"
    command = ["merge", str(merged_bam)] + [str(bam) for bam in bam_files]
    return execute_sambamba(command, merged_bam, threads, conda_env_name, sort=sort)

def coverage_bam(bam_file, output_dir, threads, conda_env_name = None,bin_size = 10, normalize_using = "RPKM"):
    # check if the input bam file is indexed
    indexed_bam = str(bam_file) + ".bai" # as a string
    if not Path(indexed_bam).exists():
        cmd = ["samtools", "index", str(bam_file), "-@", str(threads)]
        run_command(conda_env_name, cmd)

    bigwig = output_dir / f"{bam_file.stem}.bw"
    cmd = [
        "bamCoverage",
        "-b", str(bam_file),
        "-o", str(bigwig),
        "--binSize", str(bin_size),
        "--normalizeUsing", normalize_using,
        "-p", str(threads)
    ]
    return run_command(conda_env_name, cmd)

def process_bams(config: Config):
    """
    Process bam files in the input directory according to the config.
    input:
        config: Config, the config for the processing
        example:
            config = Config(input_dir="data/bam", output_dir="data/processed_bam", group_names=["group1", "group2"], steps=["sort", "filter", "merge"])
    return:
        bool, True if the processing is successful, False otherwise 
    """
    bam_files = list(config.input_dir.glob(f"*.{config.suffix}"))
    logging.info(f"Found {len(bam_files)} bam files in {config.input_dir}, processing...")
    
    if not bam_files:
        logging.warning(f"No bam files found in {config.input_dir}")
        return False
    
    group_bam_files = group_files(bam_files, config.group_names) if config.group_names else None
    
    for step in config.steps:
        if step == "sort":
            success = process_step(sort_bam, bam_files, config)
        elif step == "filter":
            # add filter_flag to the kwargs
            success = process_step(filter_bam, bam_files, config, filter_flag=config.filter_flag, sort=True)
        elif step == "merge":
            success = merge_step(group_bam_files, config) if group_bam_files else merge_bams(bam_files, config.output_dir, "merged", config.conda_env_name,config.threads, sort=True)
        else:
            logging.error(f"Invalid step: {step}")
            return False
        
        if not success:
            return False
    
    return True



def group_files(bam_files, group_names):
    return {group_name: [bam_file for bam_file in bam_files if group_name in bam_file.name] for group_name in group_names}

def process_step(func, bam_files, config, **kwargs):
    with ProcessPoolExecutor(max_workers=config.max_workers) as executor:
        futures = {
            executor.submit(
                func,
                bam_file,
                output_dir=config.output_dir,
                threads=config.threads,
                conda_env_name=config.conda_env_name,
                **kwargs
            ): bam_file for bam_file in bam_files
        }
        for future in tqdm(as_completed(futures), total=len(futures), desc=f"Processing {func.__name__}"):
            bam_file = futures[future]
            if not future.result():
                logging.error(f"Failed to process {bam_file} with {func.__name__}")
                return False
    return True


def merge_step(group_bam_files, config):
    with ThreadPoolExecutor(max_workers=config.max_workers) as executor:
        futures = [executor.submit(merge_bams, bam_files, config.output_dir, group_name, config.threads, config.conda_env_name) 
                   for group_name, bam_files in group_bam_files.items()]
        for future in as_completed(futures):
            if not future.result():
                logging.error(f"Failed to merge bam files for group")
                return False
    return True

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Process bam files")
    parser.add_argument("-I", "--input_dir", type=str, help="The input directory")
    parser.add_argument("-O", "--output_dir", type=str, help="The output directory")
    parser.add_argument("--group_names",nargs='+', type=str,default=None, help="The group names")
    parser.add_argument("--steps",nargs='+', type=str,default=["sort", "filter", "merge"], help="The steps to process")
    parser.add_argument("-s","--suffix", type=str, default="bam", help="The suffix of the bam files")
    parser.add_argument("-t","--threads", type=int, default=8, help="The number of threads")
    parser.add_argument("-n","--max_workers", type=int, default=4, help="The maximum number of workers")
    parser.add_argument("--filter_flag", type=str, default="template_length >= 50 or template_length <= -50", help="The filter flag")
    parser.add_argument("--bin_size", type=int, default=10, help="The bin size for coverage")
    parser.add_argument("--normalize_using", type=str, default="RPKM", help="The method to normalize the coverage")
    parser.add_argument("--conda_env_name", type=str, default="atac", help="The conda environment name")
    args = parser.parse_args()  # parse the arguments

    setup_logging(logfile=args.output_dir / "process_bams.log")

    config = Config(input_dir=args.input_dir, 
                    output_dir=args.output_dir, 
                    group_names=args.group_names, 
                    steps=args.steps, 
                    suffix=args.suffix, 
                    threads=args.threads, 
                    filter_flag=args.filter_flag,
                    bin_size=args.bin_size,
                    normalize_using=args.normalize_using,
                    max_workers=args.max_workers, 
                    conda_env_name=args.conda_env_name)
    
    logging.info(f"Processing bam files with config: {config}")
    try:    
        process_bams(config)
    except Exception as e:
        logging.error(f"Error processing bam files: {e}")
        raise e
    logging.info("Processing completed")






