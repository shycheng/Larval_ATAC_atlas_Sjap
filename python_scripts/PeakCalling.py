#! /usr/bin/env python3

import os
import subprocess
import argparse
import logging
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed

def setup_logging(log_file):
    logging.basicConfig(filename=log_file, level=logging.INFO,
                        format='%(asctime)s - %(levelname)s - %(message)s')
    console = logging.StreamHandler()
    console.setLevel(logging.INFO)
    logging.getLogger('').addHandler(console)

def run_command(cmd):
    try:
        cmd_str = ' '.join(cmd)
        print(f"Running command: {cmd_str}")
        logging.info(f"Running command: {cmd_str}")
        subprocess.run(cmd, check=True, stderr=subprocess.PIPE)
        return True
    except subprocess.CalledProcessError as e:
        logging.error(f"Error executing command: {cmd_str}")
        logging.error(f"Error message: {e.stderr.decode()}")
        return False


def sort_bam(input_bam, output_dir, threads):
    """
    Sort BAM file by read name.
    """
    sorted_bam = output_dir / f"{input_bam.stem}.name_sorted.bam"
    cmd = [
        "samtools", "sort",
        "-n",
        "-@", str(threads),
        "-O", "bam",
        "-o", str(sorted_bam),
        str(input_bam)
    ]
    return run_command(cmd), sorted_bam


def sort_bamfiles(input_dir, suffix, max_workers=4, threads=8):
    """
    Sort BAM files by read name.
    """
    input_dir = Path(input_dir)
    output_dir = input_dir / "name_sorted_bams"
    output_dir.mkdir(exist_ok=True)

    bam_files = list(input_dir.glob(f"*{suffix}"))
    
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        futures = [executor.submit(sort_bam, bam, output_dir, threads) for bam in bam_files]
        
        for future in as_completed(futures):
            success, sorted_bam = future.result()
            if success:
                logging.info(f"Successfully sorted: {sorted_bam}")
            else:
                logging.error(f"Failed to sort: {sorted_bam}")

def run_genrich(input_bams, output_file, contigs, genrich_path):
    """
    Run Genrich peak-calling.
    """
    if len(input_bams) == 1:
        cmd = [
            genrich_path,
            "-t", str(input_bams[0]),
            "-e", contigs,
            "-o", output_file,
            "-j", "-y", "-r",
            "-q", "0.05",
            "-a", "30"
        ]
    else:
        cmd = [
            genrich_path,
            "-t", ",".join(input_bams),
            "-e", contigs,
            "-o", output_file,
            "-j", "-y", "-r",
            "-q", "0.05",
            "-a", "30"
        ]
    return run_command(cmd)



def create_sample_groups(input_dir,groups, suffix=".name_sorted.bam"):
    """
    Create sample groups based on the input directory and groups.
    """
    input_dir = Path(input_dir)

    return {
        group: list(input_dir.glob(f"{group}*{suffix}"))
        for group in groups
    }


def run_macs2(input_bam, output_dir, macs2_path):
    """
    Run MACS2 peak-calling for a single BAM file.
    """
    cmd = [
        macs2_path,
        "callpeak",
        "-t", str(input_bam),
        "-f", "BAM",
        "-g", "hs",  # Assuming human genome, adjust if necessary
        "--outdir", str(output_dir),
        "-n", input_bam.stem,
        "--nomodel",
        "--shift", "-100",
        "--extsize", "200",
        "-q", "0.05"
    ]
    return run_command(cmd)



def run_genrich_peak_calling(input_dir,groups,suffix,output_dir, contigs_file, genrich_path, max_workers=4):
    """
    Run Genrich peak-calling for each sample group.
    """
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(exist_ok=True)

    sample_groups = create_sample_groups(input_dir, groups, suffix)

    try:
        with open(contigs_file, 'r') as f:
            contigs = f.read().strip()
    except FileNotFoundError:
        logging.error(f"Contigs file not found: {contigs_file}")
        return
    
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        futures = []
        for group_name, samples in sample_groups.items():
            bam_files = [str(sample) for sample in samples]
            output_file = output_dir / f"{group_name}_peaks.narrowPeak"
            futures.append(executor.submit(run_genrich, bam_files, str(output_file), contigs, genrich_path))
        
        for future in as_completed(futures):
            success = future.result()
            if success:
                logging.info(f"Completed processing a sample group.")
            else:
                logging.error(f"Failed to process a sample group")
    
    logging.info("Genrich peak-calling completed for all sample groups.")


def parse_arguments():
    parser = argparse.ArgumentParser(description="ATAC-seq Peak calling")
    parser.add_argument("-I", "--input_dir", required=True, help="Input directory containing BAM files")
    parser.add_argument("-O", "--output_dir", required=True, help="Output directory for results")
    parser.add_argument("-C", "--contigs_file", required=True, help="File containing contigs information")
    parser.add_argument("--sort_bam", action="store_true", help="Sort BAM files before peak calling")
    parser.add_argument("--max_workers", type=int, default=4, help="Maximum number of concurrent processes")
    parser.add_argument("--threads", type=int, default=8, help="Number of threads for sorting BAM files")
    parser.add_argument("--log_file", default="run_peakcalling.log", help="Log file path")
    parser.add_argument("--groups", nargs="+", help="List of groups to process")
    parser.add_argument("--suffix", default=".name_sorted.bam", help="Suffix for sorted BAM files")
    parser.add_argument("--genrich_path", default="/home/shycheng/app/Genrich/Genrich", help="Path to Genrich executable")
    return parser.parse_args()


def main():
    args = parse_arguments()
    setup_logging(args.log_file)

    try:
        if args.sort_bam:
            logging.info("Sorting BAM files...")
            sort_bamfiles(args.input_dir, suffix=".bam", max_workers=args.max_workers, threads=args.threads)
            name_sorted_bam_dir = Path(args.input_dir) / "name_sorted_bams"
        else:
            name_sorted_bam_dir = Path(args.input_dir)

        logging.info("Running Genrich peak-calling...")
        run_genrich_peak_calling(name_sorted_bam_dir, args.groups, args.suffix, 
                                 args.output_dir, args.contigs_file, args.genrich_path,
                                 max_workers=args.max_workers)
        

    except Exception as e:
        logging.error(f"An unexpected error occurred: {str(e)}")
        raise

if __name__ == "__main__":
    main()