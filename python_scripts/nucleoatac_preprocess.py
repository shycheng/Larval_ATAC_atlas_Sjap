#! /usr/bin/env python3
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import logging
import argparse
from unitils import run_command, setup_logging
import sys

def run_nucleoatac(bam, bed, genome, outdir, suffix, threads, conda_env_name="py27"):
    prefix = bam.stem.replace(suffix, "")
    cmd = [
        "nucleoatac", "run",
        "--bed", str(bed),
        "--bam", str(bam),
        "--fasta", str(genome),
        "--out", str(outdir / prefix),
        "--write_all",
        "--cores", str(threads)
    ]
    return run_command(conda_env_name, cmd)

def process_bam_files(input_dir, bed, genome, outdir, suffix=".filtered.bam", threads=20, max_workers=12, conda_env_name="py27"):
    bam_files = list(input_dir.glob(f"*{suffix}"))
    if not bam_files:
        logging.warning(f"No bam files found with suffix {suffix}")
        return False
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        futures = [executor.submit(run_nucleoatac, bam, bed, genome, outdir, suffix, threads, conda_env_name) for bam in bam_files]
        for future in as_completed(futures):
            future.result()

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run nucleoatac on filtered bam files")
    parser.add_argument("-I", "--input_dir", type=str, required=True, help="Path to the input directory")
    parser.add_argument("-O", "--outdir", type=str, required=True, help="Path to the output directory")
    parser.add_argument("-s", "--suffix", type=str, default=".filtered.bam", help="Suffix of the bam files")
    parser.add_argument("-b", "--bed", type=str, default="/home/shycheng/Projects/ATAC_current/2.Results/Results_202410/TSS_2kb_longest_cds.bed", help="Path to the bed file")
    parser.add_argument("-g", "--genome", type=str, default="/home/shycheng/genome/Schitosoma_jp/reName_chr/sjaV3_Hu/genome_fasta/genome.fa", help="Path to the genome fasta file")
    parser.add_argument("-t", "--threads", type=int, default=20, help="Number of threads")
    parser.add_argument("--log", type=str, default="run_nucleoatac.log", help="Path to the log file")
    
    args = parser.parse_args()

    BED = Path(args.bed)
    GENOME = Path(args.genome)
    INPUT_DIR = Path(args.input_dir)
    OUTDIR = Path(args.outdir)
    
    setup_logging(log_file=args.log)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    
    try:
        process_bam_files(INPUT_DIR, BED, GENOME, OUTDIR, suffix=args.suffix, threads=args.threads)
    except Exception as e:
        logging.error(f"Error processing bam files: {e}")
        sys.exit(1)
