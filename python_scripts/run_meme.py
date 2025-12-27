#! /usr/bin/env python3
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import logging
import argparse
from unitils import setup_logging

def run_xstreme(fasta_file: Path,
                input_dir: Path,
                output_dir: Path,
                motifs_dir: Path):
    base_name = fasta_file.stem.replace(' ', '_')
    logging.info(f"Running xstreme for {base_name}")

    # Ensure all directories are absolute paths
    input_dir = input_dir.resolve()
    output_dir = output_dir.resolve()
    motifs_dir = motifs_dir.resolve()

    docker_command = [
        "docker", "run", "--rm", "-i",
        "-v", f"{str(input_dir)}:/data",
        "-v", f"{str(output_dir)}:/output",
        "-v", f"{str(motifs_dir)}:/motifs",
        "--user", "root",
        "memesuite/memesuite",
        "xstreme",
        "--p", f"/data/{fasta_file.name}",
        "--dna",
        "-m", "/motifs/pfm_list_sjv3.meme",#"/motifs/JASPAR2022_CORE_non-redundant_v2.meme",
        "-oc", f"/output/{base_name}"
    ]
    try:
        logging.info(f"Running command: {' '.join(docker_command)}")
        subprocess.run(docker_command, check=True)
    except subprocess.CalledProcessError as e:
        logging.error(f"An error occurred while running xstreme for {base_name}: {e}")

def main():
    parser = argparse.ArgumentParser(description="Run xstreme on a directory of fasta files")
    parser.add_argument("-I","--input_dir", type=Path, help="Input directory containing fasta files")
    parser.add_argument("-O","--output_dir", type=Path, help="Output directory for xstreme results")
    parser.add_argument("-m","--motifs_dir", type=Path,default=Path("/home/shycheng/Projects/scATAC/Projects_20240822/02.export/Tables/Motif_analysis/Xstreme_out/XSTREME_Cell_type_All/motifs"), 
                        help="Directory containing motifs")
    parser.add_argument("-j","--max_jobs", type=int,default=16, help="Maximum number of jobs to run concurrently")
    parser.add_argument("--log_file", type=Path,default=Path("run_meme.log"), help="Log file")
    args = parser.parse_args() 

    setup_logging(args.log_file)
    logging.info(f"Starting MEME analysis with {args.max_jobs} concurrent jobs")
    
    # Validate and prepare directories
    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    motifs_dir = Path(args.motifs_dir)
    
    if not input_dir.exists():
        raise FileNotFoundError(f"Input directory {input_dir} does not exist")
    if not motifs_dir.exists():
        raise FileNotFoundError(f"Motifs directory {motifs_dir} does not exist")
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # Get list of fasta files
    fa_files = list(input_dir.glob("*.fa"))
    if not fa_files:
        logging.warning("No .fa files found in input directory")
        return
        
    logging.info(f"Found {len(fa_files)} fasta files to process")
    
    # Process files concurrently
    with ThreadPoolExecutor(max_workers=args.max_jobs) as executor:
        futures = [
            executor.submit(run_xstreme, fa_file, args.input_dir, args.output_dir, args.motifs_dir)
            for fa_file in fa_files
        ]
    # Wait for all jobs to complete
    for future in as_completed(futures):
        try:
            future.result()
        except Exception as e:
            logging.error(f"An error occurred: {e}")
    logging.info("MEME analysis completed")

if __name__ == "__main__":
    main()
