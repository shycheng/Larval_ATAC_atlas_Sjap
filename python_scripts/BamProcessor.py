import argparse
import logging
import subprocess
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed

activate_script = "~/miniconda3/etc/profile.d/conda.sh" # as a global variable

def process_files(input_dir, output_dir, suffix, threads, max_workers, steps, conda_env_name):
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    bam_files = list(input_dir.glob(f"*{suffix}"))
    
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        futures = []
        for bam in bam_files:
            futures.append(executor.submit(process_single_file, bam, steps, output_dir, threads, conda_env_name))
        
        for future in as_completed(futures):
            input_bam, success, step = future.result()
            if success:
                logging.info(f"Successfully processed {step}: {input_bam.name}")
            else:
                logging.error(f"Failed to process {step}: {input_bam.name}")


def process_single_file(bam, steps, output_dir, threads, conda_env_name):
    for step in steps:
        if step == 'sort':
            success = sort_bam(bam, output_dir, threads, conda_env_name)
            if not success:
                return bam, False, 'sort'
        elif step == 'filter':
            success = filter_bam(bam, output_dir, threads, conda_env_name)
            if not success:
                return bam, False, 'filter'
        elif step == 'coverage':
            success = generate_coverage(bam, output_dir, threads, conda_env_name)
            if not success:
                return bam, False, 'coverage'
    return bam, True, 'all steps'

def sort_bam(input_bam, output_dir, threads, conda_env_name):
    sorted_bam = output_dir / f"{input_bam.stem}.sorted.bam"
    cmd = [
        "samtools", "sort",
        "-n",
        "-@", str(threads),
        "-O", "bam",
        "-o", str(sorted_bam),
        str(input_bam)
    ]
    return run_command_in_conda(conda_env_name, cmd)

def filter_bam(input_bam, output_dir, threads, conda_env_name):
    filtered_bam = output_dir / f"{input_bam.stem}.filtered.bam"
    filter_flag = "template_length >= 20 or template_length <= -20"
    
    cmd = [
        "sambamba", "view",
        "-f", "bam",
        "-F", f"'{filter_flag}'",  # Wrap the filter flag in quotes
        "-t", str(threads),
        "-o", str(filtered_bam),
        str(input_bam)
    ]
    return run_command_in_conda(conda_env_name, cmd)


def merge_bam(input_bams, output_bam, threads, conda_env_name):
    cmd = [
        "samtools", "merge",
        "-@", str(threads),
        "-o", str(output_bam),
        *[str(bam) for bam in input_bams]
    ]
    return run_command_in_conda(conda_env_name, cmd)    


def generate_coverage(input_bam, output_dir, threads, conda_env_name):
    # check if the input bam file is indexed
    index_bam = str(input_bam) + ".bai" # as a string
    if not Path(index_bam).exists():
        cmd = ["samtools", "index", str(input_bam), "-@", str(threads)]
        run_command_in_conda(conda_env_name, cmd)

    bigwig = output_dir / f"{input_bam.stem}.bw"
    cmd = [
        "bamCoverage",
        "-b", str(input_bam),
        "-o", str(bigwig),
        "--binSize", "10",
        "--normalizeUsing", "RPKM",
        "-p", str(threads)
    ]
    return run_command_in_conda(conda_env_name, cmd)


def run_command_in_conda(env_path, command):
    """Run a command in a specific conda environment."""
    cmd = f". {activate_script} && conda activate {env_path} && " + " ".join(command)
    logging.info(f"Running command: {cmd}")
    try:
        subprocess.run(cmd, shell=True, check=True, executable='/bin/bash', stderr=subprocess.PIPE)
        return True
    except subprocess.CalledProcessError as e:
        logging.error(f"Error executing command: {cmd}")
        logging.error(f"Error message: {e.stderr.decode()}")
        return False
    
def main():
    parser = argparse.ArgumentParser(description="Process BAM files for ATAC-seq analysis.")
    parser.add_argument("-I","--input_dir", help="Input directory containing BAM files")
    parser.add_argument("-O","--output_dir", help="Output directory for processed files")
    parser.add_argument("--suffix", default=".filtered.bam", help="Suffix of input BAM files")
    parser.add_argument("-t","--threads", type=int, default=8, help="Number of threads to use")
    parser.add_argument("--max_workers", type=int, default=12, help="Maximum number of concurrent processes")
    parser.add_argument("--steps", nargs="+", default=['sort', 'filter', 'coverage'], 
                        choices=['sort', 'filter', 'coverage'], help="Processing steps to perform")
    #parser.add_argument("--activate_script", default="~/miniconda3/etc/profile.d/conda.sh",help="Path to the conda executable")
    parser.add_argument("--env_path", default='atac',help="Path to the conda environment")
    parser.add_argument("--log", default="bam_processing.log", help="Log file path")
    args = parser.parse_args()

    conda_env_name = args.env_path
    # Set up logging
    logging.basicConfig(filename=args.log, level=logging.INFO,
                        format='%(asctime)s - %(levelname)s - %(message)s')

    # Log the command used to run the script
    import sys
    command = f"python {' '.join(sys.argv)}"
    logging.info(f"Run command: {command}")

    # Run the processing
    process_files(args.input_dir, args.output_dir, args.suffix, args.threads, args.max_workers, args.steps, conda_env_name)

if __name__ == "__main__":
    main()
    