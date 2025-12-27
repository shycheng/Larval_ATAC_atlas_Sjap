#! /usr/bin/env python3
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import logging
from unitils import run_command, setup_logging
import argparse
import sys

def convert_bedgraph_to_bigwig(bedgraph: Path, 
                               output_dir: Path, 
                               genome_size: Path, 
                               conda_env_name: str = "atac"):
    """convert bedgraph file to bigwig"""
    # check if the output directory exists
    output_dir.mkdir(parents=True, exist_ok=True)
    # validate the input files
    if not bedgraph.exists():
        logging.error(f"Bedgraph file {bedgraph} does not exist")
        return False
    if not genome_size.exists():
        logging.error(f"Genome size file {genome_size} does not exist")
        return False
    try:
        if bedgraph.suffix == '.gz':
            # Gunzip the file
            gunzip_cmd = ["gunzip", "-f", str(bedgraph)]
            logging.info(f"Gunzipping {bedgraph.name}")
            run_command(conda_env_name = None, command = gunzip_cmd)
            # Get the unzipped file path
            unzipped_file = bedgraph.with_suffix('')
        else:
            unzipped_file = bedgraph

        # Create the output bigwig file path
        bw_file_path = output_dir / unzipped_file.with_suffix('.bw')

        # Convert bedgraph to bigwig
        logging.info(f"Converting {unzipped_file.name} to {bw_file_path.name}")
        success = run_command(conda_env_name, ["bedGraphToBigWig", str(unzipped_file), str(genome_size ), str(bw_file_path)])

        return success
    except Exception as e:
        logging.error(f"Error processing file {bedgraph}: {str(e)}")
        return False



def create_matrix_commands(bigwig_files: list, 
                           output_dir: Path, 
                           output_name: str, 
                           ref_bed: Path, 
                           threads: int, 
                           **kwargs):
    # ext_size=800, body_length=4000
    common_args = [
        "-R", str(ref_bed),
        "-p", str(threads),
        "-b", str(kwargs["ext_size"]),
        "-a", str(kwargs["ext_size"]),
        "-S"
    ] + [str(file) for file in bigwig_files]

    scale_regions_cmd = [
        "computeMatrix", "scale-regions",
        "--regionBodyLength", str(kwargs["body_length"]),
        *common_args,
        "--skipZeros",
        "-o", str(output_dir / f"{output_name}_ScaleRegions.gz")
    ]

    reference_point_cmd = [
        "computeMatrix", "reference-point",
        *common_args,
        "--missingDataAsZero",
        "--skipZeros",
        "--sortRegions", "descend",
        "-o", str(output_dir / f"{output_name}_ReferencePoint.gz")
    ]

    return [scale_regions_cmd, reference_point_cmd]




def create_matrix_commands_nucleoatac(input_dir: Path,
                                      output_dir: Path,
                                      ref_bed: Path,
                                      threads: int,
                                      sample_groups: list = ["Egg", "Mir", "Spo", "Cer"],
                                      datatype_array: list = ["occ", "nucleoatac_signal", "nucleoatac_signal.smooth"],
                                      **kwargs):
    """
    Create computeMatrix commands
    input:
        input_dir: Path, directory containing the nucleoatac output files(which have converted the bedgraph to bigwig)
        output_dir: Path, directory to save the matrix files
        ref_bed: Path, reference bed file
        threads: int, number of threads
        sample_groups: list, list of sample groups
        datatype_array: list, list of data types
    output:
        commands: list, list of computeMatrix commands
    """
    # Check matrix_dir
    if not output_dir.exists():
        output_dir.mkdir(parents=True, exist_ok=True)
    # Check bigwig files
    bigwig_files = list(input_dir.glob("*.bw"))
    if not bigwig_files:
        logging.error("No bigwig files found in the directory")
        return
    else:
        logging.info(f"Found {len(bigwig_files)} bigwig files in the directory, proceeding...")

    commands = []
    for datatype in datatype_array:
        logging.info(f"Creating computeMatrix commands for {datatype}")
        bigwig_files_datatype = [file for file in bigwig_files if f"{datatype}.bw" in file.name]
        if sample_groups:
            # Rank the bigwig files by sample_groups
            ranked_bigwig_files = []
            for group in sample_groups:
                group_files = [file for file in bigwig_files_datatype if group in file.name]
                ranked_bigwig_files.extend(group_files)
            bigwig_files_datatype = ranked_bigwig_files 
        output_name = f"matrix_{datatype}"
        cmd = create_matrix_commands(bigwig_files_datatype, output_dir, output_name, ref_bed, threads, **kwargs)
        commands.extend(cmd)
    return commands



def create_plot_commands_nucleoatac(matrix_dir: Path, 
                        datatype_array: list, 
                        color_map: list = ["Purples", "Oranges", "Blues", "Greens"], 
                        heatmap_height: int = 56, 
                        heatmap_width: int = 8, 
                        dpi: int = 300):
    commands = []
    for datatype in datatype_array:
        for type in ["ScaleRegions", "ReferencePoint"]:
            matrix_file = matrix_dir / f"matrix_{datatype}_{type}.gz"
            if matrix_file.exists():
                commands.extend([
                    ["plotProfile",
                    "-m", str(matrix_file),
                    "-out", str(matrix_dir / f"profile_{datatype}_{type}.pdf"),
                    "--dpi", str(dpi),
                    "--plotHeight", str(10),
                    "--plotWidth", str(12),
                    "--perGroup"],
                    [
                    "plotHeatmap",
                    "-m", str(matrix_file),
                    "-out", str(matrix_dir / f"heatmap_{datatype}_{type}.pdf"),
                    "--sortRegions", "descend",
                    "--colorMap"] + color_map + [
                    "--heatmapHeight", str(heatmap_height),
                    "--heatmapWidth", str(heatmap_width),
                    "--dpi", str(dpi)]
                    ])
            else:
                logging.error(f"File {matrix_file} does not exist")
    return commands


def run_nucleoatac_plot(input_dir: Path,
                        output_dir: Path,
                        genome_size: Path,
                        ref_bed: Path,
                        threads: int,
                        max_workers: int,
                        conda_env_name: str = "atac",
                        sample_groups: list = ["Egg", "Mir", "Spo", "Cer"],
                        datatype_array: list = ["occ", "nucleoatac_signal", "nucleoatac_signal.smooth"],
                        **kwargs):
    """
    Run nucleoatac plot analysis in three steps:
    1. Convert bedgraph files to bigwig
    2. Create and run matrix commands
    3. Create and run plot commands
    """
    # Setup output directory
    matrix_dir = output_dir / "matrix"
    matrix_dir.mkdir(parents=True, exist_ok=True)

    # Step 1: Convert bedgraph to bigwig
    bedgraph_files = list(input_dir.glob("*.bedgraph")) + list(input_dir.glob("*.bedgraph.gz"))
    if not bedgraph_files:
        logging.error("No bedgraph files found in the directory")
        return
    logging.info(f"Found {len(bedgraph_files)} bedgraph files in the directory, proceeding...")
    
    def run_conversion():
        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            futures = [executor.submit(convert_bedgraph_to_bigwig, bedgraph, output_dir, genome_size, conda_env_name) 
                      for bedgraph in bedgraph_files]
            for future in as_completed(futures):
                future.result()

    # Step 2: Create and run matrix commands
    def run_matrix_analysis():
        matrix_commands = create_matrix_commands_nucleoatac(
            output_dir, matrix_dir, ref_bed, threads, sample_groups, datatype_array,
            ext_size=kwargs["ext_size"], body_length=kwargs["body_length"]
        )
        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            futures = [executor.submit(run_command, conda_env_name, cmd) for cmd in matrix_commands]
            for future in as_completed(futures):
                future.result()

    # Step 3: Create and run plot commands
    def run_plot_analysis():
        plot_commands = create_plot_commands_nucleoatac(
            matrix_dir, datatype_array, heatmap_height=56, heatmap_width=8, dpi=300
        )
        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            futures = [executor.submit(run_command, conda_env_name, cmd) for cmd in plot_commands]
            for future in as_completed(futures):
                future.result()
    def check_bigwig_files():
        bigwig_files = list(output_dir.glob("*.bw"))
        if len(bigwig_files) != len(bedgraph_files):
            logging.error("Number of bigwig files does not match number of bedgraph files")
            return False
        return True

    def check_matrix_files():
        matrix_files = list(matrix_dir.glob("*.gz"))
        if len(matrix_files) != len(datatype_array) * 2:
            logging.error("Number of matrix files does not match number of data types")
            return False
        return True 
    # Execute steps in order with error handling and resumption capability
    steps = [
        ("conversion", run_conversion),
        ("matrix_analysis", run_matrix_analysis), 
        ("plot_analysis", run_plot_analysis)
    ]

    for step_name, step_func in steps:
        try:
            logging.info(f"Starting {step_name} step...")
            if step_name == "conversion":
                if check_bigwig_files():
                    logging.info("Bigwig files already exist, skipping conversion")
                else:
                    step_func()
            elif step_name == "matrix_analysis":
                if check_matrix_files():
                    logging.info("Matrix files already exist, skipping matrix analysis")
                else:
                    step_func()
            else:   
                step_func()
            logging.info(f"Completed {step_name} step successfully")
        except Exception as e:
            logging.error(f"Error in {step_name} step: {str(e)}")
            raise




if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run nucleoatac plot")
    parser.add_argument("-I","--input_dir", type=Path, required=True, help="Input directory containing the bedgraph files")
    parser.add_argument("-O","--output_dir", type=Path, required=True, help="Output directory")
    parser.add_argument("-g","--genome_size", type=Path, default="/home/shycheng/genome/Schitosoma_jp/reName_chr/sjaV3_Hu/genome_fasta/genome.fa.size", help="Genome size file")
    parser.add_argument("-b","--ref_bed", type=Path, default="/home/shycheng/genome/Schitosoma_jp/reName_chr/sjaV3_Hu/annotation/genes.bed", help="Reference bed file")
    parser.add_argument("-T","--threads", type=int, default=12, help="Number of threads")
    parser.add_argument("-W","--max_workers", type=int, default=12, help="Number of max workers")
    parser.add_argument("--conda_env_name", type=str, default="atac", help="Conda environment name")
    parser.add_argument("--sample_groups", type=str, nargs="+", default=["Egg", "Mir", "Spo", "Cer"], help="Sample groups")
    parser.add_argument("--datatype_array", type=str, nargs="+", default=["occ", "nucleoatac_signal", "nucleoatac_signal.smooth"], help="Data types")
    parser.add_argument("-e","--ext_size", type=int, default=800, help="Extension size")
    parser.add_argument("-l","--body_length", type=int, default=4000, help="Body length")
    parser.add_argument("--logfile", type=Path, default="run_nucleoatac_plot.log", help="Log file")
    args = parser.parse_args()
    setup_logging(log_file=args.logfile)
    try:
        run_nucleoatac_plot(args.input_dir, 
                            args.output_dir, 
                            args.genome_size,
                            args.ref_bed, 
                            args.threads, 
                            args.max_workers, 
                            args.conda_env_name, 
                            args.sample_groups, 
                            args.datatype_array, 
                            ext_size=args.ext_size, 
                            body_length=args.body_length)
    except Exception as e:
        logging.error(f"Error: {str(e)}")
        sys.exit(1)