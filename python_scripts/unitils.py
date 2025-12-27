import logging
from logging.handlers import RotatingFileHandler
import subprocess
from typing import List, Optional

def setup_logging(log_file: str = "bulkATAC_analysis.log") -> None:
    """Configure logging with console and file handlers."""
    logger = logging.getLogger()
    logger.setLevel(logging.DEBUG)

    formatter = logging.Formatter(
        '%(asctime)s - %(levelname)s - %(funcName)s - %(message)s',
        '%Y-%m-%d %H:%M:%S'
    )

    handlers = [
        (logging.StreamHandler(), logging.INFO),
        (RotatingFileHandler(log_file, maxBytes=5*1024*1024, backupCount=5), logging.DEBUG)
    ]

    for handler, level in handlers:
        handler.setLevel(level)
        handler.setFormatter(formatter)
        logger.addHandler(handler)

def run_command(conda_env_name: Optional[str] = None, 
                command: Optional[List[str]] = None, 
                activate_script: str = "~/miniconda3/etc/profile.d/conda.sh") -> bool:
    """Run a command in a specific conda environment."""
    if not command:
        raise ValueError("Command list cannot be empty")

    if conda_env_name:
        cmd = f". {activate_script} && conda activate {conda_env_name} && " + " ".join(command)
        shell = True
        executable='/bin/bash'
    else:
        cmd = command
        shell = False
        executable= None
    logging.info(f"Running command: {' '.join(cmd) if isinstance(cmd, list) else cmd}")

    try:
        subprocess.run(
            cmd,
            shell=shell,
            check=True,
            executable=executable,
            stderr=subprocess.PIPE
        )
        return True
    except subprocess.CalledProcessError as e:
        logging.error(f"Error executing command: {' '.join(cmd) if isinstance(cmd, list) else cmd}")
        logging.error(f"Error message: {e.stderr}")
        return False