"""Runs gpu_measure.py on a machine with a large NVIDIA card (H100): one command, Windows or Linux.

    python gpu_run.py

Needs Python 3.11 or later, an NVIDIA driver, and access to PyPI (about 2 GB are downloaded).  Everything is put in the
folder "abs-gpu-env" next to this file; nothing of the system is changed.  Delete that folder afterwards.
To measure another card than the first one:  set the variable CUDA_VISIBLE_DEVICES to its number.

The result is results.json: it contains the models of the card and of the processor, the versions and the times.
"""
import pathlib, subprocess, sys, venv

HERE = pathlib.Path(__file__).resolve().parent
ENV = HERE / "abs-gpu-env"


def main():
    if sys.version_info < (3, 11):
        sys.exit(f"Python 3.11 or later is needed; this is {sys.version.split()[0]}.")
    try:
        smi = subprocess.run(["nvidia-smi", "--query-gpu=name,driver_version,memory.total,memory.used",
                              "--format=csv,noheader"], capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        sys.exit("nvidia-smi does not work: there is no NVIDIA driver, or no card visible.")
    print(smi)
    # CUDA 13 needs a driver of series 580 or later; older ones, frequent on servers, take CUDA 12.
    driver = int(smi.splitlines()[0].split(",")[1].strip().split(".")[0])
    package = "cupy-cuda13x[ctk]" if driver >= 580 else "cupy-cuda12x[ctk]"
    python = ENV / ("Scripts/python.exe" if sys.platform == "win32" else "bin/python")
    if not python.exists():
        venv.create(ENV, with_pip=True)
    print(f"Installing {package} and abspack in {ENV} ...", flush=True)
    subprocess.run([python, "-m", "pip", "install", "--quiet", package, "abspack"], check=True)

    measure = [python, str(HERE / "gpu_measure.py"), "--no-emulated"]   # the H100 has fast double precision
    print("\nShort trial ...", flush=True)
    subprocess.run(measure + ["--sizes", "1000", "--blocks", "128", "--panel-blocks", "128", "--repetitions", "1",
                              "--out", str(HERE / "trial.json")], check=True)
    print("\nFull measure: it saves after each size, so it can be stopped with Ctrl-C ...", flush=True)
    subprocess.run(measure + ["--sizes", "4000", "8000", "12000", "20000", "--blocks", "32", "128", "256", "512", "1024",
                              "--panel-blocks", "128", "256", "512", "--repetitions", "2",
                              "--out", str(HERE / "results.json")], check=True)
    print(f"\nDone. Send back the file {HERE / 'results.json'}")


if __name__ == "__main__":
    main()
