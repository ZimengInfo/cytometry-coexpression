"""Render the three figures and supplementary tables from packaged data only."""
import argparse
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="A new output directory")
    args = parser.parse_args()
    out = args.out.expanduser().resolve()
    study = Path(__file__).resolve().parent / "quadrant-tables"
    if out.exists() or out.is_symlink():
        parser.error("Choose a new output directory.")
    if study.parent in out.parents:
        parser.error("Keep output outside paired-coexpression.")
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as temp:
        stage = Path(temp) / "exhibits"
        stage.mkdir()
        def run(name, *options, stdout=None):
            subprocess.run([sys.executable, "-B", "-X", "utf8", str(study / "figures" / name),
                            *map(str, options)], stdout=stdout, check=True)
        run("plot_example.py", "--out", stage)
        run("plot_recovery.py", study / "results" / "Cytometry_Stage3B_aggregates.zip",
            "--out", stage)
        with (stage / "tables.tex").open("xb") as tables:
            run("supplement_tables.py", stdout=tables)
        out.mkdir()
        for path in stage.iterdir():
            path.rename(out / path.name)
    print(f"Figures 1 through 3 and supplementary tables written to {out}")


if __name__ == "__main__":
    main()
