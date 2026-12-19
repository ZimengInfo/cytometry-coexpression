# Reproducing the paired-coexpression study

Run commands from the directory containing the sealed `cytometry-coexpression/` folder. Keep inputs, software environments and outputs outside that folder. Use a short private path and a new output directory for each run.

## 1. Render the figures and tables

This route uses only the included summaries and synthetic example. Use [uv](https://docs.astral.sh/uv/) and CPython 3.12.14. On Windows, use PowerShell.

```powershell
uv venv --python 3.12.14 .\display-env
uv pip install --python .\display-env\Scripts\python.exe -r .\cytometry-coexpression\replay\requirements-312.txt
.\display-env\Scripts\python.exe -I -B .\cytometry-coexpression\studies\paired-coexpression\reproduce.py --release-root .\cytometry-coexpression --output .\exhibits
```

On Linux, use the following commands.

```sh
uv venv --python 3.12.14 display-env
uv pip install --python display-env/bin/python -r cytometry-coexpression/replay/requirements-312.txt
display-env/bin/python -I -B cytometry-coexpression/studies/paired-coexpression/reproduce.py --release-root cytometry-coexpression --output exhibits
```

Expect seven PDFs under `exhibits/figures` and 18 editable LaTeX table bodies under `exhibits/tables`. The worker verifies source, input hashes, synthetic arithmetic, table-body identities and output names. It does not estimate donor-level results. No TeX installation is needed.

## 2. Reconstruct the analyses

The historical full run used Windows x86-64, CPython 3.13.5 and 3.12.14, uv 0.12.17 and 7-Zip 24.09 x64. Install the pinned packages while online. Use separate environments. Check the exit code after each command.

### Prepare the runtimes

```powershell
$env:UV_CACHE_DIR = Join-Path $PWD 'wheel-cache'
uv python install 3.13.5 3.12.14 --install-dir .\py --no-bin --no-registry --no-config
uv venv --no-config --offline --python .\py\cpython-3.13.5-windows-x86_64-none\python.exe .\env313
uv venv --no-config --offline --python .\py\cpython-3.12.14-windows-x86_64-none\python.exe .\env312
uv pip install --no-config --link-mode copy --python .\env313\Scripts\python.exe -r .\cytometry-coexpression\replay\requirements-313.txt
uv pip install --no-config --link-mode copy --python .\env312\Scripts\python.exe -r .\cytometry-coexpression\replay\requirements-312.txt
uv pip check --no-config --offline --python .\env313\Scripts\python.exe
uv pip check --no-config --offline --python .\env312\Scripts\python.exe
```

To rebuild offline, retain the installers, interpreters and populated cache. Set `UV_CACHE_DIR` to the same cache and add `--offline` to both package installation commands. Do not combine the package sets.

### Download the four study inputs

Place the four unchanged files from [Data provenance](DATA_PROVENANCE.md) together under `data/` with no additional files. The launcher checks sizes and SHA-256 values. Use a trusted [7-Zip](https://www.7-zip.org/) 24.09 installation only with those fixed inputs in an isolated environment. Supply the full path if it is unavailable on PATH.

### Local format descriptor for full replay

For full replay, obtain the [original GatingSet.proto](https://github.com/RGLab/RProtoBufLib/blob/e3138e734c03913d742ebc6347c463a56afa9976/inst/include/GatingSet.proto) from RGLab under its applicable terms. Save the raw bytes unchanged as `format/GatingSet.proto` in a private folder alongside the project. Keep it separate from the four data archives. The format file and its compiled descriptor are local dependencies and are excluded from this distribution. Rendering alone needs neither.

Run from the parent of `cytometry-coexpression/`. Install the compiler in its own environment while online. The compilation itself runs offline. The script checks both SHA-256 values against the historical identities and refuses to overwrite an existing file.

```powershell
uv venv --no-config --offline --python .\py\cpython-3.12.14-windows-x86_64-none\python.exe .\format-env
uv pip install --no-config --link-mode copy --python .\format-env\Scripts\python.exe grpcio-tools==1.75.1
.\format-env\Scripts\python.exe -I -B .\cytometry-coexpression\replay\prepare_descriptor.py --schema .\format\GatingSet.proto --out .\format\gs_descriptor.bin
```


### Run the reconstruction

```powershell
.\env313\Scripts\python.exe -I -B .\cytometry-coexpression\replay\verify_bundle.py
.\env313\Scripts\python.exe -I -B .\cytometry-coexpression\replay\run.py public --data .\data --descriptor .\format\gs_descriptor.bin --python312 .\env312\Scripts\python.exe --seven-zip 7z --out .\jobs\public
```

A completed job requires a zero exit code, `PASS.json` and no `STOP.json`. Expect 86 recomputed outputs, 12 direct comparisons, 74 checksum-only comparisons, seven figures and 18 tables. Every output is checked against its historical SHA-256 and record count. The four display extracts are checked separately after projection. Holders of the five historical result archives may add `--archives` followed by their directory for 86 direct comparisons.

The `regenerated/` directory contains the analytical results. The `saved_exports/` and `rebuilt_exports/` directories must match, including the synthetic diagram. The 24 empirical exhibits have historical Windows fingerprints in `replay/checks/exports.csv`. Binary PDFs depend on platform. The full launcher uses historical Windows fingerprints or the corresponding recorded Linux fingerprints. For viewing displays alone use section 1.

### Verification scope

The earlier full pipeline was tested before the separate format dependency and synthetic illustration were introduced. Rendering and descriptor compilation were tested separately for this edition. A new full acquisition-level run was not performed. Files in `replay/checks/` document historical comparisons. Each job creates new receipts.

The FORT influence check retains its historical ledger label and compares the generated file to its original SHA-256 without bundling the table. Before the matched analysis, regenerated paired tables must match their original hashes. A separate direct comparison is possible with the original controls.

On failure, keep the private job, inspect `STOP.json` and the first failing log, then check filenames, versions and fingerprints. Never rehash changed outputs to force acceptance. Manifests check file consistency, not authorship.
