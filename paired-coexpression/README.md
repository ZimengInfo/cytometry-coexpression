# Paired cytometry coexpression from archived quadrant tables

**Software 1.1.0** · [Citation](CITATION.cff) · [Changes](CHANGELOG.md) · [Data and third-party notices](THIRD_PARTY_NOTICES.md)

This release accompanies *Identifying donor differences in T-cell phenotype frequencies from archived flow cytometry quadrant tables*. Two quadrant tables can describe CD27/CD28 and CD57/CD27 on the same parent events without giving the CD28/CD57 count. The software computes the feasible integer counts, then checks whether all feasible frequencies put the same donor higher on paired Navios and CytoFLEX LX acquisitions.

## Start with the current study

From the extracted `paired-coexpression` directory or the corresponding directory in the repository, use Python 3.10 or newer. The worked example needs only the Python standard library.

```sh
python -B quadrant-tables/code/worked_example.py
```

To generate the article figures and supplementary tables, install Matplotlib in a Python environment and choose a new output directory. The reference plots used Python 3.12 and Matplotlib 3.10.8. The following command works without study downloads or private inputs.

```sh
python -m pip install matplotlib==3.10.8
python -B render_quadrant_tables.py --out ../quadrant-exhibits
```

The command writes `fig1.pdf`, `fig2.pdf`, `fig3.pdf` and `tables.tex`. The TeX file is a fragment for the Wiley supplement. Figure 1 uses synthetic tables. Figures 2 and 3 use aggregate comparisons. See the [study guide](quadrant-tables/README.txt) for individual commands, the main-table inputs and optional raster exports.

| Question | Where to look |
| --- | --- |
| Which unreported counts are possible? | [Integer bounds](quadrant-tables/code/core.py) and [worked example](quadrant-tables/code/worked_example.py) |
| How are archived gates compared? | [Gate metadata](quadrant-tables/code/gate_metadata.py) and [analysis launcher](quadrant-tables/code/run_stage3b.py) |
| Which results underlie the article? | [Three aggregate archives](quadrant-tables/results/) for sensitivity, paired comparisons and the exploratory analysis of CD28 expression |
| How are donor composition and paired differences summarized? | [Definitions and denominators](quadrant-tables/code/METHODS.md) and [follow-up script](quadrant-tables/code/stage_b.py) |

The results are retrospective and exploratory. Within an acquisition the tables must cover the same events. A pair can remain unresolved even when its measured frequencies differ. The software provides no clinical classifications.

## Optional reconstruction from acquisitions

The [input replay guide](cytometry-coexpression/REPRODUCIBILITY.md#2-reconstruct-the-analyses) describes the source archives, environments and GatingSet descriptor. The earlier study uses a separate directory. A completed replay supplies `analysis/local` inside its private job. Use that directory with Section 4 of the [quadrant-table guide](quadrant-tables/README.txt). Section 3 describes how to use existing frozen results for the follow-up. Keep job directories, identifiers, event labels, counts by donor and private configurations outside the repository.

The [source dataset](https://doi.org/10.5281/zenodo.17094078) and the external format definition must be obtained separately. The article uses the aggregate summaries distributed here. The analytical files under `cytometry-coexpression/` are preserved from [software 1.0.0](https://doi.org/10.5281/zenodo.25420957).

## Earlier study of donors and visits

Software for *What can single-marker counts establish about T-cell coexpression? Paired flow cytometry across donors and visits*.

- [Generate the seven figures and 18 table bodies](cytometry-coexpression/REPRODUCIBILITY.md#1-render-the-figures-and-tables) from bundled summaries without downloading any study data. Figure 1 uses synthetic counts. The other six figures and all tables use empirical aggregates.
- [Reconstruct the analysis](cytometry-coexpression/REPRODUCIBILITY.md#2-reconstruct-the-analyses) using the four data archives and a separately compiled gate descriptor.
- [Use the count calculator](cytometry-coexpression/README.md) to compare two specimens.
- Read the [protocol](cytometry-coexpression/studies/paired-coexpression/PROTOCOL.md), [data provenance](cytometry-coexpression/DATA_PROVENANCE.md) and [software notices](THIRD_PARTY_NOTICES.md).

Run the earlier guide's commands from the directory containing this README. Keep downloads and job outputs private. Leave the inner `cytometry-coexpression/` directory unchanged.

### Scope of the earlier checks

The original workflow reproduced 86 analytical files on Windows from published CD3-gated files. This edition retains the expected hashes and row counts for all 86. It separates the external gate schema and limits the stored report inputs. Rendering and local compilation of the original gate descriptor were checked separately on Linux. The revised workflow has not undergone another full run from acquisitions.
