# Paired cytometry coexpression

Software for *What can single-marker counts establish about T-cell coexpression? Paired flow cytometry across donors and visits*.

- [Generate the seven figures and 18 table bodies](cytometry-coexpression/REPRODUCIBILITY.md#1-render-the-figures-and-tables) from bundled summaries without downloading any study data. Figure 1 uses synthetic counts. The other six figures and all tables use empirical aggregates.
- [Reconstruct the analysis](cytometry-coexpression/REPRODUCIBILITY.md#2-reconstruct-the-analyses) using the four data archives and a separately compiled gate descriptor.
- [Use the count calculator](cytometry-coexpression/README.md) to compare two specimens.
- Read the [protocol](cytometry-coexpression/studies/paired-coexpression/PROTOCOL.md), [data provenance](cytometry-coexpression/DATA_PROVENANCE.md) and [software notices](THIRD_PARTY_NOTICES.md).

Run the guide's commands from this directory. Keep downloads and job outputs private. Leave the inner `cytometry-coexpression/` directory unchanged.

## Verification scope

The original workflow reproduced 86 analytical files on Windows from published CD3-gated files. This edition retains the expected hashes and row counts for all 86. It separates the external gate schema and limits the stored report inputs. Rendering and local compilation of the original gate descriptor were checked separately on Linux. The revised workflow has not undergone another full run from acquisitions.
