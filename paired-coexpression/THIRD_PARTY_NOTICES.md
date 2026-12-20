# Credits and scope

Runlin Hou and Zimeng Wang are credited for software in the accompanying study. No blanket open-source license has been assigned. The original data license applies to covered data. Dependencies retain their respective terms.

The data originate from Gunther Glehr and James A. Hutchinson, [Cross-platform cytometry benchmark data, version 1.0](https://doi.org/10.5281/zenodo.17094078), Zenodo, under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [data provenance](cytometry-coexpression/DATA_PROVENANCE.md) for the changes and scope of reuse.

Full reconstruction reads files in the [cytolib 2.16.0](https://github.com/RGLab/cytolib/tree/939e51d8972c5ca5b8a4f016fc7e81cda0eed4df) format using a [schema](https://github.com/RGLab/RProtoBufLib/blob/e3138e734c03913d742ebc6347c463a56afa9976/inst/include/GatingSet.proto) obtained by the analyst from RGLab's RProtoBufLib 2.13.1 under its applicable terms. Consult the upstream [DESCRIPTION](https://github.com/RGLab/RProtoBufLib/blob/e3138e734c03913d742ebc6347c463a56afa9976/DESCRIPTION) and [LICENSE](https://github.com/RGLab/RProtoBufLib/blob/e3138e734c03913d742ebc6347c463a56afa9976/LICENSE). This package contains no upstream schema, reduced replacement schema, compiled descriptor, R package or binary. No upstream endorsement is implied.

Python packages, Protocol Buffers compiler, uv and 7-Zip are installed separately.

## Quadrant-table analysis

The additional analyses use the same public source listed above. They select first specimens, compare archived gates on common parent events, compute bounds, summarize donor comparisons and describe the two CD57-positive phenotypes. These summaries and the resulting study graphics are derived analyses. The worked example uses synthetic counts. The source dataset license applies to material it covers. No open-source license has been assigned to the original software. The Matplotlib, NumPy, Pillow and Protocol Buffers dependencies are obtained separately under their own terms.
