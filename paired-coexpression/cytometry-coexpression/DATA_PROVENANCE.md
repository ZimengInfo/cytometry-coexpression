# Data provenance and reuse

## Source and credit

**Gunther Glehr and James A. Hutchinson, University Hospital Regensburg.** [*Cross-platform cytometry benchmark data*](https://doi.org/10.5281/zenodo.17094078), version 1.0, Zenodo, record [17094078](https://zenodo.org/records/17094078). [Associated study](https://doi.org/10.1016/j.ebiom.2026.106427). The original deposit is the data source. The paired-coexpression analysis, software, summaries and plots are subsequent work, not products or endorsements of the depositors.

The [record](https://zenodo.org/records/17094078) was open on 19 December 2026 and listed [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). The deposit lists 1 January 2028 as its publication date. Use the version-specific DOI above. Credit the creators, retain applicable notices, link the license and describe changes when sharing covered materials. Privacy and consent are separate considerations.

**Changes relative to the deposit.** The analysis selects paired first visits and specified repeat-visit comparisons, reads the published counts, replays plot-specific gates on processed events, fits source-only rules, simulates the frozen measurement designs and summarizes results across records. It derives new aggregates, checks and exhibits. The release contains neither the source archives nor any re-encoded acquisition, participant-level table or fitted model. Use the original record for data. Preserve this credit and change statement with downstream summaries.

## Required downloads

Use these exact files, not alternative processing stages. Save them unmodified in one external directory. MD5 is the catalog field only. SHA-256 identifies the bytes used in the replay. Values were checked against the archived deposit metadata and the existing analytical lock.

| File | Bytes | Catalog MD5 |
|---|---:|---|
| [CORE.03-1-gatedCD3.7z](https://zenodo.org/records/17094078/files/CORE.03-1-gatedCD3.7z?download=1) | 795,637,863 | `9d899d8dfcfa71989c77ead402ae61ba` |
| [FORT.03-1-gatedCD3.7z](https://zenodo.org/records/17094078/files/FORT.03-1-gatedCD3.7z?download=1) | 37,520,339 | `92ebcb314864d28e5db6a71e5a8308ec` |
| [GATINGSETS.7z](https://zenodo.org/records/17094078/files/GATINGSETS.7z?download=1) | 661,496 | `5ea160857197289dc5a49bae18333e73` |
| [patientdata.7z](https://zenodo.org/records/17094078/files/patientdata.7z?download=1) | 23,122 | `f8226f6b12c34e45de8a86283c7709a4` |

```text
06029b3349df3d86bf9fc25fb57f1ef77249b63b21b9ef12e64cb4a0b19343ec  CORE.03-1-gatedCD3.7z
669d3918bb85ed6b116aa32dca92e46080dbb301c0cf5ab3109d5d5abe893335  FORT.03-1-gatedCD3.7z
ea5969e7538fae03d435634cec4c8344654e67ce06ee0405a1e1488749519f8b  GATINGSETS.7z
2d53e32d5535bcf13f18b393853ad1d29bc68a8c8a16f4d2c880cce29e637d9c  patientdata.7z
```

The full workflow reads these four archives and a separately compiled GatingSet descriptor. See [commands](REPRODUCIBILITY.md). The starting point is the published compensated CD3-gated files. Earlier compensation, initial CD3 selection and manual decisions on gate placement are outside the reconstruction.

## Report inputs

Twelve complete aggregate references and four table extracts support the displays and their checks. The extracts retain the fields used for Table S14, Tables S15–S17 and Figure 3. Some comparisons have small outcome counts. Unused blank fields do not mean zero. See [selection code](replay/summary_inputs.py). Detailed QC histograms, repeat-visit change files, shared-influence and separate opposing-pair tables are generated locally during full reconstruction and omitted from this package.

Figure 1 uses artificial records of 1,000 parent cells each. Its source is [synthetic_figure.py](studies/paired-coexpression/analysis/synthetic_figure.py). The empirical FORT pilot remains in the analysis. No participant record or lookup is used for the example.

The original study describes consent for publication of anonymized results. Keep downloaded data and local jobs private. Working directories can contain metadata, visit linkages and event files.

The [protocol](studies/paired-coexpression/PROTOCOL.md) describes a retrospective reanalysis. The historical plan and earlier archives are identified by digest for provenance. They are unnecessary for public replay.
