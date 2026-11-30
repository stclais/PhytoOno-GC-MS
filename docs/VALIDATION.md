# PhytoOno Validation

## Version 0.1.0

Validation performed November 30, 2026, using
Texas A&M University's ACES computing resource
through ACCESS-CI.

## Research datasets

| Dataset | Samples | Analytical comparisons |
|---|---:|---:|
| January 2026 Spirulina extracts | 2 | 3/3 passed |
| November 2026 botanical extracts | 11 | 3/3 passed |
| Total | 13 | 6/6 passed |

## Analytical reproducibility

Generalized PhytoOno outputs were compared against
the original dataset-specific analytical scripts.

Exact dataframe equality was demonstrated for:

- Top three MoNA spectral library matches
- Best spectral library matches
- Extracted background-corrected mass spectra

All six comparisons passed.

## Integrated pipeline performance

November 2026 botanical dataset:

- Samples processed: 11
- Successful raw data decoding: 11/11
- Detected chromatographic peaks: 1128
- Library matches: 3384
- Peaks flagged for QC review: 229
- Excel workbook worksheets: 7
- PDF spectral atlas: generated
- Total runtime: approximately 41.4 seconds

## Instrument data characteristics

- Acquired mass range: m/z 35-423
- Retention time range: approximately 2.05-15.00 min
- Scans per sample: 3106-3107

## Scope of validation

These tests demonstrate computational reproducibility
relative to the original research scripts.

They do not establish independent chemical identity,
quantitative accuracy, or universal instrument
compatibility.

Additional validation is needed for other instrument
formats, acquisition parameters, operating systems,
clean software installations and reference libraries.

All compound assignments remain tentative.

## EI Reference Library Reproducibility

The generalized EI library preparation utility was
tested against the original MoNA reference library
used in the validated research analyses.

The regenerated and original filtered MSP libraries
were compared using SHA-256 checksums and binary
file comparison.

Result: PASS - byte-for-byte identical libraries.
