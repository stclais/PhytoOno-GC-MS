
<p align="center">
  <img src="phytoono.png" alt="PhytoOno - Decoding Plants Through Chemistry" width="650">
</p>

# PhytoOno

### An Open-Source Python Pipeline for GC–EI–MS Analysis

*From raw instrument data to chemical discovery.*

## Overview

PhytoOno is a Python-based computational pipeline for
gas chromatography–electron ionization–mass spectrometry
(GC–EI–MS) data analysis, exploratory chemical research,
and science education.

Originally developed for botanical extract research and
undergraduate research training, PhytoOno integrates raw
instrument data decoding, chromatographic signal processing,
mass spectral extraction, reference library screening,
quality control, and scientific reporting.

The pipeline is designed to make computational chemical
analysis more accessible to researchers, educators, and
students.

## Key Features

- Direct decoding of supported RAW instrument directories
  using Rainbow.
- Total ion chromatogram (TIC) reconstruction.
- Median-filter chromatographic baseline estimation.
- Automated chromatographic peak detection.
- Background-corrected EI mass spectral extraction.
- MoNA reference spectral library screening.
- Sparse matrix nominal-mass cosine similarity.
- Three ranked library candidates per detected peak.
- Diagnostic ion monitoring and quality control.
- Individual sample PDF reports.
- Consolidated PDF spectral atlas.
- Comprehensive seven-worksheet Excel workbook.
- Configurable project and sample metadata.
- Single-command pipeline execution.

## Workflow

    Raw instrument data
            |
            v
    Raw data validation
            |
            v
    Chromatographic peak detection
            |
            v
    Background-corrected EI spectra
            |
            v
    MoNA spectral library screening
            |
            v
    Quality control and interpretation
            |
            v
    CSV data + PDF reports + Excel workbook

## Installation

Create an isolated Python environment and install
the validated direct dependencies:

    python3 -m venv .venv
    source .venv/bin/activate
    python3 -m pip install -r requirements.txt

See docs/INSTALLATION.md for additional information.

## Reference Spectral Library

PhytoOno uses EI reference spectra from MassBank of
North America (MoNA).

https://mona.fiehnlab.ucdavis.edu/

Download an appropriate GC-MS spectral library in MSP
format, subject to the applicable data usage terms.

Prepare the EI library using:

    python3 scripts/build_ei_library.py \
        --source library/MoNA-export-GC-MS_Spectra.msp \
        --output library/MoNA_EI_filtered.msp \
        --report results/MoNA_EI_inventory.csv

The library preparation utility retains records explicitly
classified as EI and reports their ionization energy metadata.

Reference spectra are not distributed with PhytoOno.

## Quick Start

1. Place supported RAW instrument directories in raw/.
2. Prepare the reference spectral library.
3. Customize examples/project.json.
4. Customize examples/sample_metadata.json.
5. Run the pipeline:

       python3 phytoono.py --config examples/project.json

Relative paths are resolved from the project configuration
file location.

The output directory must be new or empty.

## Output Structure

    results/example_run/
        run_configuration.json
        tics/
        mona_screen/
        student_figures/
        consolidated/
            PhytoOno_student_atlas.pdf
            PhytoOno_comprehensive_results.xlsx

The comprehensive Excel workbook includes:

1. Read Me
2. Sample Summary
3. Consolidated Peaks
4. All Library Matches
5. Example Spectra
6. Chromatograms
7. QC Flags

## Validation

PhytoOno was evaluated using two botanical research
datasets on the ACES computing resource through ACCESS-CI.

| Dataset | Samples | Reproducibility comparisons |
|---|---:|---:|
| January 2026 Spirulina | 2 | 3/3 passed |
| November 2026 botanicals | 11 | 3/3 passed |
| Total | 13 | 6/6 passed |

Exact dataframe equality was demonstrated between
the generalized pipeline and the original research
scripts for top-three library matches, best matches,
and extracted mass spectra.

The integrated November pipeline processed:

- 11 samples
- 1,128 chromatographic peaks
- 3,384 spectral library matches
- 229 peaks flagged for QC review

The complete integrated workflow finished in approximately
41.4 seconds in the tested ACES environment.

See docs/VALIDATION.md for validation details.

## Scientific Limitations

PhytoOno provides tentative spectral library assignments,
not definitive chemical identification.

- Spectral similarity does not establish compound identity.
- Chromatographic coelution remains possible.
- Chromatographic deconvolution is not implemented.
- Retention indices are not calculated.
- Peak intensities are not normalized between samples.
- Biological activity cannot be inferred from detection alone.
- Diagnostic ions are not necessarily compound-specific.
- Instrument compatibility depends on Rainbow support.
- Scan-based processing parameters may require adaptation
  for different acquisition conditions.

Validation currently demonstrates computational
reproducibility for the tested datasets and environment.

## Educational Applications

PhytoOno supports undergraduate research, analytical
chemistry, biotechnology, plant science, bioinformatics,
natural products research, and computational science
education.

It provides a practical connection between hands-on
instrument operation, scientific programming, data
interpretation, and research communication.

## Documentation

- docs/INSTALLATION.md
- docs/METHODS.md
- docs/VALIDATION.md
- CHANGELOG.md

## Acknowledgments

PhytoOno is named in honor of Bob Ono.

The project builds upon the open-source scientific
Python ecosystem, Rainbow, matchms, and the MoNA
spectral reference resource.

Computational development and validation were performed
using ACES resources through ACCESS-CI.

## Version

0.1.0 — Initial development release.

## Author

Savanah Senn, Los Angeles Pierce College.

## Citation

Senn, S. (2026). PhytoOno: An Open-Source Python
Pipeline for GC-EI-MS Analysis (Version 0.1.0)
[Computer software].

https://github.com/stclais/PhytoOno-GC-MS

See CITATION.cff for machine-readable citation metadata.

## License

PhytoOno is distributed under the MIT License.

See LICENSE for details. Third-party software and
reference spectral libraries retain their respective
licenses and usage terms.
