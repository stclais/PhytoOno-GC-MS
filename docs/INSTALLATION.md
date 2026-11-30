# Installing PhytoOno

## Validated Environment

The initial development and validation were performed
on Linux using the ACES computing resource.

The exact direct dependencies are recorded in
requirements.txt.

A broader snapshot of the development environment
is recorded in environment-validated.txt.

Validated Python version: Python 3.11.18

## Standard Installation

From the PhytoOno repository directory:

    python3 -m venv .venv
    source .venv/bin/activate
    python3 -m pip install -r requirements.txt

On Windows, virtual environment activation differs:

    .venv\Scripts\activate

Windows and macOS compatibility have not yet been
independently validated.

## Dependency Check

    python3 -c "import rainbow, matchms, numpy, pandas, scipy, matplotlib, openpyxl; print('Dependencies available')"

## Pipeline Check

    python3 phytoono.py --version
    python3 phytoono.py --help

## High-Performance Computing

PhytoOno can be executed using an appropriate Python
or Conda environment on HPC systems.

Use compute allocations appropriate to the dataset
size and institutional computing policies.

## Required Research Inputs

Users must provide:

- Supported RAW instrument data.
- An appropriate EI reference spectral library.
- A project configuration file.
- Optional sample preparation metadata.

Raw research data and reference libraries are not
included in the repository.

## Installation Status

The pinned dependencies represent the successfully
tested development environment.

Installation into a newly created environment remains
to be independently verified.
