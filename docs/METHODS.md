# PhytoOno Computational Methods

## 1. Instrument Data Decoding

Supported RAW directories are decoded using Rainbow
with a nominal mass bin width of 1.0.

Retention times, mass-to-charge values, and measured
ion intensities are extracted from MS detector data.

## 2. Total Ion Chromatogram

The TIC is calculated by summing measured ion
intensities across the mass dimension for each scan.

## 3. Baseline Estimation

A median filter with a window size of 81 scans and
nearest-edge handling is applied to the TIC.

The estimated baseline is subtracted from the
measured TIC. Negative corrected intensities are
set to zero.

## 4. Chromatographic Peak Detection

Local maxima are detected using scipy.signal.find_peaks.

The minimum prominence is the greater of:

- 1.5% of the 99th percentile of the corrected TIC.
- 0.2% of the maximum corrected TIC.

The minimum peak separation is eight scans.

The screening script retains at most 100,000 peaks
per sample.

These parameters are scan-based rather than
retention-time-based.

## 5. Mass Spectral Extraction

For each detected chromatographic peak:

- Average up to five scans centered on the peak apex.
- Estimate local background from scan windows on
  either side of the peak.
- Subtract the estimated background spectrum.
- Set negative intensities to zero.

Background windows are located approximately 15-25
scans before and 16-25 scans after the peak apex,
subject to data boundaries.

## 6. Reference Library Preparation

MSP records are screened for explicit EI instrument
classification.

Ionization energy metadata are classified as:

- 70 eV
- Unknown energy
- Other reported energy

The EI library is not restricted exclusively to
70 eV records.

## 7. Nominal-Mass Spectral Representation

Positive, finite spectral intensities are accumulated
into rounded nominal mass bins.

The screening mass vector spans m/z 0-1000.

Spectral vectors are normalized using their Euclidean
(L2) norm.

## 8. Spectral Similarity

Reference spectra are stored in a compressed sparse
row matrix.

Cosine similarity is calculated between the normalized
measured spectrum and normalized reference spectra.

The three highest-scoring reference candidates are
retained for each successfully screened peak.

## 9. Quality Control

Siloxane-associated ion fractions are calculated using
diagnostic ions at m/z 73, 147, 207, 281, and 355.

Screening and reporting flags incorporate:

- Possible siloxane library matches.
- Siloxane-associated diagnostic ions.
- Possible plasticizer matches.
- Derivatized reference compound matches.
- Low spectral similarity.

Scores below 0.65 are flagged as low similarity
unless another review classification takes precedence.

These flags are intended to guide interpretation,
not automatically establish contamination or identity.

## 10. Scientific Reporting

Individual sample reports include:

- Total ion chromatograms.
- Baseline estimation and corrected TIC.
- Siloxane-associated ion traces.
- Example background-corrected EI spectra.

Up to two representative peaks are selected using
corrected chromatographic intensity and a minimum
retention-time separation of 0.25 minutes.

The consolidated atlas additionally displays ranked
spectral library candidates.

The Excel workbook retains detailed chromatographic,
spectral, library matching, and quality control data.

## 11. Interpretation

All compound assignments are tentative.

Authentic standards, retention information,
appropriate controls, and additional analytical
evidence may be required for confirmation.
