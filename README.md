# Organoid Growth Tracker (OGT)
[https://doi.org/10.5281/zenodo.25466700](https://doi.org/10.5281/zenodo.25466699)

An ImageJ/Fiji macro for longitudinal tracking, projected area measurement, and pre- and post-treatment growth kinetics analysis of individual organoids from brightfield time-lapse images.

## About this release

Version 0.1.0 is the initial archival release of the original research macro, `ogt.ijm`, developed for longitudinal analysis of pancreatic cancer organoids in an avocado-based treatment study. The macro retains its original internal v2 designation and source code. Later releases may expand its functionality and compatibility with other imaging systems.

This release is intended for research use and reproducibility of the original workflow. It is not a general-purpose, independently validated organoid tracking plugin, and it does not control a microscope or acquire images.

## Features

- Texture-based segmentation of organoids in brightfield images.
- Persistent organoid identifiers across selected time points using centroid distance and area continuity.
- Interactive review of acquisition times and segmentation previews.
- Individual and field-level projected area measurements.
- Normalization of each tracked organoid to its own measurement nearest the treatment time, within a user-specified window.
- Separate pre- and post-treatment log-linear area growth rates and percentage change per 24 hours.
- Heuristic flags for possible merges, splits, uncertain matches, edge objects, and track loss or reconnection.
- CSV tables and an annotated TIFF stack for visual quality control.

## Requirements

- [Fiji](https://fiji.sc/) or ImageJ (the source declares ImageJ 1.53f or later).
- An 8-bit grayscale time-lapse TIFF stack with at least two slices, one 2D image per acquisition, from the same field of view.
- Known spatial calibration for the imaging setup and actual elapsed acquisition times.
- Images compatible with the original burned-in timestamp and scale bar locations. The macro assumes a fixed layout and square pixels.

## Getting started

1. Download `ogt.ijm` from the release corresponding to the analysis you want to reproduce.
2. Open Fiji. Save a copy of your source TIFF stack, and close unrelated images, ROI Manager entries and Results tables. The macro changes image calibration and uses the shared ROI Manager and Results table.
3. Open the copied stack and ensure it is 8-bit grayscale (Image > Type > 8-bit).
4. Open the macro through Plugins > Macros > Run and select the IJM file.
5. In the general settings dialog, enter the treatment time, analysis interval (0 means all acquisitions), interval tolerance, normalization window and physical scale bar length. Use a measured, verified scale bar length in pixels whenever possible. Do not assume that the default scale values apply to your microscope.
6. Verify each elapsed time in hours using the clock-check montage and acquisition records. The original slice-label convention includes a string such as `t72h__used_71.9975h`. Missing or flagged times must be entered manually.
7. Adjust the segmentation and tracking settings and inspect the first, treatment-closest and last frame previews. Continue only when the outlines correspond to the organoids of interest.
8. After analysis, inspect the annotated stack and tracking QC table. Verify individual identities across time before using the exported quantitative results.

The macro saves results alongside the input image in a directory named `<stack_name>_organoid_results`. Back up any existing results before repeating the analysis: this archival version can overwrite files in that directory.

## Outputs

| Output suffix | Contents |
| --- | --- |
| `_summary.csv` | Field-level counts and total and mean projected area at each analyzed acquisition |
| `_per_organoid.csv` | Organoid ID, elapsed time, treatment-relative time, area, centroid, normalized area, and QC flag |
| `_track_rates.csv` | Per-organoid pre- and post-treatment growth rates, fit R², number of observations, reference time and eligibility |
| `_field_growth_rates.csv` | Pre- and post-treatment rates for total field area |
| `_tracking_QC.csv` | Flagged observations and track-loss events |
| `_annotated.tif` | Annotated TIFF stack for visual review of segmentation and tracking |

For plots of treatment-relative area, the per-organoid normalization is 100 × area at time t / the organoid's reference area. The reference is the closest eligible observation to treatment within the configured time window, which is not necessarily the exact treatment time. Growth-rate fits use the natural logarithm of positive projected area against elapsed time in hours. The reported percentage change per 24 hours is 100 × (exp(24 × slope) − 1).

## Limitations and quality control

- This version is tailored to the original imaging setup; timestamp and scale-bar masking positions are fixed in the code. Other image layouts may require a later generalized version.
- Default area thresholds, filter settings, calibration values and tracking displacement limits are not universal. Verify them for each dataset. Analysis parameters are not automatically saved; record them separately.
- Tracking uses heuristic matching. Organoids that contact, merge, split, move substantially, leave the frame or disappear may not retain correct identities. QC flags are warnings, not confirmations.
- A possible merge may assign the same combined area to multiple tracks in the per-organoid table. Such rows are not individual area measurements. Possible merges and splits can be excluded from rate fits and treatment references using the default exclusion option. Other warning types still require review.
- Projected 2D area does not directly measure viable cell count, volume or cell death. A lost track is not proof of organoid death.
- For scientific comparisons, retain the original images, settings, QC decisions and experimental replicate structure. Do not treat multiple organoids from a single experimental well as independent biological replicates.
- No benchmark dataset or independently validated accuracy claim is provided with this archival release.

## Citation

Please cite the exact Zenodo version DOI corresponding to the release used in your analysis. See `CITATION.cff` for citation metadata. The Zenodo DOI will be added when the release is archived.

## Source integrity

`SHA256SUMS.txt` records the SHA-256 digest of the unmodified research macro.

## License

See the approved license accompanying the public release. The repository preparation package does not assign licensing rights; the software owner must confirm the applicable license before public release.
