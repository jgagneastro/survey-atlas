# Survey Atlas

Survey Atlas is a native macOS finder-chart viewer. Search by object name or MOCAdb OID to see available survey cutouts side by side. An unmatched name is looked up through SIMBAD at the IDIA mirror in South Africa.

Each survey displays its filters and observation dates when the archive provides them. Independently dated images animate automatically. Click a finder to enlarge it and load the available bands and epochs. The search radius is adjustable from 5″ to 120″. Most surveys use pixels within 10″ of the target to set contrast when possible.

## Rubin public alerts

A 4″ card alternates between a public Rubin alert template and its science observation, at 850 ms per frame. The date or range is the science visit time in UTC. A template can combine many visits and has no assigned date here. This is a visual comparison only. The crosshair marks the expected position in the science image. A candidate label flags associations that need closer inspection.

The viewer reads validated GIFs and metadata from `~/Documents/Vetting/Finder Charts/Build/Rubin Public/products` when the object ID and position match. It checks timing, field width and checksum and leaves the queue unchanged. No Rubin account is required. The images are public Prompt alerts from Fink. Full DP2 images require separate access.

## unWISE alignment and color

**Gaia DR3** on a blink means the worker measured four local translations, one for each band and epoch. It propagates isolated Gaia DR3 stars from 2016.0 using proper motion, parallax and approximate exposure weights from the NEO11 frame tables. Each fit excludes the central 30″. A cached reference field must be on the same tile, match the release dates and lie within 0.35°. The worker rechecks the target exclusion on reuse. It requires at least ten references, estimated uncertainty below 70 mas per band in the change between epochs, shifts below 0.35 pixel per axis and a leave-one-out displacement check.

The display samples the linear images once at fractional pixel coordinates on a fixed grid with five real pixels of padding. The marker stays tied to the sky grid. The four band views reuse the blink’s translations, grid and stretch. **Archive WCS** indicates that a Gaia tie was unavailable. Reopening the field retries it. Frame weights approximate the true exposure contribution and individual red, faint or blended sources can still show spurious motion. Use these blinks for visual vetting only.

The worker requests public Gaia DR3 and unWISE data by sky position. It stores local calibrations under the selected cache directory and can read compatible Vetting calibrations without modifying them.


The two-epoch W1/W2 blink and its individual band views use a common scale after subtracting the median sky in each plane. The upper limit comes from the 98th percentile of the brighter band at each pixel, weighted toward the center with a Gaussian of width 2.5 native pixels within a six-pixel radius. A pooled zscale estimate can lower that limit by up to 40%, with a floor of four times the estimated sky noise. The weights only select the limits. A shared highlight rolloff keeps the relative band strengths visible even near bright stars. Use catalog photometry for quantitative colors.

Survey Atlas reuses compatible Vetting GIFs after checking their alignment, renderer and checksum. When you reopen an older field it regenerates the blink from cached or downloaded FITS cutouts as needed. Static archive mosaics retain the usual survey display settings.

## Archive visits

The gallery checks individual public exposures and single-filter mosaics. Open a finder to compare bands, play additional dates or step through visits. The archive menu beside Refresh searches more WFCAM, VISTA and Javalambre collections. See [survey coverage and blink selection](SURVEYS.md) for the search limits and tested archives.

## Build on Apple silicon

Use macOS 14 or later, Python 3.12, and the Xcode command-line tools.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements-build.txt
.venv/bin/python build.py
open "dist/Survey Atlas.app"
```

Run the offline tests with `.venv/bin/python -m unittest discover -s tests`.

The build signs the app ad hoc for local use. The app bundles its Python worker and libraries.

## MOCAdb access

Configure `MOCA_USERNAME` and `MOCA_PASSWORD` in your environment using your MOCAdb login. The app can also read exported variables from your zsh login environment when launched from Finder. The database defaults to the public `mocadb` schema. Set `MOCA_DBNAME` and `MOCA_PORT` if your login requires different settings.

Survey Atlas queries MOCAdb in a read-only transaction. It sends sky coordinates to survey archives to request cutouts. The app stores downloaded images and search results locally in this directory.

```text
~/Library/Caches/ca.mocadb.SurveyAtlas/
```
