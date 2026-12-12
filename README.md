# Survey Atlas

Survey Atlas is a native macOS finder-chart viewer. Search by object name or MOCAdb OID to see available survey cutouts side by side. An unmatched name is looked up through SIMBAD at the IDIA mirror in South Africa.

Each survey displays its filters and observation dates when the archive provides them. Independently dated images animate automatically. Click a finder to enlarge it and load the available bands and epochs. The search radius is adjustable from 5″ to 120″. Most surveys use pixels within 10″ of the target to set contrast when possible.

## unWISE colors

The two-epoch W1/W2 blink and its individual band views use a common scale after subtracting the median sky in each plane. The upper limit comes from the 98th percentile of the brighter band at each pixel, weighted toward the center with a Gaussian of width 2.5 native pixels within a six-pixel radius. A pooled zscale estimate can lower that limit by up to 40%, with a floor of four times the estimated sky noise. The weights only select the limits. A shared highlight rolloff keeps the relative band strengths visible even near bright stars. Use catalog photometry for quantitative colors.

Survey Atlas reuses compatible Vetting GIFs after checking their renderer and checksum. When you reopen an older field it regenerates the blink from cached or downloaded FITS cutouts as needed. Static archive mosaics retain the usual survey display settings.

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
