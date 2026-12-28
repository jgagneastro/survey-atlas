# Survey Atlas 1.5 • Public imaging and blinks

**Find** starts the normal archive searches. Previously saved finders appear first. A newly verified blink can replace a still as observations arrive. Open a finder for individual bands and additional sequences under **Blinks**. Use the arrows beside Play to step through dates. Hover over the source line for the archive, site and product identifier of the displayed frame.

The archive box beside Refresh offers **Search extra WFCAM, VISTA and J-PAS / J-PLUS visits**. This also checks legacy WFCAM calibration, transit and open-time tables, and VISTA fields beyond the usual programme footprints. This search can be slower and individual Javalambre exposures can be large. The menu also links to archives for manual work.

## Reading a blink

* The new gallery comparisons favour the longest usable same-filter interval. The inspector samples up to six dates per filter across that interval. Intermediate dates can omit short gaps, poor exposures and detector edges. Existing RGB blinks, the special Rubin comparison and the unWISE display keep their own recipes.
* For a native comparison, each date must be attached to a science image or a single visit stack. The default minimum separation is one day between non-overlapping windows. Matching uses the actual band and instrument where needed. Repeated product IDs, duplicate pixels, undated mosaics and deep stacks cannot supply a second epoch. UKIDSS J1/J2 and K1/K2 layers remain available as context when WSA cannot provide dates.
* The 200 × 200 ICRS tangent plane stays fixed at the reference position with north up and east left. When MOCAdb has a reference epoch and adopted proper motion, affected archive footprints expand along the expected track. The alignment excludes the centre and the predicted target positions. If the motion would leave the field, increase the search radius.
* Each new blink uses shared sky coverage, a common display stretch and one pass of the app’s central contrast adjustment. A field-star count and RMS describe relative alignment. **Archive WCS** indicates use of the supplied astrometry alone. Sparse fields can show residual offsets. Image coverage does not establish a detection. Use these finders for visual vetting only.
* Selecting **Coverage** after a search distinguishes service failures from empty footprints. On a failed refresh the app retains an existing usable blink. Normal metadata lookups are reused for seven days. Failed searches retry after ten minutes or on manual refresh. The worker stores small, reprojected detector planes in the local field cache. No image goes to MOCAdb.

## Sources and limits

| Source | Automatic coverage |
| --- | --- |
| [WFCAM Science Archive](https://about.ifa.hawaii.edu/ukirt/working-with-wfcam-data-and-the-wfcam-science-archive/) | UKIDSS LAS, GCS, GPS, DXS and UDS, UHS DR3 and released WFCAM pointings. Uses detector-specific FITS crops. The generic UKIDSS mosaic is a fallback. |
| [CADC](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/search/) | CPAPIR from Mont-Mégantic and CTIO, WIRCam, WIRwolf, MegaCam, MegaPipe, CFHT-IR, CFH12K, Suprime-Cam, released Gemini imaging. For WIRCam microdither cubes, the first science plane represents the visit. CPAPIR supports HTTP range reads of large uncompressed images. |
| [CDS HiPS](https://aladin.cds.unistra.fr/hips/) | Single-band discovery includes DENIS I, CPAPIR, VIKING, VVV, VHS, VISIONS, UltraVISTA, GALACTICNUCLEUS, HSCLA 2016, Suprime-Cam, HST, JWST, COSMOS-Web, 2MASS 6×, DECaPS, IPHAS, VPHAS+, SkyMapper, KS4, EROS, MATLAS, FDS, AST3-II and SHS. The CPAPIR mosaic alone has no single band or date. |
| [VISTA Science Archive](http://vsa.roe.ac.uk/) and [ESO](https://archive.eso.org/scienceportal/home) | VSA searches VHS DR7, VIKING DR5, VVV DR5, VMC DR5, VIDEO DR5 and UltraVISTA DR4. ESO discovery requests released VIRCAM, OmegaCAM, HAWK-I, FORS2, WFI, ISAAC and SOFI products, including VVVX, VMC, SHARKS, VEILS, VISIONS, GCAV, VINROUGE, KiDS, VST ATLAS and VPHAS+. |
| [SkyMapper DR4](https://skymapper.anu.edu.au/how-to-access/), [IGAPS](https://www.star.ucl.ac.uk/IGAPS/images/) and [CEFCA](https://archive.cefca.es/catalogues/jpas-edr/vo_services.html) | SkyMapper i and z, IPHAS/UVEX r, i and Hα, J-PAS EDR and miniJPAS red mosaics. The expanded search includes selected J-PAS and J-PLUS individual red exposures. |
| [NOIRLab Data Lab](https://datalab.noirlab.edu/docs/manual/UsingAstroDataLab/DataAccessInterfaces/SimpleImageAccessSIA/SimpleImageAccessSIA.html) | DES DR2 single exposures, DECaPS DR2, SMASH DR2, DELVE DR3, calibrated DECam and S-PLUS DR1 Stripe 82. The worker checks science files and consults individual FITS headers when DES dates are absent. |
| [IRSA](https://irsa.ipac.caltech.edu/ibe/sia.html) and [MAST](https://mast.stsci.edu/) | Full, calibration and 6× 2MASS scans, PTF R, additional Euclid frames, HST and JWST public imaging, including JADES products exposed through MAST. Euclid keeps VIS in the inspector when H, J and Y fill the gallery composite. |

### Verification and gaps

Real fields returned two or more usable dates for LAS J, GCS K, GPS K, UHS H, CPAPIR H, SkyMapper i and z, WIRCam Ks, MegaCam, IGAPS r, DECaPS, DES and 2MASS. Other live checks returned DXS and UDS stacks, VHS, 2MASS 6×, Suprime-Cam, J-PAS and S-PLUS. A CPAPIR range cutout matched the reprojected full frame pixel for pixel. No test objects or survey files are bundled.

A search adapter is only a request for public images. Tests encountered timeouts at ESO, MAST and PTF, intermittent SMASH errors and empty DELVE results. Some fields have products without a supported cutout, usable WCS, release metadata or reliable date. Each search has limits on table size, time and number of candidate downloads. The software cannot promise every exposure.

HSCLA 2020, bulk ZFOURGE and NDWFS releases, and facilities requiring interactive access or raw reduction (WHT, GTC, LBT, Calar Alto and SMOKA) have links in the archive menu. These links do not ingest data. Photometry-only products are excluded.
