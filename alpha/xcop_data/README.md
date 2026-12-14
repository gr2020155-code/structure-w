# X-COP data (not included)

The 31 FITS files used by `alpha/clusterb_count.py` (D-128) are not redistributed here: the X-COP data release states no license.

Source: X-COP data release, https://dominiqueeckert.wixsite.com/xcop/data
(Ettori et al. 2019, Ghirardini et al. 2019, Eckert et al. 2019, Ghizzardi et al. 2021).
Archive `allfiles.tar.gz` (315 080 566 bytes, sha256 0edf5038…140d94), downloaded 11.12.2026.
Extract the hydrostatic mass, gas fraction and stellar mass profiles of the 12 clusters into `alpha/xcop_data/<cluster>/`, then run
`python -P -E -X utf8 clusterb_count.py xcop_data` from `alpha/`.
