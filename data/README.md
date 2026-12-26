# Data

All sources were read on 24 December 2026 and need no login. The pixel values of
the cut-outs are unchanged. The tables were extracted from the named sources or
computed here. An empty field means that no value is given.

| File | Content | Source |
|---|---|---|
| `cutouts.fits.gz` | 109 pictures cut out of the scanned plates, 10 arcmin wide around the five asteroids and 3 arcmin wide around numbered asteroids, put together into one file here. Each header holds the plate solution, which turns places on the picture into positions in the sky, the number of stars in it and their scatter | [Digitized Sky Survey](https://archive.stsci.edu/dss/index.html), Space Telescope Science Institute; plate solutions fitted here |
| `plates.csv` | Survey, emulsion, date, time and length of the exposure for the 20 pictures of the five asteroids | headers of the scans; night and start in Pacific Standard Time from the catalogue of 1960, [VizieR VI/25](https://cdsarc.cds.unistra.fr/viz-bin/cat/VI/25) |
| `ephemerides.csv` | Computed places and magnitudes of the asteroids during the exposures, as seen from Palomar | [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) |
| `stars_gaia.csv` | 1150 stars in the pictures of the five asteroids, moved to the date of the plate | Gaia Data Release 3, [VizieR I/355](https://cdsarc.cds.unistra.fr/viz-bin/cat/I/355) |
| `stars_panstarrs.csv` | 3281 stars and galaxies in the same pictures | Pan-STARRS1 Data Release 2, [MAST](https://catalogs.mast.stsci.edu/panstarrs/) |
| `asteroids.csv` | The five asteroids, their spacecraft and their earliest listed observation | [Minor Planet Center](https://data.minorplanetcenter.net/api/get-obs) |
| `asteroids_compared.csv` | The 49 asteroids compared with the plates. `plates` names the plates examined for this paper, `not_searched` further ones older than the earliest listed observation on which the asteroid should stand out about as clearly as on the plates searched, or more so. Of these only SJ03114 and J8660 were looked at, after the search | compiled here |
| `known_asteroids.csv` | The asteroid searched for and the nearest other known asteroid within 5 arcmin, for ten exposures | [SkyBoT](https://ssp.imcce.fr/webservices/skybot/) |
| `blank_fields.csv` | Separate blank places on the plates, and how many of them the rule accepted | counted here on further cut-outs of the same plates |
| `rule_tests.csv` | Tests made while the rule was developed, with rounded numbers of places, and the places around a looped mark on ST416, looked at after the search. The places overlap | counted here |
| `didymos_orbits.csv` | Place of Didymos on 14 January 1983 along its motion, from three orbits | JPL Horizons and R. Makadia et al. (2026), [doi:10.1126/sciadv.aea4259](https://doi.org/10.1126/sciadv.aea4259) |
| `positions.csv` | The measured positions with their errors, and all other results for each plate | written by the functions of `verify.py` |

`plates.csv`: `listed_ut` is the time printed by the archive. For the first
survey (POSS-I) it is the start of the exposure, and the digits after the colon
are hundredths of an hour. For ST416 it is the middle of the exposure in hours
and minutes. The dates of seven plates are one day early, as the catalogue of
1960 shows. In that catalogue the row of plate 1163 carries the number 1162. The
49 asteroids were compared with the plates by the dates of the archive's list,
as given and one day later. For 71 survey plates this date contradicts the epoch
in the same list by more than four days, 45 of them with the date 22 August
1952, and three have no hour. An asteroid on one of these plates may have been
missed. None of the five asteroids is on them at the epochs given. `start_ut`,
`middle_ut` and `end_ut` are the times used here. They are left out for the
plates of other years, which serve for comparison only. For Ghaf the search also
used the blue plate J6122 of 12 July 1980, where the signal at the place of the
image is -0.2. Its picture is not included, because all rights to the scans of
the UK Schmidt plates of 1976 to 1993 are reserved.

`ephemerides.csv`: right ascension and declination (J2000, degrees) at the
start, the middle and the end of the exposure. `error3_ra` and `error3_dec` are
the formal errors of Horizons at three standard deviations, in arcsec, and
`orbit` is the number of the JPL solution. The numbered asteroids (`comparison`)
are those whose paths are clear of catalogued stars.

`stars_gaia.csv` and `stars_panstarrs.csv`: `red_mag` and `blue_mag` approximate
the magnitudes on the red and blue plates. For Gaia they are G_RP + 0.3 and
G_BP + 0.2, for Pan-STARRS the brighter of the point-source and Kron magnitudes
in r and g, with missing values estimated from the other bands. The lists
contain everything brighter than 20.3 in red or 21.3 in blue, and within 10
arcsec of a path also fainter Pan-STARRS sources with at least ten detections.

`known_asteroids.csv`: the service returned an error for the plates O10 and
E1206. Both were exposed within 40 minutes of another plate that is in the file.

`positions.csv`: `result` is `accepted`, `not accepted` (Ghaf) or
`star too close` (Leucus in 1953, a night that had been excluded beforehand).
`error_ra_arcsec` is the error in right ascension times the cosine of the
declination, and `correlation` belongs to the two errors. `along` and `across`
give the distance from the computed place, positive ahead of it and to the right
of the motion. `clock_min` is the offset of the recorded time that follows from
the numbered asteroids on the plate. It is negative if the exposure was earlier.
The positions are not corrected for it. `numbered_asteroids` counts those that
the rule accepts, 7 of the 10 on O1163.

## Details of the measurements

These steps are not all in the paper, but they affect the numbers.

**Search (Section 3).** The search used larger pictures of the same plates, 14
arcmin wide around the five asteroids and in the blank fields and 9 arcmin wide
around the numbered asteroids. The values in the paper come from the smaller
ones in this folder. A running median over 45 arcsec is subtracted from each
picture. The image of a star is a Gaussian with the median width of isolated
Gaia stars of magnitude 14.5 to 17.8 on the plate. The search areas are
ellipses, and on the plates of other years the strongest signal within 1.5
arcsec of the place counts. A star of magnitude m keeps a margin of 5 + 2
(18 - m) + 2.2 (16 - m)^1.5 arcsec, where each term counts only for m below 18
or 16. With an ordinary standard deviation as the scatter, the stars in the
picture would raise it two- to sixfold, and the rule would reject three of the
five nights.

**Trails (Section 4).** When the length and direction of a trail are measured,
its width is free as well. The scatter of the artificial trails, along and
across the motion, is the offset that a share of 0.683 of them does not exceed.
On E425 they dim by 0.55 mag during the exposure. With uniform trails the error
along the motion would be 0.74 instead of 1.20 arcsec.

## Terms and acknowledgements

The files keep the terms of their providers. None of the providers has reviewed
or approved this work.

- **Digitized Sky Survey** (`cutouts.fits.gz` and the figure
  `figures/plates.pdf`, which shows parts of these pictures with lines added).
  Licence [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/):
  for non-commercial use only, and changed versions under the same licence
  ([terms of the archive](https://archive.stsci.edu/publishing/data-use)).
  Copyright of the plates E, O and ST: 1984-2004 Association of Universities for
  Research in Astronomy, Inc. Plates SF: 1993-2003 California Institute of
  Technology. Plates OR: 1993-2004 Anglo-Australian Observatory Board. "The
  Digitized Sky Survey was produced at the Space Telescope Science Institute
  under U.S. Government grant NAG W-2166. The images of these surveys are based
  on photographic data obtained using the Oschin Schmidt Telescope on Palomar
  Mountain and the UK Schmidt Telescope. The plates were processed into the
  present compressed digital form with the permission of these institutions."
  "The National Geographic Society - Palomar Observatory Sky Atlas (POSS-I) was
  made by the California Institute of Technology with grants from the National
  Geographic Society." "The Second Palomar Observatory Sky Survey (POSS-II) was
  made by the California Institute of Technology with funds from the National
  Science Foundation, NASA, the National Geographic Society, the Sloan
  Foundation, the Samuel Oschin Foundation, and the Eastman Kodak Corporation.
  The Oschin Schmidt Telescope is operated by the California Institute of
  Technology and Palomar Observatory." "The UK Schmidt Telescope was operated by
  the Royal Observatory Edinburgh, with funding from the UK Science and
  Engineering Research Council (later the UK Particle Physics and Astronomy
  Research Council), until 1988 June, and thereafter by the Anglo-Australian
  Observatory. The blue plates of the southern Sky Atlas and its Equatorial
  Extension (together known as the SERC-J), the near-IR plates (SERC-I), as well
  as the Equatorial Red (ER), and the Second Epoch [red] Survey (SES) were all
  taken with the UK Schmidt telescope at the AAO."
- **Gaia** (`stars_gaia.csv` and the plate solutions). Credit: ESA/Gaia/DPAC.
  Licence
  [CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/), for
  non-commercial use only. "This work has made use of data from the European
  Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed
  by the Gaia Data Processing and Analysis Consortium (DPAC,
  https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has
  been provided by national institutions, in particular the institutions
  participating in the Gaia Multilateral Agreement."
- **Pan-STARRS.** K. C. Chambers et al. (2016),
  [arXiv:1612.05560](https://arxiv.org/abs/1612.05560). "The Pan-STARRS1 Surveys
  (PS1) and the PS1 public science archive have been made possible through
  contributions by the Institute for Astronomy, the University of Hawaii, the
  Pan-STARRS Project Office, the Max-Planck Society and its participating
  institutes, the Max Planck Institute for Astronomy, Heidelberg and the Max
  Planck Institute for Extraterrestrial Physics, Garching, The Johns Hopkins
  University, Durham University, the University of Edinburgh, the Queen's
  University Belfast, the Harvard-Smithsonian Center for Astrophysics, the Las
  Cumbres Observatory Global Telescope Network Incorporated, the National
  Central University of Taiwan, the Space Telescope Science Institute, the
  National Aeronautics and Space Administration under Grant No. NNX08AR22G
  issued through the Planetary Science Division of the NASA Science Mission
  Directorate, the National Science Foundation Grant No. AST-1238877, the
  University of Maryland, Eotvos Lorand University (ELTE), the Los Alamos
  National Laboratory, and the Gordon and Betty Moore Foundation."
- **VizieR.** "This research has made use of the VizieR catalogue access tool,
  CDS, Strasbourg, France (DOI: 10.26093/cds/vizier). The original description
  of the VizieR service was published in A&AS 143, 23"
- **JPL Horizons.** Public domain. "Giorgini, JD and JPL Solar System Dynamics
  Group, NASA/JPL Horizons On-Line Ephemeris System,
  <https://ssd.jpl.nasa.gov/horizons/>, data retrieved 2026-DEC-24."
- **Minor Planet Center.** "This research has made use of data and/or services
  provided by the International Astronomical Union's Minor Planet Center."
- **SkyBoT.** "This research has made use of LTE SkyBoT VO tool."
