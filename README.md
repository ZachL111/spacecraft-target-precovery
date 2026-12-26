# Palomar precoveries of four spacecraft target asteroids

**Zachary J. Lewis** | Independent researcher

[zachthinksmedia@gmail.com](mailto:zachthinksmedia@gmail.com) | December 2026

[Read the paper](spacecraft-target-precovery.pdf) | [LaTeX source](spacecraft-target-precovery.tex) | [Verifier](verify.py) | [Data](data/README.md)

## Result

Four asteroids that spacecraft have visited or will visit, Didymos (DART, Hera),
Leucus (Lucy), Rockox and Moza (Emirates Mission), are on photographic plates of
Palomar Observatory from 1949 to 1983. These plates are 13 to 44 years older
than the earliest observations that the
[Minor Planet Center](https://www.minorplanetcenter.net/) lists for these
asteroids. Such an earlier image is called a precovery.

| Asteroid | Night (UT) | Plates | Offset (arcsec) | Years earlier |
|---|---|---|---:|---:|
| (13294) Rockox | 28 November 1951 | red, blue | 1.15 | 44.0 |
| (13294) Rockox | 8 September 1954 | red, blue | 0.55 | 41.2 |
| (11351) Leucus | 19 November 1949 | red, blue | 0.46 | 32.7 |
| (59980) Moza | 8 August 1951 | red, blue | 0.39 | 32.1 |
| (65803) Didymos | 14 January 1983 | yellow-green | 0.65 | 13.2 |

The colours are those of the light to which the plates are sensitive. The offset
is the largest distance of an image from the computed place, in arcseconds
(1/3600 of a degree).

The rule by which the search accepted an image was developed with 43 known
asteroids on these plates and accepts all of them. It accepts none of 45,090
separate places clear of stars. Outside these places it accepts a looped mark,
probably a fibre, on the plate of Didymos. Rockox in 1951 only just meets the
rule. Didymos is on a single plate and is the least secure case. For a fifth
target, (88055) Ghaf, an image at the computed place did not meet the rule.

Finding known asteroids on old plates is routine, and these images add little to
the orbits. Other asteroids on three of the four pairs of plates were measured
and published from 1992 to 1994. Neither the lists of the Minor Planet Center
nor the works cited in the paper report the four asteroids on these plates, as
far as they could be read. One of these works matched 189 asteroids on red
plates of the first Palomar survey and names only one, so Rockox, Leucus or Moza
may be among them. The measured positions are in
[data/positions.csv](data/positions.csv).

## Files

| File | Contents |
|---|---|
| [spacecraft-target-precovery.pdf](spacecraft-target-precovery.pdf), [spacecraft-target-precovery.tex](spacecraft-target-precovery.tex) | The paper and its source |
| [verify.py](verify.py), [verification.txt](verification.txt) | Program that recomputes the numbers in the paper, and its recorded output |
| [requirements.txt](requirements.txt) | The packages that the program needs |
| [data/](data/README.md) | Cut-outs of the scanned plates, computed places, star lists, tests of the rule and the measured positions, with sources and terms |
| [figures/](figures) | The figure of the paper |
| [SHA256SUMS](SHA256SUMS) | File hashes for this copy |

## Reading the argument

1. **Section 2.** The asteroids compared, the plates examined and left out,
   their dates and times, and the reference stars for the positions.
2. **Section 3.** The rule for accepting an image, how it was developed, and its
   test on numbered asteroids and blank places.
3. **Section 4.** Signal, length, direction, brightness and position of the nine
   images.
4. **Section 5.** The weak points of Rockox and Didymos, the image at the place
   of Ghaf, a night of Leucus that was left out, and whether stars, other
   asteroids or flaws of the plates could explain the images.
5. **Section 6.** What the images add to the orbits, and what the original
   plates could show.

## Reproduction

Run the following with Python 3.9 or later.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -I -B verify.py
```

The program checks 88 statements of the paper against the files in `data/` and
takes about ten seconds. The expected output is in
[verification.txt](verification.txt). With the option `--figures` the program
also redraws the figure. To rebuild the PDF, use Tectonic or two passes of
pdfLaTeX.

```sh
tectonic spacecraft-target-precovery.tex
```

## Status and disclosure

This is an unrefereed preprint and has not undergone human peer review. The
verifier covers the arithmetic and the stated comparisons. It does not vouch for
the source data. Section 7 of the paper lists what the verifier leaves out. The
original plates were not seen.

Zachary J. Lewis is the sole author. The author credits **Claude Opus 5.6** and
**Claude Fable 5.2** (Anthropic) as AI research assistants. AI tools helped find
the images, write the analysis code and prepare the manuscript.

The [MIT licence](LICENSE) covers the code and the text. The files in `data/`
keep the terms of their providers, given in [data/README.md](data/README.md).
The plate images and the figure made from them are under CC BY-NC-SA 4.0 and the
Gaia star list is under CC BY-NC 3.0 IGO. These may be used for non-commercial
purposes only.
