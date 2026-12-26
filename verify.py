#!/usr/bin/env python3
"""Recompute the numbers in "Palomar precoveries of four spacecraft target asteroids".

python3 verify.py             check the paper against the files in data/
python3 verify.py --figures   also redraw the figure
"""

import argparse
import copy
import csv
import gzip
import sys
import textwrap
from datetime import datetime, timedelta
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.ndimage import map_coordinates, median_filter
from scipy.optimize import least_squares
from scipy.signal import fftconvolve
from scipy.special import erf

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

# The rule of the search, lengths in arcsec
REACH = (3.5, 2.0)  # search area around the computed place, along and across the motion
PAIR, SINGLE = (5.0, 4.0), (6.0,)  # least signal on the red and the blue plate, and on a single plate
AGREE = (3.0, 1.5)  # largest difference between the displacements on the two plates
LONG = 10.0  # from this length on, and on single plates, the shape of the trail is tested
BRIGHTNESS = 1.0  # largest difference between measured and computed brightness, in magnitudes
FAINTEST = {"red": 20.3, "blue": 21.3}  # magnitudes of the faintest stars that can disturb

results = []


def check(label, passed):
    results.append(bool(passed))
    text = f"[{'PASS' if passed else 'FAIL'}] {label}"
    print(textwrap.fill(text, 110, initial_indent="  ", subsequent_indent=" " * 9, break_on_hyphens=False))


def compare(label, printed, values):
    """Round the values like the numbers printed in the paper, put them into the label and compare them."""
    printed, rounded = printed.split(), []
    for text, value in zip(printed, values):
        digits, comma = len(text.partition(".")[2]), "," if "," in text else ""
        rounded.append(f"{round(float(value), digits) + 0.0:{comma}.{digits}f}")
    check(label.format(*rounded), rounded == printed and len(values) == len(printed) == label.count("{}"))


def rows(name):
    with open(DATA / name, newline="") as f:
        return list(csv.DictReader(f))


def apart(a, b):
    """Distance in arcsec between two places on the sky, right ascension and declination in degrees."""
    (ra, dec), (ra2, dec2) = np.radians(a), np.radians(b)
    half = np.sin((dec - dec2) / 2) ** 2 + np.cos(dec) * np.cos(dec2) * np.sin((ra - ra2) / 2) ** 2
    return 3600 * np.degrees(2 * np.arcsin(np.sqrt(half)))


def spread(values):
    """Standard deviation estimated from the median absolute deviation."""
    return 1.4826 * np.median(np.abs(values - np.median(values)))


# ------------------------------------------------------------------ pictures and trails


def trail(x, y, middle, v, width):
    """Light of a star image that moved by v during the exposure, total light 1."""
    length = np.hypot(*v)
    c, s = v / length
    along, across = (x - middle[0]) * c + (y - middle[1]) * s, (y - middle[1]) * c - (x - middle[0]) * s
    ends = erf((along + length / 2) / width / np.sqrt(2)) - erf((along - length / 2) / width / np.sqrt(2))
    return ends / (2 * length) * np.exp(-(across**2) / (2 * width**2)) / (width * np.sqrt(2 * np.pi))


def distance(x, y, start, v):
    """Distance of points from the straight path that begins at start and leads along v."""
    dx, dy = x - start[0], y - start[1]
    t = np.clip((dx * v[0] + dy * v[1]) / (v[0] ** 2 + v[1] ** 2), 0, 1)
    return np.hypot(dx - t * v[0], dy - t * v[1])


class Picture:
    """A cut-out of a scanned plate. Places are arrays (x, y) in pixels, x to the west, y to the north."""

    def __init__(self, pixels, header):
        number = lambda *keys: np.array([float(header[k]) for k in keys])
        self.raw, self.header = pixels.astype(float), header
        self.origin, self.centre = number("CRPIX1", "CRPIX2") - 1, np.radians(number("CRVAL1", "CRVAL2"))
        self.matrix = 3600 * number("CD1_1", "CD1_2", "CD2_1", "CD2_2").reshape(2, 2)  # arcsec east and north
        self.scale = np.sqrt(abs(np.linalg.det(self.matrix)))
        self.solution_stars, self.solution_rms = number("NSTARS", "STARRMS")
        self.flatten()

    def flatten(self, light=0):
        """Add artificial light, then subtract the background, a running median of 45 arcsec."""
        image, step = self.raw + light, max(1, round(3 / self.scale))
        coarse = median_filter(image[::step, ::step], size=round(45 / self.scale / step) | 1, mode="nearest")
        self.image = image - map_coordinates(coarse, np.indices(image.shape) / step, order=1, mode="nearest")
        self.grain = spread(self.image)

    def pixel(self, sky):
        """Place of a right ascension and declination in degrees, projected on the plane touching the sky."""
        (ra, dec), (ra0, dec0) = np.radians(sky), self.centre
        depth = np.sin(dec) * np.sin(dec0) + np.cos(dec) * np.cos(dec0) * np.cos(ra - ra0)
        north = np.sin(dec) * np.cos(dec0) - np.cos(dec) * np.sin(dec0) * np.cos(ra - ra0)
        plane = 3600 * np.degrees([np.cos(dec) * np.sin(ra - ra0) / depth, north / depth])
        return (np.dot(np.linalg.inv(self.matrix), plane).T + self.origin).T

    def sky(self, place):
        """Right ascension and declination in degrees of a place, the inverse of pixel."""
        (east, north), (ra0, dec0) = np.radians(np.dot(self.matrix, place - self.origin) / 3600), self.centre
        depth = np.cos(dec0) - north * np.sin(dec0)
        dec = np.arctan2(np.sin(dec0) + north * np.cos(dec0), np.hypot(depth, east))
        return np.degrees([ra0 + np.arctan2(east, depth), dec])

    def position_angle(self, v):
        """Direction of a displacement in degrees from north through east."""
        return np.degrees(np.arctan2(*np.dot(self.matrix, v))) % 360

    def patch(self, place, half):
        """Square part of the picture around a place, and the coordinates of its pixels."""
        i, j = np.round(place).astype(int)
        y, x = np.mgrid[j - half : j + half + 1, i - half : i + half + 1]
        return self.image[y, x], x, y

    def half(self, v):
        """Half the side of a square that holds the trail v."""
        return int(np.ceil(np.hypot(*v) / 2 + 4 * self.width)) + 1

    def filtered(self, v):
        """The picture filtered with the trail v, in units of its own scatter, and a weight: the square of
        this signal times the weight is the gain of a least-squares fit, by which shapes are compared."""
        half = self.half(v)
        y, x = np.mgrid[-half : half + 1, -half : half + 1]
        shape = trail(x, y, (0, 0), v, self.width)
        shape /= shape.sum()
        inner = (slice(half + 2, -half - 2),) * 2
        light = fftconvolve(self.image, shape[::-1, ::-1], mode="same")[inner]
        signal = np.full(self.image.shape, -99.0)
        signal[inner] = (light - np.median(light)) / spread(light)
        return signal, spread(light) ** 2 / (shape**2).sum()

    def star_fits(self, stars):
        """Gaussian fits to isolated Gaia stars: offsets from the catalogue in arcsec, widths, magnitudes."""
        (x, y), magnitude = self.pixel((stars["ra_deg"], stars["dec_deg"])), stars["red_mag"]
        half, found = max(3, round(6 / self.scale)), []
        edge = np.min([x, y, self.image.shape[1] - 1 - x, self.image.shape[0] - 1 - y], axis=0)
        for k in np.where((magnitude > 13) & (magnitude < 18.3) & (edge >= half + 1))[0]:
            away = np.hypot(x - x[k], y - y[k]) * self.scale
            part, u, v = self.patch((x[k], y[k]), half)
            crowded = np.any((away > 1) & (away < 9) & (magnitude < magnitude[k] + 2.5))
            if crowded or part.max() < 4 * self.grain:
                continue
            star = lambda p: p[3] * np.exp(-((u - p[0]) ** 2 + (v - p[1]) ** 2) / (2 * p[2] ** 2)) + p[4]
            top = np.unravel_index(part.argmax(), part.shape)
            start = [u[top], v[top], 2 / self.scale + 0.6, part.max(), 0]
            p = least_squares(lambda p: (star(p) - part).ravel(), start).x
            offset = np.array([p[0] - x[k], p[1] - y[k]]) * self.scale
            if np.hypot(*offset) < 1 and 0.4 < abs(p[2]) < half:
                found.append((*offset, abs(p[2]), magnitude[k]))
        return np.array(found)


# ------------------------------------------------------------------ the search


class Image:
    """An asteroid on a plate: its computed path, and the picture filtered with the trail it should leave."""

    def __init__(self, picture, row, plate):
        self.picture, self.row, self.plate, self.v_computed = picture, row, plate, float(row["v_magnitude"])
        place = lambda k: picture.pixel((float(row[f"ra_{k}"]), float(row[f"dec_{k}"])))
        self.start, self.middle, self.v = place("start"), place("middle"), place("end") - place("start")
        self.length = np.hypot(*self.v) * picture.scale  # arcsec
        self.ahead = self.v / np.hypot(*self.v)
        self.right = np.array([self.ahead[1], -self.ahead[0]])  # right of the motion, north up and east left
        self.direction = picture.position_angle(self.v)
        self.signal, self.weight = picture.filtered(self.v)

    def place(self, along, across):
        """Place at this distance in arcsec from the middle of the computed path."""
        return self.middle + (along * self.ahead + across * self.right) / self.picture.scale

    def strongest(self, signal, centre, reach, step=0.25):
        """Strongest signal in an ellipse around a place, and its displacement along and across the motion."""
        along, across = np.meshgrid(*(np.arange(-r, r + step / 2, step) for r in reach))
        inside = (along / reach[0]) ** 2 + (across / reach[1]) ** 2 <= 1.0001
        along, across = along[inside], across[inside]
        shifts = along * self.ahead[:, None] + across * self.right[:, None]
        x, y = centre[:, None] + shifts / self.picture.scale
        values = map_coordinates(signal, [y, x], order=1, cval=-99)
        best = values.argmax()
        return values[best], along[best], across[best]

    def strongest_exact(self, step=0.1):
        """The same search with the signal computed at each trial place itself. Returns the displacement
        along and across the motion, and the length along it on which the signal keeps 0.99 of its peak."""
        part, x, y = self.picture.patch(
            self.middle, self.picture.half(self.v) + round(4 / self.picture.scale) + 1
        )
        steps, found = [np.arange(-r, r + step / 2, step) for r in REACH], []
        for along, across in ((a, c) for a in steps[0] for c in steps[1]):
            if (along / REACH[0]) ** 2 + (across / REACH[1]) ** 2 <= 1.0001:
                shape = trail(x, y, self.place(along, across), self.v, self.picture.width)
                found.append(((part * shape).sum() / shape.sum(), along, across))
        high = [along for light, along, _ in found if light > 0.99 * max(found)[0]]
        return *max(found)[1:], max(high) - min(high)

    def star_distances(self, shift=0, stars=None):
        """Distances of catalogued stars from the path in arcsec, by default of those that can disturb."""
        stars = self.stars if stars is None else stars
        places = self.picture.pixel((stars["ra_deg"], stars["dec_deg"]))
        return distance(*places, self.start + shift, self.v) * self.picture.scale

    def clear(self, shift=0):
        """True if every catalogued star keeps a distance that grows with its brightness."""
        m = self.stars["blue_mag" if self.plate["colour"] == "blue" else "red_mag"]
        margin = 5 + 2 * np.clip(18 - m, 0, None) + 2.2 * np.clip(16 - m, 0, None) ** 1.5
        return np.all(self.star_distances(shift) > margin)


class Night:
    """The images of an asteroid on the red and the blue plate of a night, or on a single plate."""

    def __init__(self, images):
        self.images, self.others = images, [[] for _ in images]
        first, v = images[0].picture, images[0].v
        self.rivals = [(*first.filtered(v / 1000), (max(1, images[0].length / 2 + 2), 2))]  # a point
        for a in np.radians([45, 90, 135]):
            turned = np.dot([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]], v)
            self.rivals.append((*first.filtered(turned), (1.5, 1.5)))

    def judge(self, shifts=None):
        """Apply the rule of Section 3, without stars and brightness, at the computed or at shifted places."""
        shifts = shifts or [np.zeros(2)] * len(self.images)
        found = [i.strongest(i.signal, i.middle + s, REACH) for i, s in zip(self.images, shifts)]
        places = [i.place(*f[1:]) + s for i, f, s in zip(self.images, found, shifts)]
        failed, first = [], self.images[0]
        if any(f[0] < least for f, least in zip(found, PAIR if len(found) == 2 else SINGLE)):
            failed.append("signal")
        if len(found) == 2 and np.any(np.abs(np.subtract(found[0], found[1]))[1:] > AGREE):
            failed.append("agreement")
        gains = [max(first.strongest(m, places[0], r, 0.5)[0], 0.1) ** 2 * w for m, w, r in self.rivals]
        shape = max(found[0][0], 0) ** 2 * first.weight / max(gains)
        if (len(found) == 1 or first.length >= LONG) and shape < 1:
            failed.append("shape")
        other = []
        for f, image, place, later in zip(found, self.images, places, self.others):
            sky = image.picture.sky(place)
            other.append([o.strongest(o.signal, o.picture.pixel(sky), (1.5, 1.5))[0] for o in later])
            if any(s >= min(5, f[0] / 2) for s in other[-1]):
                failed.append("other years")
        return SimpleNamespace(
            found=found, places=places, gains=gains, shape=shape, other=other, failed=failed
        )


def blank_places(night):
    """Apply the rule at places of the target's own pictures that share no part of the image."""
    first, width = night.images[0], max(i.picture.width * i.picture.scale for i in night.images)
    a, along, across = np.radians(first.direction), first.length + 7 + 5 * width, 4 + 5 * width
    ahead, right = np.array([np.sin(a), np.cos(a)]), np.array([-np.cos(a), np.sin(a)])  # east and north
    places, passes = 0, 0
    for i, j in np.ndindex(81, 81):
        shift = (i - 40) * along * ahead + (j - 40) * across * right
        if np.abs(shift).max() < 265 and np.hypot(*shift) > 60:
            shifts = [np.linalg.solve(image.picture.matrix, shift) for image in night.images]
            if all(image.clear(s) for image, s in zip(night.images, shifts)):
                places, passes = places + 1, passes + (not night.judge(shifts).failed)
    return places, passes


# ------------------------------------------------------------------ the measurement


def fit(image, place, free=False):
    """Least-squares fit of a trail near a place, with the computed length and direction or with free ones."""
    picture = image.picture
    longer = image.v + (16 / picture.scale * image.ahead if free else 0)
    part, x, y = picture.patch(place, picture.half(longer))
    near = distance(x, y, place - longer / 2, longer) < 4 * picture.width
    part, x, y = part[near], x[near], y[near]
    first = trail(x, y, place, image.v, picture.width)
    unit = (part * first).sum() / (first**2).sum()
    shape = lambda p: (p[4:6], p[6]) if free else (image.v, picture.width)
    model = lambda p: p[2] * unit * trail(x, y, p[:2], *shape(p)) + p[3] * picture.grain
    start = [*place, 1, 0, *image.v, picture.width][: 7 if free else 4]
    p = least_squares(lambda p: (model(p) - part) / picture.grain, start, max_nfev=200).x
    offset, (v, width) = (p[:2] - image.middle) * picture.scale, shape(p)
    turn = (picture.position_angle(v) - image.direction + 180) % 360 - 180
    return SimpleNamespace(
        place=p[:2],
        light=p[2] * unit,
        along=np.dot(offset, image.ahead),
        across=np.dot(offset, image.right),
        length=np.hypot(*v) * picture.scale,
        turn=turn,
        width=width / picture.width,
    )


def halves(image, place):
    """Light of the second half of a trail divided by that of the first."""
    part, x, y = image.picture.patch(place, image.picture.half(image.v))
    near = distance(x, y, place - image.v / 2, image.v) < 3 * image.picture.width
    parts = [trail(x, y, place + s * image.v / 4, image.v / 2, image.picture.width)[near] for s in (-1, 1)]
    columns = np.array([*parts, np.ones(near.sum())]).T
    first, second, _ = np.linalg.lstsq(columns, part[near], rcond=None)[0]
    return second / first


def measure(image, place):
    image.fit, image.free = fit(image, place), fit(image, place, free=True)
    image.halves = halves(image, image.fit.place)
    return image


def artificial(image, swing=0.0):
    """Plant trails with the light of the image at blank places of the plate and measure them in the same way.

    With a swing in magnitudes they dim during the exposure like a rotating body from maximum to minimum.
    The places are shifted at random; with six other seeds 5 to 8 of 42 (Rockox) and 1 to 7 of 45 (Didymos)
    are as uneven, against 6 and 3 with this one."""
    picture, random = copy.copy(image.picture), np.random.default_rng(1951)
    grid = np.arange(-235, 236, 67.0) / picture.scale
    blank = [np.array([x, y]) for y in grid for x in grid if np.hypot(x, y) * picture.scale > 60]
    shifts = [s + random.uniform(-0.5, 0.5, 2) for s in blank if image.clear(s)]
    parts, total = 50 if swing else 1, np.zeros_like(picture.image)
    weights = 10 ** (0.2 * swing * np.cos(np.pi * (np.arange(parts) + 0.5) / parts))
    for s in shifts:
        _, x, y = picture.patch(image.middle + s, picture.half(image.v) + 3)
        for n, w in enumerate(weights / weights.sum()):
            middle = image.middle + s + image.v * ((n + 0.5) / parts - 0.5)
            total[y, x] += image.fit.light * w * trail(x, y, middle, image.v / parts, picture.width)
    picture.flatten(total)
    signal, planted = picture.filtered(image.v)[0], []
    for s in shifts:
        moved = copy.copy(image)
        moved.picture, moved.middle = picture, image.middle + s
        planted.append(measure(moved, moved.place(*moved.strongest(signal, moved.middle, REACH)[1:])))
    return planted


def calibrate(image, known, planted):
    """Errors of the measured place, clock and brightness from numbered asteroids and artificial trails."""
    image.sky, image.known, image.planted = image.picture.sky(image.fit.place), known, planted
    image.nearest_star = image.star_distances().min()
    minutes = float(image.plate["exposure_min"])
    rate = np.array([i.length for i in known]) / minutes  # arcsec per minute
    along, across = np.array([(i.fit.along, i.fit.across) for i in known]).T
    image.clock = (along * rate).sum() / (rate**2).sum()
    scatter = np.sqrt(np.sum((along - image.clock * rate) ** 2) / (len(known) - 1))
    image.clock_error = scatter / np.sqrt((rate**2).sum())
    noise = np.percentile(np.abs([(p.fit.along, p.fit.across) for p in planted]), 68.3, axis=0)
    drift, wide = image.length / minutes * image.clock, np.sqrt(np.mean(across**2))
    image.error = np.array([np.sqrt(drift**2 + scatter**2 + noise[0] ** 2), np.hypot(wide, noise[1])])
    image.length_error = spread([p.free.length for p in planted])
    image.turn_error = spread([p.free.turn for p in planted])
    light = -2.5 * np.log10([image.fit.light, *(i.fit.light for i in known)])
    computed = np.array([i.v_computed for i in known])
    image.v_magnitude, *own = np.polyval(np.polyfit(light[1:], computed, 1), light)
    image.v_misses = own - computed
    image.v_error = np.sqrt(np.sum(image.v_misses**2) / max(len(known) - 2, 1))


def read_pictures():
    """All cut-outs in the FITS file: header lines of 80 characters, then pixels, each in blocks of 2880."""
    data, place, pictures = gzip.decompress((DATA / "cutouts.fits.gz").read_bytes()), 0, {}
    while place < len(data):
        header = {}
        while "END" not in header:
            line, place = data[place : place + 80].decode("ascii"), place + 80
            header[line[:8].strip()] = line[10:].split(" /")[0].strip("' ")
        place += -place % 2880
        if header["NAXIS"] == "2":
            shape = int(header["NAXIS2"]), int(header["NAXIS1"])
            pixels = np.frombuffer(data, ">i2", shape[0] * shape[1], place).reshape(shape)
            pictures[header["EXTNAME"]] = Picture(pixels, header)
            place += pixels.nbytes + -pixels.nbytes % 2880
    return pictures


def load():
    """Read data/ and measure everything. Returns, for every field, the target with all its images."""
    pictures = read_pictures()
    read = lambda name: np.genfromtxt(DATA / name, delimiter=",", names=True, dtype=None, encoding="utf-8")
    gaia, deeper = read("stars_gaia.csv"), read("stars_panstarrs.csv")
    targets, orbits = {}, rows("ephemerides.csv")
    for field in dict.fromkeys(p["field"] for p in rows("plates.csv")):
        plates = [p for p in rows("plates.csv") if p["field"] == field]
        night, later = [p for p in plates if p["start_ut"]], [p for p in plates if not p["start_ut"]]
        orbit = [r for p in night for r in orbits if r["plate"] == p["plate"]]
        target = next(r["name"] for r in orbit if r["role"] == "target")
        cut = {p["plate"]: pictures[f"{p['plate']}-{target.upper()}"] for p in plates}
        for plate, picture in cut.items():
            picture.stars = picture.star_fits(gaia[gaia["field"] == field])
            middling = (picture.stars[:, 3] > 14.5) & (picture.stars[:, 3] < 17.8)
            picture.width = np.median(picture.stars[middling, 2])
            for r in orbit:
                if r["plate"] == plate:
                    pictures[r["cutout"]].width = picture.width
        plate = {p["plate"]: p for p in plates}
        images = {}
        for r in orbit:
            images.setdefault(r["name"], []).append(Image(pictures[r["cutout"]], r, plate[r["plate"]]))
        body = targets[field] = Night(images.pop(target))
        body.others = [[Image(cut[p["plate"]], i.row, p) for p in later] for i in body.images]
        body.known = [Night(same) for same in images.values()]
        for b in (body, *body.known):
            b.verdict = b.judge()
            for k, image in enumerate(b.images):
                image.found, image.other = b.verdict.found[k], b.verdict.other[k]
                measure(image, b.verdict.places[k])
        for k, image in enumerate(body.images):
            colour = "blue" if image.plate["colour"] == "blue" else "red"
            stars = np.concatenate([table[table["field"] == field] for table in (gaia, deeper)])
            image.stars = stars[stars[colour + "_mag"] < FAINTEST[colour]]
            image.fainter = stars[stars[colour + "_mag"] >= FAINTEST[colour]]
            dimming = 0.55 if image.plate["plate"] == "E425" else 0  # Rockox in 1951, see Section 5
            known = [b.images[k] for b in body.known if not b.verdict.failed]
            calibrate(image, known, artificial(image, dimming))
    return targets


# ------------------------------------------------------------------ the tables of the paper

TITLES = {
    "rockox-1951": "Rockox 1951",
    "rockox-1954": "Rockox 1954",
    "leucus-1949": "Leucus 1949",
    "moza-1951": "Moza 1951",
    "didymos-1983": "Didymos 1983",
}
NINE = ("E425", "O425", "E1206", "O1206", "E9", "O10", "E314", "O314", "ST416")

# Column, printed numbers for the nine plates, value for one image. Length and direction were measured on the
# seven trails longer than 5 arcsec.
TABLE_1 = [
    ("signal", "14.7 24.3 14.0 38.5 19.0 27.9 13.8 18.4 20.0", lambda i: i.found[0]),
    ("other years", "-0.1 0.4 1.2 1.7 1.0 0.9 1.5 0.7 1.3", lambda i: max(i.other)),
    ("star (arcsec)", "15.1 30.0 12.1 13.1 10.6 14.4 24.4 19.5 25.6", lambda i: i.nearest_star),
    ("length, orbit (arcsec)", "30.7 6.1 27.2 7.1 7.0 1.9 10.7 2.1 25.3", lambda i: i.length),
    ("length, image", "30.5 5.8 29.2 7.4 6.9 11.7 22.7", lambda i: i.free.length),
    ("error of the length", "1.7 0.5 1.5 0.3 0.5 0.9 0.7", lambda i: i.length_error),
    ("direction, orbit (deg)", "263 263 249 249 200 200 185 185 290", lambda i: i.direction),
    ("direction, image", "264 267 248 253 179 188 289", lambda i: i.direction + i.free.turn),
    ("error of the direction", "1 4 2 3 3 6 1", lambda i: i.turn_error),
    ("V, orbit", "17.7 17.7 17.9 17.9 18.0 18.0 18.3 18.3 17.4", lambda i: i.v_computed),
    ("V, image", "17.4 17.3 18.2 17.6 17.6 17.6 18.5 18.2 17.4", lambda i: i.v_magnitude),
]
TABLE_2 = [
    ("along (arcsec)", "-1.15 -0.12 0.55 -0.33 -0.40 -0.38 -0.39 0.03 -0.63", lambda i: i.fit.along),
    ("error along", "1.20 0.25 0.77 0.31 0.42 0.22 0.62 0.45 0.63", lambda i: i.error[0]),
    ("across (arcsec)", "0.01 -0.16 0.01 -0.07 0.23 0.14 -0.02 -0.19 -0.15", lambda i: i.fit.across),
    ("error across", "0.24 0.14 0.30 0.10 0.28 0.17 0.30 0.24 0.11", lambda i: i.error[1]),
]
# The other columns of Table 2: exposure, middle of the exposure (UT), right ascension, declination
ROWS = {
    "(13294) Rockox, 28 November 1951, 44.0 years": {
        "E425": "50 min, 05:35:00, 02 54 34.97, +17 29 25.9",
        "O425": "10 min, 04:58:00, 02 54 36.48, +17 29 28.7",
    },
    "(13294) Rockox, 8 September 1954, 41.2 years": {
        "E1206": "50 min, 09:19:00, 00 46 08.35, -02 45 56.9",
        "O1206": "13 min, 09:55:30, 00 46 07.17, -02 46 03.8",
    },
    "(11351) Leucus, 19 November 1949, 32.7 years": {
        "E9": "45 min, 03:47:30, 00 04 04.31, +12 45 58.1",
        "O10": "12 min, 03:10:00, 00 04 04.44, +12 46 03.6",
    },
    "(59980) Moza, 8 August 1951, 32.1 years": {
        "E314": "50 min, 10:19:00, 00 33 58.98, -04 08 19.6",
        "O314": "10 min, 09:44:00, 00 33 59.01, -04 08 12.6",
    },
    "(65803) Didymos, 14 January 1983, 13.2 years": {
        "ST416": "20 min, 09:22:00, 08 48 27.61, +26 30 01.4",
    },
}


def columns(on, table, name):
    """Compare the columns of a table with the printed numbers."""
    for label, printed, value in table:
        values = [value(on[p]) for p in NINE if len(printed.split()) == 9 or on[p].length > 5]
        compare(f"{name}, {label}:" + len(values) * " {}", printed, values)


def sexagesimal(ra, dec, digits=(3, 2)):
    """45.5 and -4.25 degrees as 03 02 00.000 (hours, minutes, seconds) and -04 15 00.00 (degrees)."""
    texts = []
    for value, n in zip((ra / 15, abs(dec)), digits):
        whole, part = divmod(round(float(value) * 3600 * 10**n), 10**n)
        texts.append(f"{whole // 3600:02d} {whole // 60 % 60:02d} {whole % 60:02d}.{part:0{n}d}")
    return texts[0], f"{dec:+}"[0] + texts[1]


def position(body, image):
    """One row of data/positions.csv: the measured middle of a trail and its offset from the computed one."""
    a, row, plate = np.radians(image.direction), image.row, image.plate
    turn = np.array([[np.sin(a), -np.cos(a)], [np.cos(a), np.sin(a)]])  # along and across to east and north
    covariance = np.dot(turn * image.error**2, turn.T)
    error = np.sqrt(np.diag(covariance))
    first = next(r["earliest_listed_ut"] for r in rows("asteroids.csv") if r["name"] == row["name"])
    earlier = datetime.fromisoformat(first) - datetime.fromisoformat(plate["middle_ut"])
    ra, dec = sexagesimal(*image.sky)
    clear = all(i.clear() for i in body.images)
    table = {
        "number": row["number"],
        "name": row["name"],
        "result": "star too close" if not clear else "not accepted" if body.verdict.failed else "accepted",
        "plate": plate["plate"],
        "colour": plate["colour"],
        "middle_ut": plate["middle_ut"],
        "exposure_min": plate["exposure_min"],
        "ra_j2000": ra,
        "dec_j2000": dec,
        "ra_deg": f"{image.sky[0]:.6f}",
        "dec_deg": f"{image.sky[1]:.6f}",
        "error_ra_arcsec": f"{error[0]:.2f}",
        "error_dec_arcsec": f"{error[1]:.2f}",
        "correlation": f"{covariance[0, 1] / error.prod():.2f}",
        "computed_ra_deg": f"{float(row['ra_middle']):.6f}",
        "computed_dec_deg": f"{float(row['dec_middle']):.6f}",
        "along_arcsec": f"{image.fit.along:.2f}",
        "error_along_arcsec": f"{image.error[0]:.2f}",
        "across_arcsec": f"{image.fit.across:.2f}",
        "error_across_arcsec": f"{image.error[1]:.2f}",
        "computed_length_arcsec": f"{image.length:.1f}",
        "length_arcsec": f"{image.free.length:.1f}",
        "error_length_arcsec": f"{image.length_error:.1f}",
        "computed_direction_deg": f"{image.direction:.1f}",
        "direction_deg": f"{(image.direction + image.free.turn) % 360:.1f}",
        "error_direction_deg": f"{image.turn_error:.1f}",
        "computed_v": f"{image.v_computed:.2f}",
        "v": f"{image.v_magnitude:.2f}",
        "error_v": f"{image.v_error:.2f}",
        "signal": f"{image.found[0]:.1f}",
        "gaia_stars": f"{image.picture.solution_stars:.0f}",
        "rms_stars_arcsec": f"{image.picture.solution_rms:.2f}",
        "numbered_asteroids": len(image.known),
        "clock_min": f"{image.clock:.2f}",
        "error_clock_min": f"{image.clock_error:.2f}",
        "earliest_listed_ut": first,
        "years_earlier": f"{earlier.days / 365.25:.1f}",
    }
    blank = []
    if image.length < 5:  # hardly longer than the image of a star
        blank += ["length_arcsec", "error_length_arcsec", "direction_deg", "error_direction_deg"]
    if len(image.known) < 3:  # too few numbered asteroids for a scale of brightness
        blank += ["v", "error_v"]
    return {**table, **dict.fromkeys(blank, "")}


# ------------------------------------------------------------------ the sections of the paper


def asteroids_and_plates(targets, on):
    print("Section 2. Asteroids and plates")
    time, nine, compared = datetime.fromisoformat, [on[p] for p in NINE], rows("asteroids_compared.csv")
    left = [r["not_searched"].split() for r in compared if r["not_searched"]]
    label = (
        "recorded: {} asteroids compared, {} searched for on older plates, {} on {} more that were not"
        " searched"
    )
    numbers = [len(compared), sum(bool(r["plates"]) for r in compared), len(left), sum(map(len, left))]
    compare(label, "49 5 4 11", numbers)
    late, same = {}, True  # seconds by which the list of the archive is later than the catalogue of 1960
    for name, image in on.items():
        plate, image.late = image.plate, 0
        if plate["start_pst"]:
            evening = time(f"{plate['night_pst'][:10]} {plate['start_pst']}")
            start = evening + timedelta(days=int(evening.hour < 12), hours=8)
            day, hour = plate["listed_ut"].split("T")  # the archive writes hours and hundredths of an hour
            late[name] = (time(day) + timedelta(hours=float(hour.replace(":", "."))) - start).total_seconds()
            image.late = ((late[name] + 43200) % 86400 - 43200) / 60  # minutes, without a wrong day
            same = same and start == time(plate["start_ut"])
    label = f"start of {len(late)} exposures: Pacific Standard Time of the catalogue of 1960 plus 8 h"
    check(label, same and len(late) == 11)
    early = [name for name, s in late.items() if s < -43200]
    label = f"list of the archive: one day early for {', '.join(early)}"
    check(label, early == [*NINE[:4], *NINE[6:8], "O1163"])
    worst = 60 * max(abs(image.late) for image in on.values())
    compare("list of the archive: starting times otherwise within {} s", "12", [worst])
    known = [len(i.known) for i in nine]
    label = "{} to {} numbered asteroids on each of the nine plates on the adopted night"
    compare(label, "7 11", [min(known), max(known)])
    day = [i.length / float(i.plate["exposure_min"]) * 24 for i in nine]
    compare("motion of the targets in one day: {} to {} arcmin", "4 30", [min(day), max(day)])
    clock, i = max(abs(i.clock) for i in nine if i is not on["E314"]), on["E314"]
    label = "clock offsets from the numbered asteroids: at most {} min, on E314 {} +- {} min"
    compare(label, "0.55 -1.8 0.8", [clock, i.clock, i.clock_error])
    wide = lambda images: max(len(i.picture.raw) * i.picture.scale / 60 for i in images)
    known = [i for body in targets.values() for b in body.known for i in b.images]
    scales = sorted({round(i.picture.scale, 1) for i in [*on.values(), *known]})
    label = "cut-outs of {} arcmin (targets) and {} arcmin (numbered asteroids), pixels of {} or {} arcsec"
    compare(label, "10 3 1.0 1.7", [wide(on.values()), wide(known), *scales])
    stars, rms = ([getattr(i.picture, k) for i in nine] for k in ("solution_stars", "solution_rms"))
    label = "recorded plate solutions: {} to {} Gaia stars, scatter {} to {} arcsec"
    compare(label, "30 71 0.08 0.17", [min(stars), max(stars), min(rms), max(rms)])
    shift = max(np.hypot(*i.picture.stars[:, :2].mean(0)) for i in nine)
    compare("stars measured again in the cut-outs: mean offsets of at most {} arcsec", "0.08", [shift])


def search(targets, on):
    print("\nSection 3. Search")
    test = {r["test"]: (int(r["places"] or 0), int(r["passes"] or 0)) for r in rows("rule_tests.csv")}
    label = "recorded: limits on signal and agreement alone, {} of about {} places pass; trial run, {} pass"
    compare(label, "0 90,000 2", [test["limits"][1], test["limits"][0], test["trial"][1]])
    number, passed = test["shape"]
    label = "recorded: test of the shape rejects {} of {} numbered asteroids on E9"
    compare(label, "6 10", [number - passed, number])
    label = "recorded: least signal of 7 or 6 on single plates, {} of about {} places pass"
    compare(label, "0 30,000", test["signal"][::-1])
    known = [b for f in TITLES for b in targets[f].known]
    passed = sum(not b.verdict.failed for b in known)
    worst = max(np.abs(on[p].v_misses).max() for p in NINE)
    label = "{} of {} numbered asteroids on the nine plates pass, their brightness agrees within {} mag"
    compare(label, "43 43 0.6", [passed, len(known), worst])
    places = np.sum([blank_places(targets[f]) for f in TITLES], axis=0)
    compare("{} blank places in the pictures of the targets, {} pass", "2152 0", places)
    table = rows("blank_fields.csv")
    total = lambda key, position="": sum(int(r[key]) for r in table if position in r["position"])
    numbers = [total(k) for k in ("places", "fields", "passes")]
    compare("recorded: {} separate blank places in {} fields, {} pass", "45,090 97 0", numbers)
    around, near = "around numbered asteroids", "near the target"
    least = min(int(r["places"]) for r in table if r["position"] == near)
    label = "{} fields lie around numbered asteroids, the other {} hold {} places, at least {} for a night"
    numbers = [total("fields", around), total("fields", near), total("places", near), least]
    compare(label, "57 40 30,657 3357", numbers)
    one_in = least / -np.log(0.05)  # a rate of 3.0 / n shows a pass among n places in 19 of 20 tests
    label = "a rate of 1 in {} would have shown a pass in 19 of 20 such tests, 1 in {} for all five nights"
    compare(label, "1100 220", [one_in // 100 * 100, one_in / 5 // 10 * 10])


def results_of_the_search(targets, on):
    print("\nSection 4. Results")
    nine = [on[p] for p in NINE]
    for field, title in TITLES.items():
        body = targets[field]
        fine = all(i.clear() and abs(i.v_magnitude - i.v_computed) <= BRIGHTNESS for i in body.images)
        check(f"{title}: all conditions met", fine and not body.verdict.failed)
    rounded = {
        field: body.judge([i.v * i.late / float(i.plate["exposure_min"]) for i in body.images])
        for field, body in targets.items()
    }
    same = all(bool(rounded[f].failed) == bool(targets[f].verdict.failed) for f in targets)
    check("same outcome for every asteroid with the rounded times in the list of the archive", same)
    moved = []
    for red, blue in (targets[f].images for f in list(TITLES)[:4]):
        computed = [(float(i.row["ra_middle"]), float(i.row["dec_middle"])) for i in (red, blue)]
        moved += [apart(red.sky, blue.sky), apart(*computed)]
    label = "distance of the two images, measured/computed: {}/{}, {}/{}, {}/{}, {}/{} arcsec"
    compare(label, "21.7 22.7 19.0 19.8 5.8 5.8 7.0 7.5", moved)
    columns(on, TABLE_1, "Table 1")
    long = [i for i in nine if i.length > LONG]
    off = max(abs(i.free.length / i.length - 1) for i in long)
    label = "{} trails longer than 10 arcsec: length within {} of the computed one, direction within {} deg"
    compare(label, "4 0.1 4", [len(long), off, max(abs(i.free.turn) for i in long)])
    turns = [k.free.turn for k in on["E9"].known if k.length < 8]
    label = "E9: Leucus turned by {} deg, {} numbered asteroids with trails below 8 arcsec by {} to {} deg"
    compare(label, "-21 7 -8 -57", [on["E9"].free.turn, len(turns), max(turns), min(turns)])
    off, noise = max(abs(i.v_magnitude - i.v_computed) for i in nine), [i.v_error for i in nine]
    label = "measured and computed V differ by at most {} mag, errors {} to {} mag"
    compare(label, "0.4 0.1 0.4", [off, min(noise), max(noise)])
    for (heading, plates), body in zip(ROWS.items(), targets.values()):
        row = position(body, body.images[0])
        day = datetime.fromisoformat(row["middle_ut"])
        text = f"({row['number']}) {row['name']}, {day.day} {day:%B %Y}, {row['years_earlier']} years"
        check(f"Table 2, {text} before the earliest listed observation", text == heading)
        for plate, printed in plates.items():
            i = on[plate]
            text = ", ".join(sexagesimal(*i.sky, digits=(2, 1)))
            text = f"{i.plate['exposure_min']} min, {i.plate['middle_ut'][11:]}, {text}"
            check(f"Table 2, {plate}: {text}", text == printed)
    columns(on, TABLE_2, "Table 2")
    planted = [len(i.planted) for i in nine]
    compare("errors from {} to {} artificial trails for each picture", "42 55", [min(planted), max(planted)])
    worst = max(np.max(np.abs([i.fit.along, i.fit.across]) / i.error) for i in nine)
    compare("offsets in Table 2 at most {} times their errors", "1.7", [worst])
    far = [max(np.hypot(i.fit.along, i.fit.across) for i in targets[f].images) for f in TITLES]
    label = "largest distance from the computed place in each night: {}, {}, {}, {}, {} arcsec"
    compare(label, "1.15 0.55 0.46 0.39 0.65", far)
    table, file = [position(b, i) for b in targets.values() for i in b.images], rows("positions.csv")
    label = f"data/positions.csv holds these results in {len(file)} rows"
    check(label, len(file) == 12 and [{k: str(v) for k, v in row.items()} for row in table] == file)
    return rounded


def single_cases(targets, on, rounded):
    print("\nSection 5. Single cases and other explanations")
    nine, i, blue = [on[p] for p in NINE], on["E425"], on["O425"]
    behind = [b[1] - r[1] for r, b in (targets["rockox-1951"].verdict.found, rounded["rockox-1951"].found)]
    label = "Rockox 1951: red image {} arcsec behind the blue, {} with the archive's times, {} in Table 2"
    compare(label, "2.75 3.00 1.0", [*behind, blue.fit.along - i.fit.along])
    exact = [[image.strongest_exact() for image in targets[f].images] for f in list(TITLES)[:4]]
    first, *rest = [abs(b[0] - r[0]) for r, b in exact]
    label = "signal computed at each place itself: Rockox 1951 {} arcsec, the other pairs at most {} arcsec"
    compare(label, "1.0 0.8", [first, max(rest)])
    label = "Rockox 1951: signal on the red plate above 0.99 of its peak over {} arcsec"
    compare(label, "3.1", [exact[0][0][2]])
    ratio = [k.halves for k in i.known]
    label = "Rockox 1951: second half has {} of the light of the first, numbered asteroids {} to {}"
    compare(label, "0.68 0.86 1.26", [i.halves, min(ratio), max(ratio)])
    alike, lag = sum(p.halves <= i.halves for p in i.planted), np.mean([p.fit.along for p in i.planted])
    label = "{} of {} artificial trails that dim by 0.55 mag are as uneven, their mean offset is {} arcsec"
    compare(label, "6 42 -0.84", [alike, len(i.planted), lag])
    fainter = on["E1206"].v_magnitude - on["O1206"].v_magnitude
    compare("Rockox 1954: {} mag fainter on the red plate than on the blue one", "0.6", [fainter])

    i, body = on["ST416"], targets["didymos-1983"]
    flaws = next(r for r in rows("rule_tests.csv") if r["test"] == "flaws")
    label = "recorded: without the test of the shape {} of about {} places on ST416 pass"
    compare(label, "18 33,000", [flaws["passes"], flaws["places"]])
    label = "Didymos: the trail lowers the squared residuals {} times as much as a point or a turned one"
    compare(label, "2.7", [body.verdict.shape])
    shorter = [k.free.length / k.length for k in i.known]
    mean, scatter = np.mean(shorter), np.std(shorter, ddof=1)
    label = "Didymos: {} numbered asteroids have {} +- {} of the computed length, as after {} min; Didymos {}"
    compare(label, "11 0.89 0.04 18 0.90", [len(shorter), mean, scatter, 20 * mean, i.free.length / i.length])
    alike = sum(p.halves <= i.halves for p in i.planted)
    label = "Didymos: second half has {} of the light of the first, {} of {} artificial trails are as uneven"
    compare(label, "0.87 3 45", [i.halves, alike, len(i.planted)])
    orbits = [float(o["place_along_motion_arcsec"]) for o in rows("didymos_orbits.csv")]
    label = "recorded: orbits of Didymos with the drift by sunlight {} and {} arcsec from solution 240"
    compare(label, "-1.5 -1.5", orbits[1:])
    label = "Didymos: image {} arcsec from solution 240, {} and {} arcsec from the others"
    compare(label, "-0.63 0.85 0.84", [i.fit.along - o for o in orbits])
    clock = i.clock * i.length / float(i.plate["exposure_min"])
    label = "Didymos: with the clock offset of the numbered asteroids taken out {}, {} and {} arcsec"
    compare(label, "-1.05 0.43 0.42", [i.fit.along - o - clock for o in orbits])

    i, body = on["O1163"], targets["ghaf-1954"]
    label = "Ghaf 1954: V {} on the blue plate, computed {}, {} arcsec from the computed place"
    compare(label, "18.8 18.7 0.3", [i.v_magnitude, i.v_computed, np.hypot(i.fit.along, i.fit.across)])
    turn = (0, 45, 90, 135)[np.argmax(body.verdict.gains)]
    label = f"Ghaf 1954: not accepted, since a trail turned by {turn} deg fits better"
    check(label, body.verdict.failed == ["shape"] and turn > 0)
    turns = [k.images[0].free.turn for k in body.known]
    label = (
        "Ghaf 1954: signal {}, {} in 1995, image turned by {} deg, {} numbered asteroids there by {} to"
        " {} deg"
    )
    numbers = [i.found[0], max(i.other), i.free.turn, len(turns), max(turns), min(turns)]
    compare(label, "9.8 -0.4 -43 10 -1 -79", numbers)
    bright = [bool(k.verdict.failed) for k in body.known if k.images[0].v_computed < 19]
    faint = [k.verdict for k in body.known if k.images[0].v_computed >= 19]
    low = [k.found[0][0] for k in faint if k.failed]
    label = (
        "numbered asteroids there: rejected {} of {} brighter than V 19 and {} of {} others, signals {} to {}"
    )
    compare(label, "0 6 3 4 4.7 5.8", [sum(bright), len(bright), len(low), len(faint), min(low), max(low)])
    body = targets["leucus-1953"]
    away = body.images[0].star_distances()
    star = body.images[0].stars[away.argmin()]
    label = "Leucus 1953: star of red magnitude {} at {} arcsec from the path"
    compare(label, "20.2 1.7", [star["red_mag"], away.min()])
    disturbed = not any(i.clear() for i in body.images)
    for i in body.images:
        i.stars = i.stars[i.stars["ra_deg"] != star["ra_deg"]]
    clear = all(i.clear() for i in body.images)
    label = "Leucus 1953: signals as required, both paths clear without this star"
    check(label, disturbed and clear and not body.verdict.failed)

    faint = {}
    for p in NINE:
        away = on[p].star_distances(stars=on[p].fainter)
        faint[p] = away.min(), on[p].fainter["red_mag"][away.argmin()]
    near = [p for p in NINE if faint[p][0] < 10]
    label = f"sources too faint for the plates within 10 arcsec of a path: {', '.join(near)}"
    check(label, near == ["E425", "E314", "O314", "ST416"])
    label = "nearest to Didymos {} arcsec, to Rockox (E425) {}, to Moza (O314) {}, red magnitude {} to {}"
    magnitudes = [faint[p][1] for p in near]
    numbers = [faint[p][0] for p in ("ST416", "E425", "O314")]
    compare(label, "5.6 5.8 8.8 20.8 21.2", [*numbers, min(magnitudes), max(magnitudes)])
    names, table = {r["name"] for r in rows("asteroids.csv")}, rows("known_asteroids.csv")
    nearest = min((r for r in table if r["name"] not in names), key=lambda r: float(r["distance_arcsec"]))
    asked = len({r["plate"] for r in table} & set(NINE))
    label = "SkyBoT, for {} of the nine plates: next known asteroid {} arcsec away, V {}"
    compare(label, "7 94 22.4", [asked, float(nearest["distance_arcsec"]), float(nearest["v_magnitude"])])
    widths, typical = [i.free.width for i in nine], [np.median([k.free.width for k in i.known]) for i in nine]
    label = "width of the images {} to {} of that of the stars, medians of the numbered asteroids {} to {}"
    compare(label, "0.65 0.87 0.74 0.99", [min(widths), max(widths), min(typical), max(typical)])
    blank = [r for r in rows("blank_fields.csv") if r["field"] == "didymos-1983"]
    numbers = [sum(int(r[k]) for r in blank) for k in ("places", "passes")]
    compare("recorded: {} separate blank places on ST416, {} pass", "13,121 0", numbers)
    mark = next(r for r in rows("rule_tests.csv") if r["test"] == "looped mark")
    label = "recorded: the rule of the search accepts a looped mark on ST416 at {} of {} places around it"
    compare(label, "5 727", [mark["passes"], mark["places"]])


def limits(targets):
    print("\nSection 6. Limits")
    formal, own = [], []
    for name in ("Rockox", "Leucus", "Moza", "Didymos"):
        images = [i for f in TITLES for i in targets[f].images if i.row["name"] == name]
        formal.append(max(float(i.row[k]) for i in images for k in ("error3_ra", "error3_dec")))
        own.append(min(i.error.min() for i in images))
    label = "three standard deviations of the orbits: Rockox {}, Leucus {}, Moza {}, Didymos {} arcsec"
    compare(label, "0.03 0.14 0.05 0.045", formal)
    less = np.all(np.less(formal[:3], own[:3]))
    check("for Rockox, Leucus and Moza less than the errors measured here", less)


# ------------------------------------------------------------------ figure


def figure(targets):
    import logging

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    logging.getLogger("fontTools").setLevel(logging.ERROR)
    plt.rcParams.update({"font.family": "cmr10", "mathtext.fontset": "cm", "font.size": 8.5})
    plt.rcParams.update({"axes.formatter.use_mathtext": True, "axes.linewidth": 0.6, "pdf.fonttype": 42})
    fig, axes = plt.subplots(3, 5, figsize=(6.26, 2.72))
    wide, high = 32, 17  # half the width and height of a panel, arcsec
    west, north = np.meshgrid(np.arange(-wide, wide + 0.1, 0.5), np.arange(-high, high + 0.1, 0.5))
    for column, (field, title), letter in zip(axes.T, TITLES.items(), "abcde"):
        body = targets[field]
        centre = np.mean([i.picture.sky(i.middle) for i in body.images], axis=0)
        column[0].set_title(f"({letter}) {title}", loc="left", fontsize=8.5)
        for ax, i in zip(column, body.images + body.others[0]):
            picture, middle = i.picture, i.picture.pixel(centre)
            x, y = middle[:, None, None] + np.tensordot(np.linalg.inv(picture.matrix), [-west, north], 1)
            view, edges = map_coordinates(picture.image, [y, x], order=0), (-wide, wide, -high, high)
            shades = {"cmap": "gray_r", "vmin": -2 * picture.grain, "vmax": 9 * picture.grain}
            ax.imshow(view, origin="lower", extent=edges, interpolation="nearest", **shades)
            for side in (-5, 5):
                ends = [i.place(s * (i.length / 2 + 2), side) - middle for s in (-1, 1)]
                ax.plot(*(np.dot(picture.matrix, np.transpose(ends)) * [[-1], [1]]), color="#c8501e", lw=0.9)
            kind = i.plate["colour"] if i in body.images else i.plate["listed_ut"][:4]
            ax.set(xticks=[], yticks=[], xlim=(-wide, wide), ylim=(-high, high))
            ax.set_xlabel(f"{i.plate['plate']}, {kind}", labelpad=2)
    fig.subplots_adjust(left=0.004, right=0.996, top=0.94, bottom=0.067, wspace=0.05, hspace=0.32)
    path = HERE / "figures" / "plates.pdf"
    path.parent.mkdir(exist_ok=True)
    clean = {"CreationDate": None, "Creator": None, "Producer": None}
    fig.savefig(path, bbox_inches="tight", pad_inches=0.03, metadata=clean)
    print("\nfigures/plates.pdf written")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--figures", action="store_true", help="redraw the figure")
    arguments = parser.parse_args()
    targets = load()
    on = {i.plate["plate"]: i for body in targets.values() for i in body.images}
    asteroids_and_plates(targets, on)
    search(targets, on)
    rounded = results_of_the_search(targets, on)
    single_cases(targets, on, rounded)
    limits(targets)
    if arguments.figures:
        figure(targets)
    failed = results.count(False)
    print(f"\n{len(results) - failed} of {len(results)} checks passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
