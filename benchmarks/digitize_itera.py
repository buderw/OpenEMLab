"""Extract approximate red-star readings from the public paper with Poppler."""
import csv
import hashlib
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import urlopen

import numpy as np

from benchmarks.itera import SOURCE, LINES

SHA = "92b74fb24c09d7be81065e6d65738043cca198d8c553279a522a2de37ff4c161"
# x(0), x(50 GHz), y(0), pixels/dB in page 11 crop. Stars are below circles.
AXES = [(76,481,193,39.75), (593,996,197,24.2),
        (81,484,680,26.8), (593,994,679,38.7)]
GRID = np.arange(10, 45.1, 2.5)


def digitize(rgb, axes):
    x0, x50, y0, scale = axes
    values = []
    for ghz in GRID:
        x = round(x0+(x50-x0)*ghz/50)
        roi = rgb[y0:y0+268, x-4:x+5].astype(int)
        y, _ = np.where((roi[:,:,0]-roi[:,:,1] > 140) & (roi[:,:,2] < 100))
        # Fig. 11 right also has a descending red circle trace.
        # Bound the star region using the printed grid at 10, 35, 45 GHz.
        if axes == AXES[3]:
            center = np.interp(ghz, [10, 35, 45], [66, 196, 244])
            y = y[abs(y-center) <= 7]
        if len(y) < 6:
            raise ValueError("Missing measured trace")
        # Retain the lower marker cluster, avoiding the computed red circles.
        marker = y[y >= y.max()-8]
        if len(marker) < 4:
            raise ValueError("Ambiguous measured marker")
        values.append(round(float(np.median(marker)/scale), 2))
    return values


def run(dest):
    with TemporaryDirectory() as directory:
        pdf = Path(directory)/"study.pdf"
        with urlopen(SOURCE, timeout=45) as stream:
            data = stream.read(32_000_000)
        if hashlib.sha256(data).hexdigest() != SHA:
            raise ValueError("Paper changed. Recheck axes and figure labels.")
        pdf.write_bytes(data)
        root = Path(directory)/"plot"
        subprocess.run(["pdftoppm", "-f", "11", "-l", "11", "-singlefile", "-r", "165",
                        "-x", "160", "-y", "120", "-W", "1100", "-H", "1200",
                        str(pdf), str(root)], check=True)
        ppm = root.with_suffix(".ppm").read_bytes()
        if not ppm.startswith(b"P6\n1100 1200\n255\n"):
            raise ValueError("Unexpected raster format")
        rgb = np.frombuffer(ppm.split(b"\n", 3)[3], np.uint8).reshape(1200,1100,3)
    curves = [digitize(rgb, axes) for axes in AXES]
    for curve, line in zip(curves, LINES):
        if np.max(abs(np.array(curve)[[0,4,8]]-line[-1])) > .2:
            raise ValueError("Digitized curve disagrees with manual readings")
    with dest.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["GHz"]+[line[0] for line in LINES])
        writer.writerows(zip(GRID, *curves))


if __name__ == "__main__":
    run(Path(__file__).with_name("itera_loss.csv"))
