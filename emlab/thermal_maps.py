"""Rectangular boundary and power maps in the imported board coordinate frame."""
import csv
import math
from pathlib import Path

import shapely as sh

from .board import GRID


def patches(settings, profile, key):
    if key not in settings:
        return []
    power = key == "power_map"
    fields = ["name","side","x0_mm","y0_mm","x1_mm","y1_mm"]
    fields += ["flux_W_mm2"] if power else ["h_W_m2K","air_C"]
    config = settings[key]
    if not isinstance(config,dict) or set(config) != {"file"}:
        raise ValueError(f"{key} requires a CSV file")
    result = []
    seen = set()
    with Path(config["file"]).open(encoding="utf-8-sig",newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != fields:
            raise ValueError(f"Expected {key} columns {fields}")
        for row in reader:
            if len(result)>=1024 or None in row or None in row.values():
                raise ValueError("Expected complete rows and at most 1024 map regions.")
            name,side = row["name"].strip(),row["side"]
            if not name or name in seen or side not in ("top","bottom"):
                raise ValueError("Each map needs unique names and top or bottom sides.")
            seen.add(name)
            numbers = [float(row[k]) for k in fields[2:]]
            x0,y0,x1,y1,value = numbers[:5]
            if not all(map(math.isfinite,numbers)) or x0>=x1 or y0>=y1 or value<0:
                raise ValueError("Invalid map rectangle or coefficient.")
            shape = sh.set_precision(sh.box(x0,y0,x1,y1),GRID)
            if not shape.area or not profile.covers(shape):
                raise ValueError(f"Map rectangle outside profile or unresolved for {name}")
            if any(s==side and shape.intersection(g).area for _,s,g,*_ in result):
                raise ValueError("Overlapping map rectangles on the same face.")
            if power:
                result.append((name,side,shape,value*shape.area))
            else:
                if numbers[-1]<=-273.15:
                    raise ValueError("Invalid local air temperature.")
                result.append((name,side,shape,value,numbers[-1]))
    if not result:
        raise ValueError(f"Empty {key}")
    return result
