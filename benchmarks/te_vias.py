"""TE measured channel comparison and leave-one-lane-out consistency check."""
import csv
import hashlib
from io import BytesIO
import json
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

import numpy as np
import skrf as rf

from emlab import network, report

URL = "https://www.ieee802.org/3/100GEL/public/tools/c2m/tracy_100GEL_{}_0118.zip"
ORDER = [1, 3, 2, 4]


def fetch(root, files, archive):
    root.mkdir(exist_ok=True, parents=True)
    missing = [name for name in files if not (root/name).exists()]
    if missing:
        with urlopen(URL.format(archive), timeout=60) as stream:
            blob = stream.read(64*1024*1024)
        with ZipFile(BytesIO(blob)) as z:
            for name in missing:
                info, = [i for i in z.infolist() if i.filename.split("/")[-1] == name]
                if info.file_size > 8*1024*1024:
                    raise ValueError("Oversize Touchstone member")
                data = z.read(info)
                if hashlib.sha256(data).hexdigest() != files[name]:
                    raise ValueError("Changed archive member "+name)
                (root/name).write_bytes(data)
    for name, digest in files.items():
        if hashlib.sha256((root/name).read_bytes()).hexdigest() != digest:
            raise ValueError("Check cached "+name)


def holdout(values):
    return np.stack([np.median(np.delete(values,i,axis=0),axis=0)
                     for i in range(len(values))])


def run(out, root=Path("runs/coupon_search")):
    out.mkdir(exist_ok=True, parents=True)
    manifest = json.loads(Path(__file__).with_name("te_via_hashes.json").read_text())
    summary = dict(warnings=[
        "Complete measured channels. Route, direction and connector path differ between groups.",
        "Each lane is compared with the median of the other five. This measures lane spread.",
        "Assumed alternating ports 1,3 / 2,4 from low-frequency transmission. End labels provisional."])
    charts, rows = [], []
    worst = 0.
    for group, archive, prefix in [("Microvia", "06", "Rx"), ("Long barrel", "02", "Tx")]:
        files = {k:v for k,v in manifest.items() if k.startswith("THRU_Host_"+prefix)}
        if len(files) != 6:
            raise ValueError("Expected six lanes")
        fetch(root, files, archive)
        traces = []
        for name in files:
            path = root/name
            f,s,z = network.read(path, ORDER)
            if z != 50 or not np.array_equal(f, np.arange(1,5001)*1e7):
                raise ValueError("Expected common 50 ohm sweep")
            _, trace, mm = network.analyze(f,s,z)
            check = rf.Network(str(path))
            check.renumber([1,2],[2,1])
            check.se2gmm(p=2)
            np.testing.assert_allclose(mm, check.s, atol=1e-10, rtol=0)
            worst = max(worst, float(np.max(abs(mm-check.s))))
            traces.append(trace)
        summary[group+" source"] = URL.format(archive)
        for key in ("insertion_loss_dB","return_loss_near_dB","return_loss_far_dB","Scd21_dB"):
            values = np.array([t[key] for t in traces])
            predicted = holdout(values)
            series = {name.split("_")[2]:v for name,v in zip(files,values)}
            charts.append(dict(name=group+" "+key, x=f/1e9, xunit="GHz", yunit="dB", lines=series))
            if key == "insertion_loss_dB":
                summary[group+" lane MAE through 30 GHz dB"] = float(
                    np.mean(abs(values-predicted)[:,f<=30e9]))
                summary[group+" median loss at 25 GHz dB"] = float(np.median(values[:,2499]))
            for i, lane in enumerate(series):
                for j in range(99,len(f),100):
                    rows.append([group,lane,key,f[j],values[i,j],predicted[i,j]])
    summary["max mixed-mode complex disagreement"] = worst
    with (out/"lanes.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["group","lane","metric","Hz","measured_dB","other_five_median_dB"])
        writer.writerows(rows)
    report.render(out/"report.html", "TE differential channel measurements", summary, charts)
    (out/"summary.json").write_text(json.dumps(summary,indent=2), encoding="utf8")
    return summary


if __name__ == "__main__":
    print(run(Path("runs/te_vias")))
