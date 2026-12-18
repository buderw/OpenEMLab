"""Fetch only pinned public measurement files and run the hardware comparison."""
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

from emlab.__main__ import arguments, run

REVISION = "031c6947e991b8d8807231ca0fbf627c27d32279"
BASE = f"https://raw.githubusercontent.com/ZiadHatab/SMA-PCB-mTRL-kit/{REVISION}/Measurements/"


def fetch(root):
    root.mkdir(parents=True,exist_ok=True)
    checks = json.loads(Path(__file__).with_name("mtrl_hashes.json").read_text())
    for name, expected in checks.items():
        dest = root/name
        if dest.exists():
            data = dest.read_bytes()
        else:
            with urlopen(BASE+name,timeout=30) as response:
                data = response.read(200000)
        if hashlib.sha256(data).hexdigest()!=expected:
            raise ValueError(f"Checksum mismatch for {name}. Check the cached or upstream file.")
        if not dest.exists():
            with dest.open("xb") as out:
                out.write(data)


if __name__=="__main__":
    fetch(Path("runs/public_mtrl"))
    run(arguments(["mtrl","examples/mtrl.json","-o","runs/mtrl"]))
