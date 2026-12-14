"""Package tracked files and allowlisted outputs from a freshly generated demo."""
import json
from pathlib import Path
import re
import subprocess
from zipfile import ZIP_DEFLATED,ZipFile
from . import __version__
from .demo import STUDIES


OUTPUTS=set("""
ports.csv crosstalk.csv channel.s32p lane1.s4p lane2.s4p lane3.s4p lane4.s4p lane5.s4p lane6.s4p lane7.s4p lane8.s4p
summary.json model.json manifest.json report.html fields.json section.json sweep.csv channel.s4p
channel.ts guide.s2p solid.vtu tdr.json eyes.json timing.json matrices.csv field.vtu thermal.csv
populations.csv comparison.csv cases.csv violations.csv stackup.csv rails.cir tree.svg findings.csv
plane.vtu transient.csv circuit.cir fields.csv variants.csv imported.kicad_pcb memory.csv paths.csv
model.cir state.json heatnet.json interconnects.csv passive.cir active.cir matching.cir switched.cir digital.json
""".split())


def build():
    tracked=subprocess.check_output(["git","ls-files","-z"]).decode("utf8").split("\0")
    files=[Path(f) for f in tracked if f and not f.startswith("runs/")]
    files.append(Path("runs/index.html"))
    for folder,*_ in STUDIES:
        root=Path("runs")/folder
        if json.loads((root/"manifest.json").read_text(encoding="utf8"))["version"]!=__version__:
            raise ValueError("Run python -m emlab.demo before packaging.")
        files.extend(p for p in sorted(root.iterdir()) if p.name in OUTPUTS and p.is_file())
    target=Path("OpenEMLab-preview.zip")
    tmp=target.with_suffix(".tmp.zip")
    with ZipFile(tmp,"w",compression=ZIP_DEFLATED,compresslevel=3) as archive:
        for path in files:
            if path.is_symlink() or not path.resolve().is_relative_to(Path.cwd()):
                raise ValueError("Unexpected path in archive.")
            archive.write(path,"OpenEMLab/"+path.as_posix())
    with ZipFile(tmp) as archive:
        corrupt=archive.testzip()
        if corrupt:
            raise ValueError("Corrupt entry "+corrupt)
        for link in re.findall('href="([^"]+)"',archive.read("OpenEMLab/runs/index.html").decode()):
            rel=(Path("runs")/link).resolve().relative_to(Path.cwd())
            archive.getinfo("OpenEMLab/"+rel.as_posix())
    tmp.replace(target)
    print(len(files),"files,",target.stat().st_size,"bytes")


if __name__=="__main__":
    build()
