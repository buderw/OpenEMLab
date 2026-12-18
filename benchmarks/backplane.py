"""Local reproducible test using TE's public IEEE 802.3cd channel archives."""
import hashlib
import io
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

from emlab.__main__ import arguments,run

BASE="https://www.ieee802.org/3/cd/public/channel/"
CHECKS={
    "11p75":"aade148994be4ee17971511355ab4e64a9ddf67286ab21d1aaefbc221fc0cd91",
    "27":"e191ad1d7e595ca11fdc20bf2f17e3b71a11ee1b59578c6ab20fb06c4502b4d6",
    "40":"2e274a1db31f32cb49a7e38f10f71ecda87621d9804674f619068f75a8a83dce",
}


def fetch(root):
    root.mkdir(parents=True,exist_ok=True)
    for length,digest in CHECKS.items():
        dest=root/(length+".s4p")
        if dest.exists():
            data=dest.read_bytes()
        else:
            url=BASE+f"TEC_STRADAWhisper{length}in_Meg6_Channel_IEEE802_3_cd_Cu_07282016.zip"
            with urlopen(url,timeout=60) as response:
                blob=response.read(64*1024*1024)
            with ZipFile(io.BytesIO(blob)) as z:
                members=[e for e in z.infolist() if "_THRU_G14G15" in e.filename and e.filename.endswith(".s4p")]
                if len(members)!=1 or members[0].file_size>8*1024*1024:
                    raise ValueError("Unexpected channel archive contents.")
                data=z.read(members[0])
        if hashlib.sha256(data).hexdigest()!=digest:
            raise ValueError(f"Check the cached or upstream channel for {length}.")
        if not dest.exists():
            with dest.open("xb") as stream:
                stream.write(data)


if __name__=="__main__":
    fetch(Path("runs/te_measured"))
    run(arguments(["twoline","examples/twoline.json","-o","runs/twoline"]))
