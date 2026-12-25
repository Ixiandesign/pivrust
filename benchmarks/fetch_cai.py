"""Fetch a part of the image pairs of Cai et al. (2019) with their true displacements.

    python fetch_cai.py DATA

The archives have 0.1 to 1.8 GB each. Only the chosen pairs are read from them, by HTTP range requests. They come from the
test half of the list that the authors publish with the images. The images are for research only, so they are not
part of this repository.
"""

import io
import pathlib
import sys
import urllib.request
import zipfile

HOME = "https://media.githubusercontent.com/media/shengzesnail/PIV_dataset/master/PIV-genImages/data"
LIST = "https://raw.githubusercontent.com/shengzesnail/PIV_dataset/master/FlowData_test.list"
KINDS = ["DNS_turbulence", "SQG", "JHTDB_channel", "JHTDB_isotropic1024_hd", "JHTDB_mhd1024_hd", "backstep", "cylinder", "uniform"]
PAIRS = 20


class Remote(io.RawIOBase):
    """A file on the web that can be read from any place."""

    def __init__(self, address):
        self.address, self.place = address, 0
        with urllib.request.urlopen(urllib.request.Request(address, method="HEAD")) as answer:
            self.size = int(answer.headers["Content-Length"])

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.place

    def seek(self, offset, whence=io.SEEK_SET):
        self.place = offset + {io.SEEK_SET: 0, io.SEEK_CUR: self.place, io.SEEK_END: self.size}[whence]
        return self.place

    def readinto(self, buffer):
        last = min(self.place + len(buffer), self.size) - 1
        if last < self.place:
            return 0
        request = urllib.request.Request(self.address, headers={"Range": f"bytes={self.place}-{last}"})
        with urllib.request.urlopen(request) as answer:
            assert answer.status == 206, "the server sends whole files only"
            data = answer.read()
        buffer[: len(data)] = data
        self.place += len(data)
        return len(data)


def main():
    folder = pathlib.Path(sys.argv[1]) / "cai"
    folder.mkdir(parents=True, exist_ok=True)
    with urllib.request.urlopen(LIST) as answer:
        chosen = answer.read().decode()
    for kind in KINDS:
        (folder / kind).mkdir(exist_ok=True)
        if len(list((folder / kind).iterdir())) == 3 * PAIRS:
            continue
        with zipfile.ZipFile(io.BufferedReader(Remote(f"{HOME}/{kind}.zip"), 1 << 20)) as archive:
            inside = {pathlib.PurePosixPath(n).name: n for n in archive.namelist()}
            flows = sorted(n for n in inside if n.endswith("_flow.flo") and n.replace("_flow.flo", "_img1.tif") in chosen)
            assert flows, f"no pairs of {kind} in the list"
            # spread evenly over the list
            for k in range(PAIRS):
                flow = flows[k * len(flows) // PAIRS]
                for name in (flow, flow.replace("_flow.flo", "_img1.tif"), flow.replace("_flow.flo", "_img2.tif")):
                    # names from an archive are data: only the bare file name is used
                    (folder / kind / name).write_bytes(archive.read(inside[name]))
        print(kind, len(flows), "in the test list,", PAIRS, "fetched", flush=True)


if __name__ == "__main__":
    main()
