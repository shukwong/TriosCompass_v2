"""Download the GRCh38 HG002 mosaic SNV v1.1 scoring inputs and verify release checksums."""
import argparse
import hashlib
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
from urllib.request import urlopen

BASE = ("https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/"
        "AshkenazimTrio/HG002_NA24385_son/mosaic_v1.10/GRCh38/SNV/")


def checksum(path):
    digest = hashlib.md5()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Destination for verified truth files")
    dest = parser.parse_args().directory
    dest.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest) as tmp:
        for line in Path(__file__).with_name("truth.md5").read_text().splitlines():
            expected, name = line.split()
            path = dest / Path(name).name
            if not path.is_file() or checksum(path) != expected:
                staged = Path(tmp) / path.name
                with urlopen(BASE + name, timeout=120) as source, staged.open("wb") as out:
                    shutil.copyfileobj(source, out, 1024 * 1024)
                if checksum(staged) != expected:
                    raise ValueError(f"GIAB release checksum mismatch for {name}")
                staged.replace(path)
            print(f"Verified {path}")


if __name__ == "__main__":
    main()
