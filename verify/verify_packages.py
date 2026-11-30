"""Check both ZIP files produced by moon package, and print their manifests."""
import hashlib
import re
import sys
from pathlib import Path
from zipfile import ZipFile


# Hash of six consecutive normalized records at the start of each historical
# COLUMNS section (65f9559). The package guard carries no fixture payload.
COLUMN_FINGERPRINTS = {
    "193d4393f684d6b5507830e786c7cfd46dc3ef3c78196b8122e76cc70f2bd3bf",  # AFIRO
    "471c2c48ea18ff85f48248ce98efc30abd413269f368fc00b5bc851b9f16a5aa",  # AVGAS
    "ff1f88fe4aee8cb1e5ce6b8e58027f49908842fa1b3d8bc64ba2c43f08c88ebc",  # ADLITTLE
    "45803bb502f688486e31cf5d9611221a2570a1a6f6d80c0b880975656e608e45",  # EXAMPLE
    "7486f269834012e35d5af0addc72bae0989429d856a1194ce43894d9ab16b697",  # FLUGPL
    "3a5ed8a14ada3825d9502a254bc038a4f884cadaca036084eaa5642406eb3266",  # TESTPROB
}
APACHE_2_SHA256 = "cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30"
MODULES = {"spring1219/moonlp", "spring1219/moonlp_interop"}


def check_package(path):
    with ZipFile(path) as archive:
        names = sorted(archive.namelist())
        print(f"{path.name} ({len(names)} entries)", *names, sep="\n")
        module = re.search(r'(?m)^name\s*=\s*"([^"]+)"', archive.read("moon.mod").decode())[1]
        license_text = archive.read("LICENSE").decode().replace("\r\n", "\n")
        official, marker, _ = license_text.partition("\nCopyright 2026 spring1219")
        if not marker or hashlib.sha256(official.encode()).hexdigest() != APACHE_2_SHA256:
            raise ValueError(f"{path}: expected full Apache-2.0 license and project notice")
        for name in names:
            data = archive.read(name)
            lines = [
                " ".join(line.strip().removeprefix("#|").upper().split())
                for line in data.decode("utf-8", errors="replace").splitlines()
            ]
            for i, line in enumerate(lines):
                if line == "COLUMNS":
                    records = "\n".join(lines[i + 1:i + 7])
                    if hashlib.sha256(records.encode()).hexdigest() in COLUMN_FINGERPRINTS:
                        raise ValueError(f"{path}: historical benchmark content in {name}")
        return module


if __name__ == "__main__":
    modules = [check_package(Path(arg)) for arg in sys.argv[1:]]
    if sorted(modules) != sorted(MODULES):
        raise ValueError("Expected one core ZIP and one interop ZIP")
