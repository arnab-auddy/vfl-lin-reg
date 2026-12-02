"""Download NHANES 2017-March 2020 pre-pandemic component files.

Server 1 (demographic / questionnaire): P_DEMO, P_BPQ, P_SMQ, P_PAQ, P_ALQ
Response + Server 2 (exam / lab):       P_BPXO, P_BMX, P_TCHOL, P_HDL, P_GHB, P_BIOPRO
"""
import pathlib
import urllib.request

BASE_URL = "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/{}.xpt"
OUT_DIR = pathlib.Path(__file__).resolve().parent.parent / "data" / "raw"

FILES = [
    "P_DEMO", "P_BPQ", "P_SMQ", "P_PAQ", "P_ALQ",
    "P_BPXO", "P_BMX", "P_TCHOL", "P_HDL", "P_GHB", "P_BIOPRO",
]


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for name in FILES:
        dest = OUT_DIR / f"{name}.xpt"
        if dest.exists():
            print(f"skip (exists): {name}")
            continue
        url = BASE_URL.format(name)
        print(f"downloading {url}")
        urllib.request.urlretrieve(url, dest)
        print(f"  -> {dest} ({dest.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
