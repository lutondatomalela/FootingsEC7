"""Lock only the runtime wheels used in the successful Windows regression."""
import json
from pathlib import Path
import re
import sys
import urllib.request

PINS = {
    "numpy": "2.5.5", "scipy": "1.18.1", "shapely": "2.2.0",
    "openpyxl": "3.1.5", "et-xmlfile": "2.0.0",
    "reportlab": "5.1.3", "pillow": "13.0.0", "charset-normalizer": "3.5.3",
}

def main():
    out = Path(sys.argv[1])
    lines = ["# Runtime Windows x64, Python 3.12. Official PyPI wheels only."]
    for name, version in sorted(PINS.items()):
        with urllib.request.urlopen(f"https://pypi.org/pypi/{name}/{version}/json", timeout=45) as response:
            meta = json.load(response)
        if meta["info"]["version"] != version:
            raise RuntimeError(f"Unexpected version of {name}")
        hashes = sorted({
            item["digests"]["sha256"] for item in meta["urls"]
            if item["packagetype"] == "bdist_wheel" and not item.get("yanked", False)
            and item["filename"].endswith(("-win_amd64.whl", "-none-any.whl"))
        })
        if not hashes or not all(re.fullmatch(r"[a-f0-9]{64}", h) for h in hashes):
            raise RuntimeError(f"No valid Windows wheel hash for {name}=={version}")
        lines.append(f"{name}=={version} " + " ".join(f"--hash=sha256:{h}" for h in hashes))
    out.write_text("\n".join(lines)+"\n", encoding="ascii")

if __name__ == "__main__":
    main()
