"""Verify the unmodified OpenAI preprints. Standard library only."""
import argparse
import hashlib
import json
from pathlib import Path
import urllib.request

BASE = Path(__file__).resolve().parents[1] / "preprints"


def check(upstream=False):
    data = json.loads((BASE / "manifest.json").read_text(encoding="utf8"))
    remote = "https://raw.githubusercontent.com/openai/math/" + data["commit"] + "/"
    for rec in data["papers"] + [dict(file="LICENSE", upstream="LICENSE",
                                     sha256=data["license_sha256"])]:
        buf = (BASE / rec["file"]).read_bytes()
        if hashlib.sha256(buf).hexdigest() != rec["sha256"]:
            raise ValueError(f"local digest mismatch at {rec['file']}")
        if "git_blob" in rec:
            raw = b"blob " + str(len(buf)).encode() + b"\0" + buf
            if len(buf) != rec["bytes"] or hashlib.sha1(raw).hexdigest() != rec["git_blob"]:
                raise ValueError(f"Git object mismatch at {rec['file']}")
            if not buf.startswith(b"%PDF-") or not buf.rstrip().endswith(b"%%EOF"):
                raise ValueError(f"bad PDF framing at {rec['file']}")
        if upstream:
            with urllib.request.urlopen(remote + rec["upstream"], timeout=60) as resp:
                if buf != resp.read():
                    raise ValueError(f"upstream mismatch at {rec['file']}")
        print("OK", rec["file"], len(buf), "bytes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upstream", action="store_true")
    check(parser.parse_args().upstream)
