"""Fail-closed completion records for mesh-only generation."""
import hashlib
import json
import os
from pathlib import Path

SCHEMA = 1

def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(4*1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()

def record_path(target):
    return target.with_suffix(target.suffix + ".verified.json")

def reusable(target, config):
    marker = record_path(target)
    if not target.exists() and not marker.exists():
        return False
    if not target.is_file() or not marker.is_file():
        raise ValueError(f"Incomplete/unverified density; refusing to overwrite {target}")
    data = json.loads(marker.read_text(encoding="utf-8"))
    if data != {"schema": SCHEMA, "config": config, "sha256": digest(target)}:
        raise ValueError(f"Invalid completion record or changed mesh: {target}")
    return True

def publish(source, target, config):
    """Publish without replacement. A crash without marker fails closed."""
    marker = record_path(target)
    temp = source.with_suffix(source.suffix + ".verified.json")
    with temp.open("x", encoding="utf-8") as stream:
        json.dump({"schema": SCHEMA, "config": config, "sha256": digest(source)}, stream, indent=2)
        stream.flush()
        os.fsync(stream.fileno())
    # Same-volume hard links are atomic, including on NTFS; no replacement.
    os.link(source, target)
    os.link(temp, marker)
