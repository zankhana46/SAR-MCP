"""Disk cache keyed by (tool_name, args_hash). Data fingerprint is part of the key,
so re-pulling the parquet invalidates stale results automatically."""
import functools
import hashlib
import json
import os
from pathlib import Path

CACHE_DIR = Path(os.environ.get("SAR_CACHE_DIR", Path(__file__).parent / ".cache"))


CACHE_VERSION = "7"  # bump when a tool output format or logic changes (v7: empty SMARTS and negative delta now error)


def args_hash(args: dict, fingerprint: str = "") -> str:
    blob = json.dumps(args, sort_keys=True, default=str) + "|" + fingerprint + "|v" + CACHE_VERSION
    return hashlib.sha256(blob.encode()).hexdigest()[:24]


def cached(tool_name: str, fingerprint):
    """Decorator. `fingerprint` is a zero-arg callable returning the data version."""
    def deco(fn):
        @functools.wraps(fn)
        def wrapper(**kwargs):
            path = CACHE_DIR / tool_name / f"{args_hash(kwargs, fingerprint())}.json"
            if path.exists():
                return json.loads(path.read_text())
            result = fn(**kwargs)
            path.parent.mkdir(parents=True, exist_ok=True)
            tmp = path.with_suffix(".tmp")
            tmp.write_text(json.dumps(result))
            tmp.replace(path)  # atomic
            return result
        return wrapper
    return deco
