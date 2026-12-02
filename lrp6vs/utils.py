"""Shared helpers: logging, web requests with retries, amino-acid codes, variant names."""

from __future__ import annotations

import json
import logging
import re
import time
from pathlib import Path

import requests

LOG = logging.getLogger("lrp6")

AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
    "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
    "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
    "Ter": "*", "Sec": "U",
}
AA1_TO_3 = {v: k for k, v in AA3_TO_1.items()}
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"

_HGVSP_3 = re.compile(r"p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)?")
_SHORT = re.compile(r"^([A-Z])(\d+)([A-Z])$")


def setup_logging(log_file: Path | None = None, level=logging.INFO) -> None:
    handlers = [logging.StreamHandler()]
    if log_file is not None:
        handlers.append(logging.FileHandler(log_file, encoding="utf-8"))
    logging.basicConfig(level=level, handlers=handlers, force=True,
                        format="%(asctime)s %(levelname)-7s %(message)s", datefmt="%H:%M:%S")


def parse_protein_change(text: str | None):
    """Return (ref, pos, alt) for a missense change, else None.

    Accepts 'p.Arg611Cys', '(p.Arg611Cys)', 'R611C'. Synonymous, stop and
    frameshift changes return None.
    """
    if not text or not isinstance(text, str):
        return None
    text = text.strip()
    m = _SHORT.match(text)
    if m:
        ref, pos, alt = m.group(1), int(m.group(2)), m.group(3)
    else:
        m = _HGVSP_3.search(text)
        if not m:
            return None
        ref, alt = AA3_TO_1.get(m.group(1)), AA3_TO_1.get(m.group(3))
        pos = int(m.group(2))
    if ref is None or alt is None or ref == alt:
        return None
    if ref not in AMINO_ACIDS or alt not in AMINO_ACIDS:
        return None
    return ref, pos, alt


def variant_name(ref: str, pos: int, alt: str) -> str:
    return f"{ref}{int(pos)}{alt}"


def split_variant(name: str):
    p = parse_protein_change(name)
    if p is None:
        raise ValueError(f"Not a missense variant name: {name!r}")
    return p


def http_get(url: str, params=None, retries: int = 5, timeout: int = 120, **kw) -> requests.Response:
    return _request("GET", url, params=params, retries=retries, timeout=timeout, **kw)


def http_post(url: str, json_body=None, retries: int = 5, timeout: int = 300, **kw) -> requests.Response:
    return _request("POST", url, json=json_body, retries=retries, timeout=timeout, **kw)


def _request(method, url, retries, timeout, **kw):
    wait = 2.0
    last = None
    for attempt in range(1, retries + 1):
        try:
            r = requests.request(method, url, timeout=timeout, **kw)
            if r.status_code == 429 or r.status_code >= 500:
                raise requests.HTTPError(f"HTTP {r.status_code}", response=r)
            r.raise_for_status()
            return r
        except requests.RequestException as err:
            last = err
            if attempt == retries:
                break
            LOG.warning("Request failed (%s), retry %d/%d in %.0fs: %s", err, attempt, retries, wait, url)
            time.sleep(wait)
            wait *= 2
    raise RuntimeError(f"Could not download {url}: {last}")


def download_file(url: str, dest: Path, force: bool = False) -> Path:
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0 and not force:
        LOG.info("Already downloaded: %s", dest.name)
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    r = http_get(url)
    tmp = dest.with_suffix(dest.suffix + ".part")
    tmp.write_bytes(r.content)
    tmp.replace(dest)
    LOG.info("Downloaded %s (%.1f kB)", dest.name, dest.stat().st_size / 1024)
    return dest


def write_json(obj, path: Path) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=1)


def read_json(path: Path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def require(path: Path, step_hint: str) -> Path:
    """Stop with a clear message when an earlier step has not been run."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Missing {path}. Run the '{step_hint}' step first.")
    return path
