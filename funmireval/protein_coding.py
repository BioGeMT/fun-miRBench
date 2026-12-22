"""Protein-coding gene-set helpers for functional evaluation."""

from __future__ import annotations

from collections.abc import Callable

import logging
import pathlib
import shutil
import tempfile
import time
import urllib.error
import urllib.request

ENSEMBL_RELEASE = "115"
DEFAULT_ENSEMBL_GTF_URL = (
    "https://ftp.ensembl.org/pub/release-115/gtf/homo_sapiens/"
    "Homo_sapiens.GRCh38.115.gtf.gz"
)
DEFAULT_GTF_REL_PATH = pathlib.Path(
    "data/common_resources/ensembl/Homo_sapiens.GRCh38.115.gtf.gz"
)
DOWNLOAD_RETRIES = 3
DOWNLOAD_TIMEOUT_SECONDS = 60

logger = logging.getLogger(__name__)


def _split_gtf_attributes(raw_attrs: str) -> list[str]:
    items = []
    current = []
    in_quotes = False
    escaped = False
    for char in raw_attrs.strip():
        if escaped:
            current.append(char)
            escaped = False
            continue
        if char == "\\":
            current.append(char)
            escaped = True
            continue
        if char == '"':
            in_quotes = not in_quotes
            current.append(char)
            continue
        if char == ";" and not in_quotes:
            items.append("".join(current))
            current = []
            continue
        current.append(char)
    if current:
        items.append("".join(current))
    return items


def _parse_gtf_attributes(raw_attrs: str) -> dict[str, str]:
    attrs = {}
    for item in _split_gtf_attributes(raw_attrs):
        item = item.strip()
        if not item or " " not in item:
            continue
        key, value = item.split(" ", 1)
        attrs[key] = value.strip().strip('"')
    return attrs


def _download_file(
    url: str,
    dest: pathlib.Path,
    *,
    retries: int = DOWNLOAD_RETRIES,
    timeout: int = DOWNLOAD_TIMEOUT_SECONDS,
    validator: Callable[[pathlib.Path], None] | None = None,
) -> pathlib.Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_error = None
    for attempt in range(1, retries + 1):
        tmp_path = None
        try:
            with tempfile.NamedTemporaryFile(
                mode="wb",
                dir=dest.parent,
                prefix=f".{dest.name}.",
                suffix=".tmp",
                delete=False,
            ) as handle:
                tmp_path = pathlib.Path(handle.name)
                with urllib.request.urlopen(url, timeout=timeout) as response:
                    content_length = response.headers.get("Content-Length")
                    try:
                        expected_size = int(content_length) if content_length is not None else None
                    except ValueError as exc:
                        raise RuntimeError(f"Invalid Content-Length from {url}: {content_length!r}") from exc
                    shutil.copyfileobj(response, handle)
            actual_size = tmp_path.stat().st_size
            if actual_size == 0:
                raise RuntimeError(f"Downloaded empty file from {url}")
            if expected_size is not None and actual_size != expected_size:
                raise RuntimeError(
                    f"Downloaded {actual_size} bytes from {url}; expected {expected_size}"
                )
            if validator is not None:
                validator(tmp_path)
            tmp_path.replace(dest)
            tmp_path = None
            return dest
        except (OSError, RuntimeError, urllib.error.URLError, TimeoutError) as exc:
            last_error = exc
            if attempt >= retries:
                break
            logger.warning(
                "Download failed for %s (attempt %d/%d): %s",
                url,
                attempt,
                retries,
                exc,
            )
            time.sleep(min(2 ** (attempt - 1), 5))
        finally:
            if tmp_path is not None and tmp_path.exists():
                tmp_path.unlink()
    raise RuntimeError(
        f"Failed to download {url} to {dest} after {retries} attempts"
    ) from last_error


def ensure_ensembl_gtf(
    *,
    root: pathlib.Path,
    gtf_path: str | pathlib.Path | None = None,
    url: str = DEFAULT_ENSEMBL_GTF_URL,
) -> pathlib.Path:
    """Return a local Ensembl GTF path, downloading the default cache if needed."""
    path = pathlib.Path(gtf_path) if gtf_path is not None else DEFAULT_GTF_REL_PATH
    if not path.is_absolute():
        path = root / path
    if path.exists():
        return path
    logger.info("Downloading Ensembl GTF for protein-coding filter: %s", path)
    return _download_file(url, path)
