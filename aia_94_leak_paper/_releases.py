"""
Download the assets of the releases of this repository that the article
reads, each checked against its SHA-256 digest.
"""

import hashlib
import pathlib
import tarfile
import urllib.request

__all__ = [
    "download",
    "extract",
]


def download(url: str, sha256: str, path: pathlib.Path) -> pathlib.Path:
    """
    A file published at a URL, downloaded to a path unless it is already
    there.

    The file is written beside the path and moved there only once its
    digest is checked, so the path never holds a partial or wrong file.

    Parameters
    ----------
    url
        Where the file is published.
    sha256
        Its SHA-256 digest.
    path
        Where to keep it.
    """
    path = pathlib.Path(path)
    if path.exists():
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(f"{path.name}.part")
    digest = hashlib.sha256()
    with urllib.request.urlopen(url, timeout=600) as response, open(part, "wb") as f:
        while chunk := response.read(1 << 20):
            digest.update(chunk)
            f.write(chunk)
    if digest.hexdigest() != sha256:
        part.unlink()
        raise ValueError(f"{url} has SHA-256 {digest.hexdigest()}, not {sha256}")
    part.replace(path)
    return path


def extract(url: str, sha256: str, directory: pathlib.Path) -> pathlib.Path:
    """
    A tar archive published at a URL, extracted to a directory unless it is
    already there.

    The archive is downloaded beside the directory by :func:`download`, and
    extracted beside it before it is moved there, so the directory never
    holds a partial archive.

    Parameters
    ----------
    url
        Where the archive is published.
    sha256
        Its SHA-256 digest.
    directory
        Where to extract it.
    """
    directory = pathlib.Path(directory)
    if directory.exists():
        return directory
    tar = download(url, sha256, directory.with_name(f"{directory.name}.tar"))
    part = directory.with_name(f"{directory.name}.part")
    with tarfile.open(tar) as t:
        t.extractall(part, filter="data")
    part.replace(directory)
    return directory
