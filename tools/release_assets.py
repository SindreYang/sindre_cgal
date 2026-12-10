"""Assemble and verify the GitHub-only release payload without uploading it."""

import argparse
import base64
import csv
import hashlib
import io
import re
import shutil
import subprocess
import tarfile
from email.parser import BytesParser
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

DEPS = {
    "CGAL-6.2.1.zip": (
        "https://github.com/CGAL/cgal/releases/download/v6.2.1/CGAL-6.2.1.zip",
        "eebd737d9b7f0199647ba5c1f9f6c7a3d0651aacef9c2fd4dedc52da6c25edbe",
    ),
    "boost_1_82_0.tar.gz": (
        "https://archives.boost.io/release/1.82.0/source/boost_1_82_0.tar.gz",
        "66a469b6e608a51f8347236f4912e27dc5c60c60d7d53ae9bfe4683316c6f04c",
    ),
    "eigen-3.4.0.tar.gz": (
        "https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz",
        "8586084f71f9bde545ee7fa6d00288b264a2b7ac3607b974e54d13e7162c1c72",
    ),
    "nanobind-3.1.0.tar.gz": (
        "https://files.pythonhosted.org/packages/c7/1f/e28fae715401e8f57400e72aeaff4fde12046d31828164f34f61f0816da8/nanobind-3.1.0.tar.gz",
        "6661e3dc1434d78781ccf7913442d90361dab395c3424efadb63bbb6ddea7ea3",
    ),
}
EXCLUDED = re.compile(r"(glpk-reconstruction-opt-in|polygonal_reconstruction|kinetic_partition|"
                      r"kinetic_space_partition|kinetic_surface_reconstruction)", re.I)


def sha(stream):
    return hashlib.file_digest(stream, "sha256").hexdigest()


def assert_scope(names):
    extras = [name for name in names if EXCLUDED.search(name)]
    if extras:
        raise ValueError(f"Excluded delivery files found: {extras[:5]}")


def compare_sdist(sdist, version, commit):
    """Compare the staged source to the checked-out revision, not its label alone."""
    wrapper = f"compas_cgal-{version}/"
    tracked = subprocess.check_output(["git", "ls-tree", "-r", "-z", "--name-only", commit])
    for raw in tracked.split(b"\0"):
        if not raw:
            continue
        path = raw.decode("utf-8")
        if path not in ("CMakeLists.txt", "pyproject.toml", "LICENSE", "docs/github-release.md",
                        "tools/release_assets.py", ".github/workflows/github-release-assets.yml") and not path.startswith(
                            ("src/", "tests/", "licenses/")):
            continue
        expected = subprocess.check_output(["git", "show", f"{commit}:{path}"])
        with sdist.extractfile(wrapper + path) as actual:
            if hashlib.sha256(expected).hexdigest() != sha(actual):
                raise ValueError(f"Sdist content differs from Git: {path}")


def check_wheel(path, version, windows):
    """Check binary contents, identity, dependency notices and RECORD digests."""
    prefix = f"compas_cgal-{version}.dist-info/"
    with ZipFile(path) as wheel:
        names = [i.filename for i in wheel.infolist() if not i.is_dir()]
        assert_scope(names)
        if len(names) != len(set(names)):
            raise ValueError(f"Duplicate wheel path: {path.name}")
        metadata = BytesParser().parsebytes(wheel.read(prefix + "METADATA"))
        tags = BytesParser().parsebytes(wheel.read(prefix + "WHEEL")).get_all("Tag") or []
        platforms = path.name.removesuffix(".whl").rsplit("-", 1)[-1].split(".")
        if metadata["Name"].lower().replace("_", "-") != "compas-cgal" or metadata["Version"] != version:
            raise ValueError(f"Unexpected wheel identity: {path.name}")
        if set(tags) != {f"cp312-abi3-{platform}" for platform in platforms}:
            raise ValueError(f"Inconsistent wheel tags: {tags}")
        for name in ("NOTICE.txt", "CGAL-GPL-3.0.txt", "CGAL-LGPL-3.0.txt"):
            if not any(item.startswith(prefix + "licenses/") and item.endswith("/" + name) for item in names):
                raise ValueError(f"{path.name} missing {name}")
        for module in ("_booleans", "_repair", "_triangulation", "_tetrahedral_remeshing", "_volume_meshing"):
            suffix = ".pyd" if windows else ".so"
            binaries = [item for item in names if item.startswith(f"compas_cgal/{module}.") and item.endswith(suffix)]
            if len(binaries) != 1:
                raise ValueError(f"{path.name} missing native {module}")
            with wheel.open(binaries[0]) as binary:
                if binary.read(4)[:2 if windows else 4] != (b"MZ" if windows else b"\x7fELF"):
                    raise ValueError(f"{path.name} has invalid binary {module}")
        raw = wheel.read(prefix + "RECORD").decode("utf-8")
        record = list(csv.reader(io.StringIO(raw)))
        if len(record) != len(names) or {row[0] for row in record} != set(names):
            raise ValueError(f"Invalid wheel RECORD inventory: {path.name}")
        for filename, digest, size in record:
            if filename == prefix + "RECORD" and not digest and not size:
                continue
            with wheel.open(filename) as member:
                actual = base64.urlsafe_b64encode(bytes.fromhex(sha(member))).rstrip(b"=").decode()
            if digest != "sha256=" + actual or size != str(wheel.getinfo(filename).file_size):
                raise ValueError(f"Invalid wheel RECORD field: {filename}")


def source(assets, scratch, version, commit):
    project = assets / f"compas_cgal-{version}.tar.gz"
    scratch.mkdir(parents=True, exist_ok=True)
    with tarfile.open(project) as sdist:
        names = sdist.getnames()
        assert_scope(names)
        if any(name.startswith(f"compas_cgal-{version}/data/") for name in names):
            raise ValueError("Repository sample data is not part of the released source archive")
        compare_sdist(sdist, version, commit)
        for tail in ("/pyproject.toml", "/CMakeLists.txt", "/licenses/NOTICE.txt"):
            if not any(name.endswith(tail) for name in names):
                raise ValueError(f"Source distribution missing {tail}")
    checks = []
    for name, (url, expected) in DEPS.items():
        path = scratch / name
        if not path.is_file():
            with urlopen(url, timeout=60) as response, path.with_suffix(".partial").open("wb") as out:
                shutil.copyfileobj(response, out)
            path.with_suffix(".partial").replace(path)
        with path.open("rb") as content:
            if sha(content) != expected:
                raise ValueError(f"Upstream source checksum mismatch: {name}")
        checks.append(f"{expected}  dependencies/{name}")
    (scratch / "BUILD-SOURCE.txt").write_text(
        f"Source commit: {commit}\n"
        f"Wrapper source: {project.name}\n"
        "Build: see docs/github-release.md inside the wrapper source archive.\n"
        "Verify these pinned upstream archives before building:\n" + "\n".join(checks) + "\n",
        encoding="utf-8",
    )
    with tarfile.open(assets / f"compas_cgal-{version}-corresponding-source.tar.gz", "w:gz", compresslevel=1) as bundle:
        bundle.add(project, arcname=project.name)
        bundle.add(scratch / "BUILD-SOURCE.txt", arcname="BUILD-SOURCE.txt")
        for name in DEPS:
            bundle.add(scratch / name, arcname=f"dependencies/{name}")


def verify(assets, version, commit):
    prefix = f"compas_cgal-{version}-cp312-abi3-"
    wheels = sorted(assets.glob("*.whl"))
    windows = [p for p in wheels if p.name == prefix + "win_amd64.whl"]
    linux = [p for p in wheels if p.name.startswith(prefix + "manylinux_")
             and p.name.endswith("_x86_64.whl")]
    if len(wheels) != 2 or len(windows) != 1 or len(linux) != 1:
        raise ValueError(f"Expected exactly one CPython 3.12 wheel per platform: {wheels}")
    check_wheel(windows[0], version, True)
    check_wheel(linux[0], version, False)
    project = assets / f"compas_cgal-{version}.tar.gz"
    source_file = assets / f"compas_cgal-{version}-corresponding-source.tar.gz"
    with tarfile.open(project) as sdist:
        assert_scope(sdist.getnames())
    with tarfile.open(source_file) as bundle:
        expected = {project.name, "BUILD-SOURCE.txt"} | {f"dependencies/{name}" for name in DEPS}
        if set(bundle.getnames()) != expected:
            raise ValueError("Corresponding source manifest mismatch")
        if not bundle.extractfile("BUILD-SOURCE.txt").read().startswith(f"Source commit: {commit}\n".encode()):
            raise ValueError("Corresponding source is for a different commit")
        with project.open("rb") as sdist:
            if sha(sdist) != sha(bundle.extractfile(project.name)):
                raise ValueError("Corresponding source contains a different sdist")
        for name, (_, digest) in DEPS.items():
            if sha(bundle.extractfile(f"dependencies/{name}")) != digest:
                raise ValueError(f"Corresponding source mismatch: {name}")
    lines = []
    for file in sorted([project, source_file, *wheels]):
        with file.open("rb") as content:
            lines.append(f"{sha(content)}  {file.name}")
    (assets / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("source", "verify"))
    parser.add_argument("--assets", type=Path, required=True)
    parser.add_argument("--scratch", type=Path, default=Path("release-scratch"))
    parser.add_argument("--version", required=True)
    parser.add_argument("--commit", required=True)
    args = parser.parse_args()
    if not re.fullmatch(r"\d+\.\d+\.\d+", args.version) or not re.fullmatch(r"[0-9a-f]{40}", args.commit):
        parser.error("Expected fixed x.y.z version and full Git commit")
    if args.mode == "source":
        source(args.assets, args.scratch, args.version, args.commit)
    else:
        verify(args.assets, args.version, args.commit)


if __name__ == "__main__":
    main()
