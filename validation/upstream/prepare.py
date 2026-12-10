"""准备受校验的 CGAL 官方夹具和预言机编译依赖，不修改项目测试数据。"""

import argparse
import hashlib
import re
import runpy
import shutil
import tarfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from pathlib import PurePosixPath
from urllib.parse import quote
from urllib.request import urlopen
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
UPSTREAM_COMMIT = "28811b671a12b5caa9e3688569dadbc6b3728fe6"
DEPENDENCY_ROOTS = {
    "CGAL-6.2.1.zip": ("CGAL-6.2.1", "include/CGAL/version.h"),
    "boost_1_82_0.tar.gz": ("boost_1_82_0", "boost/version.hpp"),
    "eigen-3.4.0.tar.gz": ("eigen-3.4.0", "Eigen/Core"),
}


def digest(path):
    """返回文件的 SHA256，避免读入整份网格。"""
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def download(url, path, expected):
    """校验完整字节后才把下载登记为可用。"""
    if path.is_file():
        if digest(path) == expected:
            return
        raise ValueError(f"Existing file does not match pinned SHA256: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    pending = path.with_name(f"{path.name}.partial")
    try:
        with urlopen(url, timeout=60) as response, pending.open("wb") as output:
            shutil.copyfileobj(response, output)
        if digest(pending) != expected:
            raise ValueError(f"Pinned SHA256 mismatch: {url}")
        pending.replace(path)
    finally:
        pending.unlink(missing_ok=True)


def prepare_fixtures(workspace):
    """按原相对路径保留上游夹具；不依赖仓库默认分支或镜像。"""
    items = []
    for line in (HERE / "fixtures.sha256").read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#"):
            continue
        match = re.fullmatch(r"([a-f0-9]{64})  (\S.+)", line)
        if match is None:
            raise ValueError(f"Invalid fixture entry: {line}")
        expected, raw = match.groups()
        path = PurePosixPath(raw)
        if path.is_absolute() or ".." in path.parts or "\\" in raw or ":" in raw:
            raise ValueError(f"Invalid fixture path: {raw}")
        url = f"https://raw.githubusercontent.com/CGAL/cgal/{UPSTREAM_COMMIT}/{quote(raw, safe='/')}"
        items.append((url, workspace / "fixtures" / path, expected))
    if not items:
        raise ValueError("Empty upstream fixture manifest")
    if len({item[1] for item in items}) != len(items):
        raise ValueError("Duplicate upstream fixture paths")
    with ThreadPoolExecutor(max_workers=4) as pool:
        for result in pool.map(lambda a: download(*a), items):
            assert result is None
    print(f"Verified {len(items)} original fixtures @ {UPSTREAM_COMMIT}", flush=True)


def prepare_headers(workspace):
    """复用发布脚本锁定的依赖 URL 与校验值。"""
    source = runpy.run_path(str(HERE.parents[1] / "tools" / "release_assets.py"))
    deps = workspace / "deps"
    deps.mkdir(parents=True, exist_ok=True)
    for archive, (directory, marker) in DEPENDENCY_ROOTS.items():
        path = workspace / "downloads" / archive
        url, expected = source["DEPS"][archive]
        download(url, path, expected)
        ready = deps / f"{directory}.sha256"
        if not ready.is_file() or ready.read_text().strip() != expected or not (deps / directory / marker).is_file():
            shutil.rmtree(deps / directory, ignore_errors=True)
            if archive.endswith(".zip"):
                with ZipFile(path) as package:
                    package.extractall(deps)
            else:
                with tarfile.open(path) as package:
                    package.extractall(deps, filter="data")
            if not (deps / directory / marker).is_file():
                raise ValueError(f"Dependency layout does not match: {archive}")
            ready.write_text(expected + "\n")
        print(f"Verified {archive}", flush=True)


def main():
    """为本地或 CI 验收准备固定版本。"""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workspace", type=Path)
    parser.add_argument("--fixtures-only", action="store_true")
    args = parser.parse_args()
    workspace = args.workspace.resolve()
    prepare_fixtures(workspace)
    if not args.fixtures_only:
        prepare_headers(workspace)


if __name__ == "__main__":
    main()
