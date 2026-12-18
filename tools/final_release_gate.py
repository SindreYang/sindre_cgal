"""校验同一源码构建的双平台 wheel，不创建标签也不发布。"""

import ast
import base64
import csv
import hashlib
import importlib
import importlib.metadata
import importlib.util
import io
import json
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import zipfile
from email.parser import BytesParser
from pathlib import Path
from pathlib import PurePosixPath
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import Request
from urllib.request import urlopen
from xml.etree import ElementTree

import tomllib

REPO = "SindreYang/sindre_cgal"
GH = f"https://github.com/{REPO}"
ROOT = Path(__file__).resolve().parent.parent
CANDIDATE = Path("qualification-candidate")
PINNED_SOURCE_MAP = {
    "CGAL-6.2.1.zip": ("CGAL-6.2.1", "cgal-6.2.1", "include/CGAL/version.h"),
    "boost_1_82_0.tar.gz": ("boost_1_82_0", "boost", "boost/version.hpp"),
    "eigen-3.4.0.tar.gz": ("eigen-3.4.0", "eigen", "Eigen/Core"),
}
NB = "nanobind-3.1.0.tar.gz"
NORMAL, UPSTREAM, EXTENSIONS, FIXTURES, ORACLES = 3390, 85, 198, 50, 6


def fail_if(condition, reason):
    """不允许不完整证据或未批准的条件通过。"""
    if condition:
        raise SystemExit(reason)


def run(*args, **kwargs):
    """执行构建或验证命令；非零退出即失败。"""
    subprocess.run([str(a) for a in args], check=True, **kwargs)


def git(*args):
    """读取当前核验仓库的 Git 对象元数据。"""
    return subprocess.check_output(["git", "-C", str(ROOT), *args], text=True).strip()


def digest(path):
    """按原始字节计算文件的 SHA256。"""
    with path.open("rb") as fp:
        return hashlib.file_digest(fp, "sha256").hexdigest()


def json_file(path, data):
    """写入可移交的结构化验收凭据。"""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def source_url(version):
    """返回对应版本公开且固定的源码入口。"""
    return f"{GH}/blob/v{version}/docs/github-release.md"


def source_deps(root=ROOT):
    """解析发布工具现有的四份源码锁，不另建依赖清单。"""
    mod = ast.parse((root / "tools" / "release_assets.py").read_text(encoding="utf-8"))
    values = [
        ast.literal_eval(node.value)
        for node in mod.body
        if isinstance(node, ast.Assign)
        and any(isinstance(t, ast.Name) and t.id == "DEPS" for t in node.targets)
    ]
    fail_if(len(values) != 1, "One literal DEPS mapping is required.")
    pins = values[0]
    fail_if(set(pins) != {*PINNED_SOURCE_MAP, NB}, "New source dependencies require explicit review.")
    for url, expected in pins.values():
        fail_if(not url.startswith("https://") or not re.fullmatch(r"[0-9a-f]{64}", expected), "Invalid source pin.")
    return pins


def guard():
    """拒绝非主线、错误版本、已发布或已成功验收的重复任务。"""
    version = os.environ["EXPECTED_VERSION"]
    commit = os.environ["EXPECTED_SHA"]
    fail_if(not re.fullmatch(r"(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)", version), "Expected an explicit new X.Y.Z.")
    fail_if(not re.fullmatch(r"[0-9a-f]{40}", commit), "Full lowercase SHA required.")
    fail_if(os.environ["GITHUB_EVENT_NAME"] not in ("workflow_dispatch", "push") or os.environ["GITHUB_REF"] != "refs/heads/main", "Only approved main qualification is allowed.")
    fail_if(os.environ["GITHUB_REPOSITORY"] != REPO or os.environ["GITHUB_SHA"] != commit or git("rev-parse", "HEAD") != commit, "Frozen source does not match.")
    fail_if(git("status", "--porcelain", "--untracked-files=no"), "Dirty source checkout.")
    latest = git("ls-remote", "--heads", GH + ".git", "refs/heads/main")
    fail_if(latest != f"{commit}\trefs/heads/main", "main moved, so do not start matrix jobs.")
    fail_if(git("ls-remote", "--tags", GH + ".git", f"refs/tags/v{version}"), "The release tag already exists.")
    try:
        with urlopen(f"https://pypi.org/pypi/sindre-cgal/{version}/json", timeout=20):
            raise SystemExit("That version already exists on PyPI.")
    except HTTPError as exc:
        if exc.code != 404:
            raise
    queries = urlencode({"head_sha": commit, "per_page": 100})
    workflow = os.environ["GITHUB_WORKFLOW_REF"].split("/.github/workflows/", 1)[1].split("@", 1)[0]
    fail_if(workflow not in ("final-release-validation.yml", "publish-pypi.yml"), "Unexpected calling workflow.")
    req = Request(f"https://api.github.com/repos/{REPO}/actions/workflows/{workflow}/runs?{queries}",
                  headers={"Accept": "application/vnd.github+json", "Authorization": f"Bearer {os.environ['GH_TOKEN']}"})
    with urlopen(req, timeout=20) as response:
        previous = json.load(response)
    fail_if(previous.get("total_count", 0) > 100, "Cannot exhaustively prove there is no prior acceptance.")
    fail_if(any(row["conclusion"] == "success" for row in previous["workflow_runs"] if str(row["id"]) != os.environ["GITHUB_RUN_ID"]),
            "The exact commit already has a successful final run. Reuse its artifacts.")
    given = (ROOT / "src/sindre_cgal/__init__.py").read_text(encoding="utf-8")
    match = re.search(r"""^__version__\s*=\s*["']([^"']+)["']\s*$""", given, re.M)
    fail_if(match is None or match[1] != version, "Candidate package version is not the approved version.")
    meta = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    fail_if(meta["tool"]["bumpversion"]["current_version"] != version, "Bump-version metadata is stale.")
    fail_if(meta["project"]["urls"]["Source"] != source_url(version), "Wheel Source link must point to the version-pinned same-repo guide.")
    guide = (ROOT / "docs/github-release.md").read_text(encoding="utf-8")
    notice = (ROOT / "licenses/NOTICE.txt").read_text(encoding="utf-8")
    fail_if(source_url(version) not in notice or source_url(version) not in guide, "Missing fixed source guide link.")
    for url, sha in source_deps().values():
        fail_if(url not in guide or sha not in guide, "The public guide must cover all exact source archives.")
    public = Request(f"https://codeload.github.com/{REPO}/tar.gz/{commit}", method="HEAD")
    with urlopen(public, timeout=25) as response:
        fail_if(response.status != 200, "Cannot get the immutable wrapper archive anonymously.")
    print(f"Frozen release candidate: {version}, {commit}, {git('rev-parse', 'HEAD^{tree}')}")


def stage(parity):
    """校验公开源码与官方夹具，向构建目录仅复制所需头文件。"""
    ext = ROOT / "external"
    ext.mkdir(exist_ok=True)
    pins = source_deps()
    for name, (unpacked, destination, marker) in PINNED_SOURCE_MAP.items():
        fail_if(digest(parity / "downloads" / name) != pins[name][1], f"Bad public source: {name}")
        fail_if(not (parity / "deps" / unpacked / marker).is_file(), f"Incomplete headers: {name}")
        subtrees = {"boost": ("boost",), "eigen": ("Eigen", "unsupported"), "cgal-6.2.1": ("include",)}
        for sub in subtrees[destination]:
            shutil.copytree(parity / "deps" / unpacked / sub, ext / destination / sub)
    for line in (ROOT / "validation/upstream/fixtures.sha256").read_text(encoding="utf-8").splitlines():
        if line and not line.startswith("#"):
            hash_value, fixture = line.split("  ", 1)
            fail_if(digest(parity / "fixtures" / fixture) != hash_value, f"Bad upstream fixture: {fixture}")
    actual = sum(1 for line in (ROOT / "validation/upstream/fixtures.sha256").read_text().splitlines()
                 if line and not line.startswith("#"))
    fail_if(actual != FIXTURES, f"Expected exactly {FIXTURES} reference fixtures.")
    target = ext / NB
    url, expected = pins[NB]
    fail_if(target.exists(), "nanobind source archive must be fetched in this run.")
    with urlopen(url, timeout=60) as response, target.open("xb") as output:
        shutil.copyfileobj(response, output)
    fail_if(digest(target) != expected, "nanobind source hash mismatch.")
    json_file(ROOT / CANDIDATE / "source-inputs.json",
              {"source_commit": git("rev-parse", "HEAD"), "sources": pins, "fixture_count": actual})


def before_build(root):
    """从已校验的 nanobind 源码建立当前平台的构建环境。"""
    sdist = root / "external" / NB
    fail_if(digest(sdist) != source_deps(root)[NB][1], "Do not substitute a nanobind binary distribution.")
    for _, staged, marker in PINNED_SOURCE_MAP.values():
        fail_if(not (root / "external" / staged / marker).exists(), f"Missing staged source: {staged}")
    run(sys.executable, "-m", "pip", "install", "scikit-build-core==1.1.2", "cmake==4.5.1", "ninja==1.13.0")
    run(sys.executable, "-m", "pip", "install", "--force-reinstall", "--no-deps", "--no-index",
        "--no-build-isolation", sdist)
    fail_if(importlib.metadata.version("nanobind") != "3.1.0", "Unexpected local nanobind version.")


def verify_install():
    """验证 Python、架构、依赖和导入确实来自独立安装。"""
    fail_if(sys.implementation.name != "cpython" or sys.version_info[:2] != (3, 12) or struct.calcsize("P") != 8,
            "Expected 64-bit CPython 3.12.")
    obj = importlib.import_module("sindre_cgal")
    runtime = importlib.metadata.version("sindre-cgal")
    fail_if(runtime != obj.__version__ or not Path(obj.__file__).resolve().is_relative_to(Path(sys.prefix).resolve()),
            "The installed wheel, not an editable/native checkout, must satisfy imports.")
    fail_if(importlib.util.find_spec("compas_cgal") is not None, "Unexpected legacy import leakage.")
    run(sys.executable, "-m", "pip", "check")
    return runtime


def read_tests(xml, expected):
    """核对 JUnit 明细、计数及零跳过。"""
    parsed = ElementTree.parse(xml)
    tests = list(parsed.iter("testcase"))
    suites = list(parsed.iter("testsuite"))
    fail_if(len(tests) != expected or sum(int(s.attrib["tests"]) for s in suites) != expected
            or any(s.attrib.get(k, "0") != "0" for s in suites for k in ("errors", "failures", "skipped"))
            or any(s.find(k) is not None for s in tests for k in ("error", "failure", "skipped")), "Incomplete test gate.")
    return {"tests": len(tests), "failures": 0, "errors": 0, "skipped": 0, "junit_sha256": digest(xml)}


def project_tests(root, xml):
    """对独立环境中安装的 wheel 跑完整项目回归。"""
    verify_install()
    fail_if(not xml.parent.is_dir(), "Missing intentional JUnit evidence output.")
    fail_if(xml.exists(), "Unexpected second project test invocation.")
    with tempfile.TemporaryDirectory() as temp:
        run(sys.executable, "-m", "pytest", root / "tests", "--junitxml", xml, cwd=temp)
    read_tests(xml, NORMAL)


def wheel_proof(wheel, version, platform):
    """核验 wheel 文件身份、源码入口、逐文件摘要和原生模块列表。"""
    base = f"sindre_cgal-{version}-cp312-abi3-"
    filename = wheel.name
    if platform == "manylinux":
        good_tag = "manylinux_2_28_x86_64" in filename and filename.endswith(".whl")
    else:
        good_tag = platform == "windows" and filename.endswith("-win_amd64.whl")
    fail_if(not filename.startswith(base) or not good_tag, "Wrong tested wheel name or platform ABI.")
    key = f"sindre_cgal-{version}.dist-info/"
    with zipfile.ZipFile(wheel) as z:
        names = set(z.namelist())
        fail_if(len(names) != len(z.infolist()) or z.testzip(), "Broken or duplicated wheel members.")
        fail_if(any(PurePosixPath(k).is_absolute() or ".." in PurePosixPath(k).parts or "\\" in k for k in names),
                "Unsafe wheel member path.")
        names = {item.filename for item in z.infolist() if not item.is_dir()}
        meta = BytesParser().parsebytes(z.read(key + "METADATA"))
        fail_if(meta["Name"].lower().replace("_", "-") != "sindre-cgal" or meta["Version"] != version
                or f"Source, {source_url(version)}" not in meta.get_all("Project-URL", []), "Wrong wheel metadata.")
        whl_tags = BytesParser().parsebytes(z.read(key + "WHEEL")).get_all("Tag", [])
        fail_if(set(whl_tags) != {"cp312-abi3-" + p for p in filename[:-4].rsplit("-", 1)[1].split(".")}, "Wheel platform tag mismatch.")
        notices = ("LICENSE", *sorted(p.name for p in (ROOT / "licenses").glob("*.txt")))
        for item in notices:
            options = [k for k in names if k.startswith(key + "licenses/") and PurePosixPath(k).name == item]
            fail_if(len(options) != 1 or not z.read(options[0]), f"Missing wheel license: {item}")
            if item == "NOTICE.txt":
                fail_if(source_url(version) not in z.read(options[0]).decode("utf-8"), "Wheel notice lacks its fixed source link.")
        record = key + "RECORD"
        rows = list(csv.reader(io.StringIO(z.read(record).decode("utf-8"))))
        fail_if(len(rows) != len(names) or {r[0] for r in rows} != names, "Incomplete wheel RECORD.")
        for path, hashed, size in rows:
            if path == record:
                fail_if(hashed or size, "RECORD must omit its own digest.")
                continue
            binary = z.read(path)
            rawsha = base64.urlsafe_b64encode(hashlib.sha256(binary).digest()).decode("ascii").rstrip("=")
            fail_if(hashed != f"sha256={rawsha}" or size != str(len(binary)), f"Wheel RECORD mismatch: {path}")
        suffix = ".pyd" if platform == "windows" else ".so"
        native = sum(k.startswith("sindre_cgal/") and k.endswith(suffix) for k in names)
        fail_if(native != EXTENSIONS, f"Unexpected native module count: {native}")
        bundled = sorted(k for k in names if re.search(r"\.dll$|\.dylib$|\.so\.", k) or ".libs/" in k)
        fail_if(bool(bundled), f"Extra compiled runtime libraries must be explicitly source/licence-reviewed: {bundled}")
    return {"name": filename, "sha256": digest(wheel), "size_bytes": wheel.stat().st_size, "native_modules": native}


def official(tmp):
    """以同一 wheel 在新环境完成同输入官方数值对照。"""
    version = os.environ["EXPECTED_VERSION"]
    source = os.environ["EXPECTED_SHA"]
    fail_if(git("rev-parse", "HEAD") != source or git("status", "--porcelain", "--untracked-files=no"), "Source changed.")
    platform = os.environ["TARGET_PLATFORM"]
    wheel, = (ROOT / "wheelhouse").glob("*.whl")
    spec = wheel_proof(wheel, version, platform)
    out = ROOT / CANDIDATE
    basic = read_tests(out / "project.xml", NORMAL)
    run(sys.executable, "-m", "venv", tmp)
    py = tmp / ("Scripts/python.exe" if platform == "windows" else "bin/python")
    run(py, "-m", "pip", "install", wheel, "pytest==9.2.0")
    run(py, ROOT / "tools/final_release_gate.py", "installed-check", version, cwd=tmp)
    native_dir = Path(os.environ["SINDRE_CGAL_PARITY_BIN"])
    bins = sorted(p for p in native_dir.glob("*_oracle*") if p.is_file() and p.suffix in ("", ".exe"))
    fail_if(len(bins) != ORACLES, "Expected six independently built upstream reference programs.")
    xml = out / "official.xml"
    run(py, "-m", "pytest", ROOT / "validation/upstream/tests", "--junitxml", xml, cwd=tmp)
    original = read_tests(xml, UPSTREAM)
    fail_if(digest(wheel) != spec["sha256"], "Candidate changed during the official run.")
    shutil.copy2(wheel, out / wheel.name)
    json_file(out / "platform.json", {"commit": source, "tree": git("rev-parse", "HEAD^{tree}"),
              "version": version, "run": os.environ["GITHUB_RUN_ID"], "platform": platform, "wheel": spec,
              "project": basic, "official": original, "native_references": {p.name: digest(p) for p in bins}})


def seal(directory):
    """复验双平台工件并封存源码、测试与 wheel 摘要。"""
    source = os.environ["EXPECTED_SHA"]
    version = os.environ["EXPECTED_VERSION"]
    run_id = os.environ["GITHUB_RUN_ID"]
    tree = git("rev-parse", "HEAD^{tree}")
    fail_if(git("rev-parse", "HEAD") != source, "Seal job switched source.")
    manifests = {}
    for platform in ("manylinux", "windows"):
        path = directory / platform
        proven = json.loads((path / "platform.json").read_text(encoding="utf-8"))
        fail_if((proven["commit"], proven["tree"], proven["version"], proven["run"], proven["platform"])
                != (source, tree, version, run_id, platform), "Mismatched candidate provenance.")
        inputs = json.loads((path / "source-inputs.json").read_text(encoding="utf-8"))
        expected = {n: list(v) for n, v in source_deps().items()}
        fail_if(inputs != {"source_commit": source, "sources": expected, "fixture_count": FIXTURES},
                "Platform did not confirm all public source inputs.")
        fail_if(read_tests(path / "project.xml", NORMAL) != proven["project"]
                or read_tests(path / "official.xml", UPSTREAM) != proven["official"], "JUnit evidence mismatches.")
        wheel, = path.glob("*.whl")
        fail_if(wheel_proof(wheel, version, platform) != proven["wheel"], "The transferred wheel changed.")
        manifests[platform] = proven
    json_file(directory / "verdict.json", {"commit": source, "tree": tree, "version": version, "run": run_id,
                                          "platforms": manifests, "release_performed": False})


def main():
    """路由只读验收子命令。"""
    cmd, *args = sys.argv[1:]
    if cmd == "guard" and not args:
        guard()
    elif cmd == "stage" and len(args) == 1:
        stage(Path(args[0]))
    elif cmd == "before-build" and len(args) == 1:
        before_build(Path(args[0]))
    elif cmd == "project-tests" and len(args) == 2:
        project_tests(Path(args[0]), Path(args[1]))
    elif cmd == "installed-check" and len(args) == 1:
        fail_if(verify_install() != args[0], "Installed version mismatch.")
    elif cmd == "official" and len(args) == 1:
        official(Path(args[0]))
    elif cmd == "seal" and len(args) == 1:
        seal(Path(args[0]))
    else:
        raise SystemExit("Unknown validation-only subcommand.")


if __name__ == "__main__":
    main()
