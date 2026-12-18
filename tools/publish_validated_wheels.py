"""仅发布本次同一提交验收封存的两枚 wheel，并按原始字节验证公开下载。"""

import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from urllib.error import HTTPError
from urllib.error import URLError
from urllib.request import Request
from urllib.request import urlopen

from final_release_gate import REPO
from final_release_gate import digest
from final_release_gate import fail_if
from final_release_gate import git
from final_release_gate import source_url


def public_json(url):
    """从匿名 HTTPS 端点读取公开元数据。"""
    with urlopen(Request(url, headers={"User-Agent": "sindre-cgal-release-check"}), timeout=45) as response:
        return json.load(response)


def fetch_digest(url):
    """计算匿名下载所得完整内容的摘要。"""
    with urlopen(Request(url, headers={"User-Agent": "sindre-cgal-release-check"}), timeout=120) as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def cli(*args):
    """只通过当前发布任务的最小仓库权限执行 GitHub 官方 CLI。"""
    return subprocess.check_output(["gh", *map(str, args)], text=True).strip()


def expected():
    """读取 seal 作业生成的双平台发布凭据，拒绝跨提交、跨运行或多余文件。"""
    version = os.environ["EXPECTED_VERSION"]
    sha = os.environ["EXPECTED_SHA"]
    run = os.environ["GITHUB_RUN_ID"]
    fail_if(os.environ["GITHUB_REPOSITORY"] != REPO or os.environ["GITHUB_REF"] != "refs/heads/main"
            or git("rev-parse", "HEAD") != sha, "Wrong repository, branch or frozen commit.")
    intent = json.loads(Path(f"release/v{version}.json").read_text(encoding="utf-8"))
    fail_if(intent != {"qualification_revision": 2, "distribution": "sindre-cgal", "version": version, "platforms": ["manylinux", "windows"],
                       "python": "3.12", "assets": "tested-wheels-only"}, "Missing explicit release intent.")
    obj = json.loads(Path("qualification-seal/verdict.json").read_text(encoding="utf-8"))
    fail_if((obj["commit"], obj["version"], obj["run"], obj["tree"]) != (sha, version, run, git("rev-parse", "HEAD^{tree}"))
            or set(obj["platforms"]) != {"manylinux", "windows"}, "Evidence differs from the checkout.")
    return version, sha, {p: row["wheel"] for p, row in obj["platforms"].items()}


def stage(wheels):
    """将与封存摘要一致的 wheel 复制到专用发布目录。"""
    output = Path("publish-wheels")
    output.mkdir(exist_ok=False)
    for platform, info in wheels.items():
        src, = Path("qualification-seal", platform).glob("*.whl")
        fail_if(src.name != info["name"] or digest(src) != info["sha256"], "Staging digest mismatch.")
        shutil.copyfile(src, output / src.name)
    fail_if(len(list(output.iterdir())) != 2, "Exactly two wheels required.")


def github(version, sha, wheels):
    """验收后建立精确标签、核对草稿附件，最后公开；不替换已有文件。"""
    tag = "v" + version
    gh_repo = "https://github.com/" + REPO
    tagref = git("ls-remote", "--tags", gh_repo + ".git", "refs/tags/" + tag)
    if not tagref:
        cli("api", "--method", "POST", f"repos/{REPO}/git/refs", "-f", "ref=refs/tags/" + tag, "-f", "sha=" + sha)
    fail_if(git("ls-remote", "--tags", gh_repo + ".git", "refs/tags/" + tag) != f"{sha}\trefs/tags/{tag}", "Wrong tag.")
    # 先实际匿名取回固定源码说明；只有同一标签可被用户读取后，才公开 wheel。
    fail_if(fetch_digest(f"https://raw.githubusercontent.com/{REPO}/{tag}/docs/github-release.md")
            != digest(Path("docs/github-release.md")), "Anonymous tagged source notice differs.")
    by_name = {w["name"]: w for w in wheels.values()}
    notes = [f"适用于 CPython 3.12 的 Windows x64 与 Linux x86_64。冻结提交：{sha}。",
             "每个平台均从同一枚 wheel 干净安装：项目回归 3390 项、原版 CGAL 同输入对照 85 项，均无跳过。",
             f"[对应源码及构建说明]({source_url(version)}) · [API 文档]({gh_repo}/blob/{tag}/docs/api/index.md)",
             f"[验收与发布记录]({gh_repo}/actions/runs/{os.environ['GITHUB_RUN_ID']})", "SHA256：",
             *[f"- `{w['name']}`：`{w['sha256']}`" for w in wheels.values()]]
    check = subprocess.run(["gh", "release", "view", tag, "--json", "isDraft,tagName,assets"], text=True, capture_output=True)
    if check.returncode:
        if "release not found" not in check.stderr.lower():
            raise RuntimeError(check.stderr)
        cli("release", "create", tag, "--draft", "--verify-tag", "--target", sha, "--title", "sindre-cgal " + tag,
            "--notes", "\n\n".join(notes))
    status = json.loads(cli("release", "view", tag, "--json", "isDraft,assets,tagName"))
    fail_if(status["tagName"] != tag or any(a["name"] not in by_name for a in status["assets"]), "Unexpected asset.")
    present = {a["name"] for a in status["assets"]}
    missing = sorted(set(by_name) - present)
    fail_if(not status["isDraft"] and bool(missing), "Do not modify an existing public release.")
    if missing:
        cli("release", "upload", tag, *[Path("publish-wheels") / name for name in missing])
    out = Path("verify-release-downloads")
    out.mkdir(exist_ok=False)
    cli("release", "download", tag, "--dir", out)
    fail_if({p.name for p in out.iterdir()} != set(by_name), "Release does not contain exactly two wheels.")
    for name, info in by_name.items():
        fail_if(digest(out / name) != info["sha256"], "Downloaded release asset digest differs.")
    if status["isDraft"]:
        cli("release", "edit", tag, "--draft=false")
    fail_if(json.loads(cli("release", "view", tag, "--json", "isDraft"))["isDraft"], "Release still private.")


def public(version, sha, wheels):
    """匿名校对 GitHub、PyPI 的精确版本、文件与实际可下载的 SHA256。"""
    gh = "https://api.github.com/repos/" + REPO
    tag = "v" + version
    fail_if(public_json(f"{gh}/git/ref/tags/{tag}")["object"]["sha"] != sha, "Wrong public tag.")
    rel = public_json(f"{gh}/releases/tags/{tag}")
    fail_if(rel["draft"] or rel["prerelease"], "Not an ordinary public release.")
    for attempt in range(16):
        try:
            pq = public_json(f"https://pypi.org/pypi/sindre-cgal/{version}/json")
            if len(pq.get("urls", [])) == 2:
                break
        except HTTPError as exc:
            if exc.code not in (404, 502, 503):
                raise
        except URLError:
            if attempt == 15:
                raise
        if attempt < 15:
            time.sleep(8)
    else:
        raise SystemExit("PyPI index did not expose the validated pair in time.")
    fail_if(pq["info"]["version"] != version or pq["info"]["project_urls"].get("Source") != source_url(version),
            "Incorrect published package metadata.")
    expect = {v["name"]: v["sha256"] for v in wheels.values()}
    gh_urls = {a["name"]: a["browser_download_url"] for a in rel["assets"] if a["state"] == "uploaded"}
    fail_if(len(rel["assets"]) != 2 or set(gh_urls) != set(expect), "GitHub filenames differ from acceptance.")
    py_urls = {a["filename"]: a["url"] for a in pq["urls"] if not a["yanked"] and a["packagetype"] == "bdist_wheel"}
    fail_if(set(py_urls) != set(expect), "PyPI filenames differ from acceptance.")
    for name, sha256 in expect.items():
        for url in (gh_urls[name], py_urls[name]):
            fail_if(fetch_digest(url) != sha256, "Public download hash differs: " + url)
            print(f"{name}  {sha256}  {url}", flush=True)


if __name__ == "__main__":
    command, = sys.argv[1:]
    frozen_version, frozen_sha, frozen_wheels = expected()
    if command == "stage":
        stage(frozen_wheels)
    elif command == "github":
        github(frozen_version, frozen_sha, frozen_wheels)
    elif command == "public":
        public(frozen_version, frozen_sha, frozen_wheels)
    else:
        raise SystemExit("Expected stage, github or public.")
