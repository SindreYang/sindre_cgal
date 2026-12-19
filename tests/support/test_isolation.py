"""验收解释器隔离、独立补位、并行运行及已有 NumPy 算法接口。"""

import os
import site
from pathlib import Path
import time

import numpy as np
import pytest

from sindre_cgal.isolation import AlgorithmTimeoutError
from sindre_cgal.isolation import IsolatedAlgorithmPool
from sindre_cgal.isolation import RemoteAlgorithmError
from sindre_cgal.isolation import WorkerCrashedError


@pytest.fixture
def worker_targets(tmp_path, monkeypatch):
    """将故障注入限制在测试模块；发行包不包含崩溃开关。"""
    target_dir = tmp_path / "算法测试"
    target_dir.mkdir()
    (target_dir / "_cgal_test_worker.py").write_text(
        """
import os
from pathlib import Path
import time

if os.name == "posix":
    import resource
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
elif os.name == "nt":
    import ctypes
    ctypes.windll.kernel32.SetErrorMode(0x0002)

def hold(started, release):
    Path(started).write_text(str(os.getpid()))
    while not Path(release).exists():
        time.sleep(0.01)
    return os.getpid()

def invalid():
    raise ValueError("test validation message")

def unpicklable_result():
    return lambda: None
""",
        encoding="utf-8",
    )
    previous = os.environ.get("PYTHONPATH")
    search = [str(target_dir)] + ([previous] if previous else [])
    monkeypatch.setenv("PYTHONPATH", os.pathsep.join(search))
    monkeypatch.setenv("TMPDIR", str(target_dir))
    monkeypatch.setenv("TEMP", str(target_dir))
    return target_dir


def _wait_for_file(path, future):
    deadline = time.monotonic() + 10
    while time.monotonic() < deadline:
        if future.done():
            assert future.result() is None
        if path.exists() and (pid := path.read_text()):
            return int(pid)
        time.sleep(0.01)
    pytest.fail(f"Worker did not start: {path.name}")


def test_abort_does_not_stop_another_busy_worker(worker_targets):
    """真 abort 只损失当前 worker，另一项任务不取消、不重启。"""
    started = worker_targets / "started"
    release = worker_targets / "release"
    with IsolatedAlgorithmPool(2, timeout=15) as pool:
        busy = pool.submit("_cgal_test_worker:hold", started, release)
        try:
            busy_pid = _wait_for_file(started, busy)
            idle_pid = pool.run("os:getpid")
            assert busy_pid != idle_pid != os.getpid()
            # 在同一 worker 导入测试工具，设置系统的无交互故障处理模式。
            with pytest.raises(RemoteAlgorithmError):
                pool.run("_cgal_test_worker:invalid")
            with pytest.raises(WorkerCrashedError) as failure:
                pool.run("os:abort")
            assert failure.value.pid == idle_pid
            if os.name == "posix":
                assert failure.value.exitcode != 0
            assert not busy.done()
            replacement_pid = pool.run("os:getpid")
            assert replacement_pid not in {idle_pid, busy_pid, os.getpid()}
        finally:
            release.touch()
        assert busy.result(5) == busy_pid


def test_timeout_recovers_and_clears_temp_files(worker_targets, monkeypatch):
    import tempfile

    monkeypatch.setattr(tempfile, "tempdir", str(worker_targets))
    with IsolatedAlgorithmPool(1, timeout=2.0) as pool:
        pid = pool.run("os:getpid")
        started = worker_targets / "started"
        with pytest.raises(AlgorithmTimeoutError, match="exceeded"):
            pool.run("_cgal_test_worker:hold", started, worker_targets / "never")
        assert int(started.read_text()) == pid
        assert pool.run("os:getpid") != pid
    assert not list(Path(worker_targets).glob("cgal-job-*"))


def test_algorithm_errors_keep_worker_and_traceback(worker_targets):
    with IsolatedAlgorithmPool(1) as pool:
        pid = pool.run("os:getpid")
        with pytest.raises(RemoteAlgorithmError, match="test validation message") as failure:
            pool.run("_cgal_test_worker:invalid")
        assert failure.value.remote_type == "builtins.ValueError"
        assert "in invalid" in failure.value.remote_traceback
        with pytest.raises(RemoteAlgorithmError, match="lambda"):
            pool.run("_cgal_test_worker:unpicklable_result")
        assert pool.run("os:getpid") == pid
        assert pool.run("site:getsitepackages") == site.getsitepackages()


def test_input_validation_and_shutdown():
    with pytest.raises(ValueError, match="positive integer"):
        IsolatedAlgorithmPool(0)
    with pytest.raises(ValueError, match="positive and finite"):
        IsolatedAlgorithmPool(timeout=float("nan"))
    with IsolatedAlgorithmPool(1) as pool:
        with pytest.raises(ValueError, match="module:function"):
            pool.submit("invalid")
        with pytest.raises(TypeError, match="module:function"):
            pool.submit(os.getpid)
        assert pool.run("builtins:pow", 2, 3) == 8
    pool.shutdown()
    with pytest.raises(RuntimeError, match="after shutdown"):
        pool.submit("os:getpid")


def test_installed_native_cgal_numpy_algorithm():
    from sindre_cgal.measure import mesh_area

    vertices = np.asfortranarray([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 3.0, 0.0]])
    faces = np.array([[0, 1, 2]], dtype=np.int32)
    expected = mesh_area((vertices, faces))
    with IsolatedAlgorithmPool(2) as pool:
        futures = [pool.submit("sindre_cgal.measure:mesh_area", (vertices, faces)) for _ in range(6)]
        assert [future.result(15) for future in futures] == [expected] * 6
        numpy_result = pool.run("sindre_cgal.measure:get_face_areas", (vertices, faces))
        np.testing.assert_array_equal(numpy_result, [3.0])
    assert expected == pytest.approx(3.0)
