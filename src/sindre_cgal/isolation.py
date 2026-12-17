"""运行原生算法的隔离进程池；调用方仅交换可信、可序列化的数据。"""

import json
import math
import os
import pickle
import subprocess
import sys
import time
from concurrent.futures import Executor
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from queue import SimpleQueue
from tempfile import TemporaryDirectory
from threading import Lock
from threading import Thread

_SINGLE_TASK_WORKER = False


def _is_single_task_worker():
    """供必须隔离全局状态的原生入口确认当前只执行一次，非权限检测。"""
    return _SINGLE_TASK_WORKER


def _checked_timeout(timeout):
    timeout = float(timeout)
    if not math.isfinite(timeout) or timeout <= 0:
        raise ValueError("timeout must be positive and finite")
    return timeout


def _checked_job(algorithm, args, kwargs):
    if not isinstance(algorithm, str):
        raise TypeError("algorithm must be a module:function string")
    module, sep, function = algorithm.partition(":")
    if not sep or not all(part.isidentifier() for part in module.split(".")) or not function.isidentifier():
        raise ValueError("algorithm must have the form module:function")
    return algorithm, args, kwargs


class WorkerCrashedError(RuntimeError):
    """工作进程提前退出；该任务未重试。"""

    def __init__(self, algorithm, pid, exitcode):
        self.algorithm = algorithm
        self.pid = pid
        self.exitcode = exitcode
        if exitcode is not None and exitcode < 0 and sys.platform != "win32":
            status = f"signal {-exitcode}"
        elif exitcode is not None and sys.platform == "win32":
            status = f"exit code 0x{exitcode & 0xFFFFFFFF:08X}"
        else:
            status = f"exit code {exitcode}"
        super().__init__(f"{algorithm}: worker {pid} stopped ({status})")


class AlgorithmTimeoutError(TimeoutError):
    """本次任务超时；出问题的工作进程已被结束。"""


class RemoteAlgorithmError(RuntimeError):
    """工作进程报告的 Python 错误；原错误类型与调用栈保留为文本。"""

    def __init__(self, algorithm, remote_type, remote_traceback):
        self.algorithm = algorithm
        self.remote_type = remote_type
        self.remote_traceback = remote_traceback
        super().__init__(f"{algorithm}: {remote_type}\n{remote_traceback}")


def _start_worker(*, once=False):
    """启动可直接回收的解释器；在 Windows 虚拟环境中跳过 PID 不同的转发器。"""
    executable = sys.executable
    env = None
    if sys.platform == "win32":
        base_executable = getattr(sys, "_base_executable", executable)
        if base_executable and base_executable != executable:
            # 与 CPython 3.12 multiprocessing 的 Windows spawn 一致：
            # 直接启动实际解释器，同时保留当前虚拟环境的导入及 sys.prefix。
            env = os.environ.copy()
            env["__PYVENV_LAUNCHER__"] = executable
            executable = base_executable
    command = [executable, "-m", "sindre_cgal._isolated_worker"]
    if once:
        command.append("--single-task")
    return subprocess.Popen(
        command,
        env=env,
        stdin=subprocess.PIPE,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )


class _Lane:
    """单任务通道；只由领取该通道的调度线程使用。"""

    def __init__(self):
        self.process = None

    def stop(self):
        if self.process is None:
            return
        process = self.process
        try:
            if process.poll() is None:
                process.kill()
            process.wait()
        finally:
            process.stdin.close()
            self.process = None

    def execute(self, job, timeout, *, once=False):
        algorithm = job[0]
        with TemporaryDirectory(prefix="cgal-job-") as temp:
            directory = Path(temp)
            with (directory / "input").open("wb") as stream:
                pickle.dump(job, stream, protocol=pickle.HIGHEST_PROTOCOL)
            deadline = time.monotonic() + timeout
            if self.process is not None and self.process.poll() is not None:
                self.stop()
            if self.process is None:
                self.process = _start_worker(once=True) if once else _start_worker()
            process = self.process
            try:
                process.stdin.write(json.dumps(str(directory)).encode("ascii") + b"\n")
                process.stdin.flush()
                # 结果仅在工作进程完整写入后原子发布；监控线程不会卡在半条消息上。
                result = directory / "output"
                while not result.exists():
                    if process.poll() is not None:
                        if result.exists():
                            break
                        raise WorkerCrashedError(algorithm, process.pid, process.returncode)
                    remaining = deadline - time.monotonic()
                    if remaining <= 0:
                        raise AlgorithmTimeoutError(f"{algorithm}: worker {process.pid} exceeded {timeout:g}s")
                    time.sleep(min(0.01, remaining))
                if once and time.monotonic() > deadline:
                    raise AlgorithmTimeoutError(f"{algorithm}: worker {process.pid} exceeded {timeout:g}s")
                with result.open("rb") as stream:
                    response = pickle.load(stream)
            except BrokenPipeError as error:
                self.stop()
                raise WorkerCrashedError(algorithm, process.pid, process.returncode) from error
            except BaseException:
                self.stop()
                raise
        if response[0] == "error":
            raise RemoteAlgorithmError(algorithm, *response[1:])
        return response[1]


class IsolatedAlgorithmPool(Executor):
    """复用独立工作进程；每个进程一次只处理一项，崩溃或超时不影响其他通道。

    使用 context manager 保证关停；submit 返回标准 Future。
    timeout 从任务开始发送给工作进程前计，不含排队和调用侧的数据序列化。
    仅用于可信本地函数和数据，不是运行不可信代码的安全沙箱。
    """

    def __init__(self, max_workers=2, *, timeout=120.0):
        self._timeout = _checked_timeout(timeout)
        if type(max_workers) is not int or max_workers < 1:
            raise ValueError("max_workers must be a positive integer")
        self._lanes = SimpleQueue()
        for _ in range(max_workers):
            self._lanes.put(_Lane())
        self._executor = ThreadPoolExecutor(max_workers=max_workers, thread_name_prefix="cgal-isolated")
        self._max_workers = max_workers
        self._shutdown_lock = Lock()

    def submit(self, algorithm, /, *args, **kwargs):
        """提交 module:function；参数和返回值可直接使用普通 NumPy 数组。"""
        return self._executor.submit(self._execute, _checked_job(algorithm, args, kwargs))

    def _execute(self, job):
        lane = self._lanes.get()
        try:
            return lane.execute(job, self._timeout)
        finally:
            self._lanes.put(lane)

    def run(self, algorithm, /, *args, **kwargs):
        """同步执行；适合单项调用，批量并行使用 submit。"""
        return self.submit(algorithm, *args, **kwargs).result()

    @staticmethod
    def run_once(algorithm, /, *args, timeout=120.0, **kwargs):
        """在新解释器里只执行一个可信任务，返回后总是回收该进程。

        复用任务协议及子进程的独立 stdout/stderr；不改变父进程流。
        调用线程同步等待；若它收到 Ctrl+C/KeyboardInterrupt，或任务超时、
        崩溃，则结束并回收本进程，不等待复用池线程。timeout 为执行时限，
        不计调用侧输入序列化；保留异常类型，不自动重试。
        """
        job = _checked_job(algorithm, args, kwargs)
        limit = _checked_timeout(timeout)
        lane = _Lane()
        try:
            return lane.execute(job, limit, once=True)
        finally:
            lane.stop()

    def shutdown(self, wait=True, *, cancel_futures=False):
        """关闭池；wait=False 时仍会在已领取任务结束后回收进程。"""
        self._executor.shutdown(wait=wait, cancel_futures=cancel_futures)
        if wait:
            self._stop_lanes()
        else:
            # Executor 可能仍在处理已排队任务，待它退出后再回收通道。
            Thread(target=self._finish_shutdown, name="cgal-isolated-shutdown").start()

    def _finish_shutdown(self):
        self._executor.shutdown(wait=True)
        self._stop_lanes()

    def _stop_lanes(self):
        with self._shutdown_lock:
            lanes = [self._lanes.get() for _ in range(self._max_workers)]
            try:
                for lane in lanes:
                    lane.stop()
            finally:
                for lane in lanes:
                    self._lanes.put(lane)
