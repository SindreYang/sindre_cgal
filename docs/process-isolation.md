# 在独立进程执行 CGAL 算法

如果宿主进程还运行着 Web 服务或桌面界面，建议统一由应用的算法入口调用隔离池，而不是在宿主直接执行原生绑定。现有直接调用不受影响。

```python
import numpy as np

from compas_cgal.isolation import AlgorithmTimeoutError
from compas_cgal.isolation import IsolatedAlgorithmPool
from compas_cgal.isolation import RemoteAlgorithmError
from compas_cgal.isolation import WorkerCrashedError

mesh = (
    np.array([[0., 0., 0.], [2., 0., 0.], [0., 3., 0.]]),
    np.array([[0, 1, 2]], dtype=np.int32),
)

# 服务启动时建一个池，重复使用；服务关停时关闭。
with IsolatedAlgorithmPool(max_workers=2, timeout=120) as pool:
    area = pool.submit("compas_cgal.measure:mesh_area", mesh)
    normals = pool.submit("compas_cgal.measure:get_mesh_normals", mesh)
    for result in (area, normals):
        try:
            print(result.result())
        except (WorkerCrashedError, AlgorithmTimeoutError, RemoteAlgorithmError) as error:
            print(error)
```

- `run` 同步等待，`submit` 返回标准 `Future`。每个进程一次运行一项，最多同时运行 `max_workers` 项。
- C++ 异常退出只影响所在任务：返回 `WorkerCrashedError`，包含 PID 和退出码；下一次任务按需补起进程，不自动重试造成崩溃的输入。
- 超时会真正终止该进程，返回 `AlgorithmTimeoutError`。超时覆盖启动、导入、运算和结果写入，不包含排队及调用侧的序列化。Python 侧校验异常返回带类型和远端调用栈的 `RemoteAlgorithmError`，进程仍可复用。
- 函数需可通过 `module:function` 导入。函数参数和结果可直接使用 NumPy 数组；含原生句柄的对象应在同一项任务内部创建、查询和释放。宿主动态修改的 `sys.path` 不会自动传播，应用入口应正常安装或放在 `PYTHONPATH` 中。
- 进程之间用仅本机任务可见的临时文件交换数据，完成后自动清理；不是零拷贝。对于大型网格，按 CPU、内存和临时目录容量设置并发数。提交后不要修改输入数组，直至任务结束。
- 这是原生崩溃隔离，不是安全沙箱。只传入可信的函数和数据；不用于保护宿主免受恶意代码、机器级内存耗尽或系统故障。算法不应自行启动外部子进程。
