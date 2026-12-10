"""独立解释器入口；只有工作进程导入和调用本次算法。"""

import importlib
import json
import pickle
import sys
import traceback
from pathlib import Path


def main():
    """逐项接收本地请求；将写完的结果原子替换到约定路径。"""
    for command in sys.stdin.buffer:
        directory = Path(json.loads(command))
        pending = directory / "pending"
        try:
            with (directory / "input").open("rb") as stream:
                algorithm, args, kwargs = pickle.load(stream)
            module, function = algorithm.split(":")
            result = getattr(importlib.import_module(module), function)(*args, **kwargs)
            with pending.open("wb") as stream:
                pickle.dump(("ok", result), stream, protocol=pickle.HIGHEST_PROTOCOL)
        except Exception as error:
            klass = type(error)
            with pending.open("wb") as stream:
                pickle.dump(("error", f"{klass.__module__}.{klass.__qualname__}", traceback.format_exc()), stream)
        pending.replace(directory / "output")


if __name__ == "__main__":
    main()
