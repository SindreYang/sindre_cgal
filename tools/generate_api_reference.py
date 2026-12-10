"""从 Python 源码生成公开签名，不加载原生扩展。"""

import ast
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TARGET = ROOT / "docs" / "api" / "reference.md"


def signature(node):
    """生成调用签名。"""
    args = ast.unparse(node.args)
    returns = f" -> {ast.unparse(node.returns)}" if node.returns else ""
    return f"{node.name}({args}){returns}"


def summary(node):
    """提取第一段说明的首行。"""
    doc = ast.get_docstring(node)
    return doc.splitlines()[0].replace("|", "\\|") if doc else ""


def reference():
    """列出公开定义、类的方法和属性；不重复列出导入符号。"""
    lines = [
        "# Python API 签名",
        "",
        "下列签名由当前发行源码生成。详细参数、拓扑前置条件和异常见链接内的函数文档。",
        "",
    ]
    modules = sorted((ROOT / "src" / "sindre_cgal").glob("[!_]*.py"))
    anchors = []
    blocks = []
    for path in modules:
        tree = ast.parse(path.read_text(encoding="utf-8"))
        members = [node for node in tree.body if isinstance(node, (ast.FunctionDef, ast.ClassDef)) and not node.name.startswith("_")]
        module = f"sindre_cgal.{path.stem}"
        heading = f"## {module}"
        ref = "main" if path.stem == "isolation" else "releases/pypi-v1.0.0"
        href = f"https://github.com/SindreYang/sindre_cgal/blob/{ref}/src/sindre_cgal/{path.name}"
        anchors.append(f"- [{module}](#{module.replace('.', '-')})")
        block = [f'<a id="{module.replace(chr(46), chr(45))}"></a>', "", heading, "", f"[源码与参数说明]({href})", ""]
        if not members:
            block.extend(["本模块提供类型别名等支撑，请参阅源码。", ""])
        for node in members:
            if isinstance(node, ast.FunctionDef):
                block.extend([f"- `{signature(node)}` {summary(node)}".rstrip()])
                continue
            block.append(f"- 类 `{node.name}` {summary(node)}".rstrip())
            for method in node.body:
                if isinstance(method, ast.FunctionDef) and (method.name == "__init__" or not method.name.startswith("_")):
                    block.append(f"  - `{signature(method)}` {summary(method)}".rstrip())
        blocks.extend([*block, ""])
    return "\n".join([*lines, *anchors, "", *blocks]).rstrip() + "\n"


if __name__ == "__main__":
    result = reference()
    if "--check" in sys.argv:
        if not TARGET.exists() or TARGET.read_text(encoding="utf-8") != result:
            raise SystemExit("API 参考未同步，请运行 python tools/generate_api_reference.py")
    else:
        TARGET.write_text(result, encoding="utf-8")
