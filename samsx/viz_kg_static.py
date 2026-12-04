"""[已合并] 出版级静态图现在是 `samsx.viz_kg --only static`。

保留这个转发文件是为了让旧命令 `python -m samsx.viz_kg_static` 仍然可用；
新代码请直接用 `python -m samsx.cli viz --only static`。
"""

from __future__ import annotations

import sys

from . import viz_kg


def main() -> int:
    print("[提示] samsx.viz_kg_static 已并入 samsx.viz_kg（--only static）",
          file=sys.stderr)
    return viz_kg.main(["--only", "static"])


if __name__ == "__main__":
    raise SystemExit(main())
