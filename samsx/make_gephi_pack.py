"""[已合并] Gephi CSV 导入包现在是 `samsx.gephi --only packs`。

保留这个转发文件是为了让旧命令 `python -m samsx.make_gephi_pack` 仍然可用；
新代码请直接用 `python -m samsx.cli gephi --only packs`。
"""

from __future__ import annotations

import sys

from . import gephi


def main() -> int:
    print("[提示] samsx.make_gephi_pack 已并入 samsx.gephi（--only packs）",
          file=sys.stderr)
    return gephi.main(["--only", "packs"])


if __name__ == "__main__":
    raise SystemExit(main())
