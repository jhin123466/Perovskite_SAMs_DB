"""[已合并] 带布局的 GEXF 现在是 `samsx.gephi --only gexf`。

保留这个转发文件是为了让旧命令 `python -m samsx.make_gephi_gexf` 仍然可用；
新代码请直接用 `python -m samsx.cli gephi --only gexf`。
"""

from __future__ import annotations

import sys

from . import gephi


def main() -> int:
    print("[提示] samsx.make_gephi_gexf 已并入 samsx.gephi（--only gexf）",
          file=sys.stderr)
    return gephi.main(["--only", "gexf"])


if __name__ == "__main__":
    raise SystemExit(main())
