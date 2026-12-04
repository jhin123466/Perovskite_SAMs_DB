"""[已合并] ECharts 交互图现在是 `samsx.viz_kg --only interactive`。

保留这个转发文件是为了让旧命令 `python -m samsx.viz_kg_interactive` 仍然可用；
新代码请直接用 `python -m samsx.cli viz --only interactive`。
"""

from __future__ import annotations

import sys

from . import viz_kg


def main() -> int:
    print("[提示] samsx.viz_kg_interactive 已并入 samsx.viz_kg"
          "（--only interactive）", file=sys.stderr)
    return viz_kg.main(["--only", "interactive"])


if __name__ == "__main__":
    raise SystemExit(main())
