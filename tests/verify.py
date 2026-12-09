#!/usr/bin/env python3
"""端到端验收：CLI(JSON ABI) 与 HTTP 服务(ctypes->C++ 库) 两条链路。
仅使用 Python 标准库。用法： python3 tests/verify.py
"""
from __future__ import annotations

import json
import os
import socket
import subprocess
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CLI = ROOT / "build" / "sandbox-cli"
LIB = ROOT / "build" / "libsandbox.so"
SERVER = ROOT / "service" / "server.py"

FAILURES: list[str] = []


def check(cond: bool, msg: str) -> None:
    print(("  PASS " if cond else "  FAIL ") + msg)
    if not cond:
        FAILURES.append(msg)


def run_cli(body: str | bytes | None = None, file: Path | None = None,
            recharge: bool = False) -> tuple[int, dict | None, str]:
    args = [str(CLI)] + (["--recharge"] if recharge else [])
    if file is not None:
        p = subprocess.run(args + [str(file)], capture_output=True, text=True, timeout=120)
    else:
        data = body if isinstance(body, str) else body.decode()
        p = subprocess.run(args, input=data, capture_output=True, text=True, timeout=120)
    try:
        parsed = json.loads(p.stdout)
    except json.JSONDecodeError:
        parsed = None
    return p.returncode, parsed, p.stderr


def check_official_payload(label: str, d: dict) -> None:
    check(d.get("ok") is True, f"{label}: ok=true")
    groups = d.get("groups") or d.get("results")
    check(isinstance(groups, list) and len(groups) == 1, f"{label}: one group")
    if not groups:
        return
    g = groups[0]
    heads = g["heads"]
    flows = g["actual_flows"]
    walls = g["wall_flows"]
    check(0.77 - 1e-9 <= heads[0] <= 0.81 + 1e-9,
          f"{label}: front head {heads[0]:.6f} in [0.77,0.81]")
    check(1.57 - 1e-9 <= flows[1] <= 1.75 + 1e-9,
          f"{label}: rear flow {flows[1]:.6f} in [1.57,1.75]")
    check(abs(flows[0]) < 1e-6, f"{label}: front flow ~0 ({flows[0]})")
    check(abs(heads[1] - 0.5) < 1e-6, f"{label}: rear head == 0.5 ({heads[1]})")
    check(abs(g["balance_error"]) <= 1e-4,
          f"{label}: balance {g['balance_error']:.2e} <= 1e-4")
    check(abs(sum(walls) - sum(flows)) <= 1e-4, f"{label}: wall sum == pump sum")
    check(all(w >= -1e-9 for w in walls), f"{label}: wall recharge nonnegative {walls}")
    check(abs(walls[2] - walls[3]) < 1e-8, f"{label}: south==north symmetry")
    modes = [w["mode"] for w in g["wells"]]
    check(modes == ["stopped", "threshold"], f"{label}: modes {modes}")


def test_cli() -> None:
    print("\n== CLI / C++ JSON ABI ==")
    if not CLI.exists():
        check(False, f"CLI built at {CLI} (run make)")
        return
    rc, d, err = run_cli(file=ROOT / "examples" / "example_request.json")
    check(rc == 0, f"example CLI exit 0 (rc={rc}, stderr={err[:200]})")
    if d:
        check_official_payload("CLI/example.json", d)

    # 别名 schema（well_centers / pump_groups / target_flows / stop_heads）
    alias = json.dumps({
        "cells_per_side": 128,
        "well_centers": [[0.375, 0.5], [0.625, 0.5]],
        "pump_groups": [{"target_flows": [3, 3], "stop_heads": [0.95, 0.5]}],
    })
    rc, d, _ = run_cli(alias)
    check(rc == 0 and d and d.get("ok"), "CLI alias schema accepted")
    if d:
        check_official_payload("CLI/aliases", d)

    # 32 组批量
    rc, d, _ = run_cli(file=ROOT / "examples" / "multi_groups.json")
    check(rc == 0 and d and d.get("ok"), "multi_groups.json (4 groups) ok")

    # 整单报错
    bad_cases = [
        ("touching", {"n": 128, "wells": [[1 / 16, 0.5], [0.625, 0.5]],
                      "groups": [{"target": [3, 3], "stop_head": [0.95, 0.5]}]},
         "WELL_TOUCHING_WALL", 2),
        ("out-of-bounds", {"n": 128, "wells": [[0.02, 0.5], [0.625, 0.5]],
                           "groups": [{"target": [3, 3], "stop_head": [0.95, 0.5]}]},
         "WELL_OUT_OF_BOUNDS", 2),
        ("collision", {"n": 128, "wells": [[0.375, 0.5], [0.4375, 0.5]],
                       "groups": [{"target": [3, 3], "stop_head": [0.95, 0.5]}]},
         "WELLS_COLLIDING", 2),
        ("bad-n", {"n": 48, "wells": [[0.375, 0.5], [0.625, 0.5]],
                   "groups": [{"target": [3, 3], "stop_head": [0.95, 0.5]}]},
         "INVALID_GRID", 2),
        ("bad-target", {"n": 128, "wells": [[0.375, 0.5], [0.625, 0.5]],
                        "groups": [{"target": [6, 3], "stop_head": [0.5, 0.5]}]},
         "INVALID_TARGET", 2),
        ("bad-stop", {"n": 128, "wells": [[0.375, 0.5], [0.625, 0.5]],
                      "groups": [{"target": [3, 3], "stop_head": [1.2, 0.5]}]},
         "INVALID_STOP_HEAD", 2),
        ("no-groups", {"n": 128, "wells": [[0.375, 0.5], [0.625, 0.5]], "groups": []},
         "INVALID_GROUPS", 2),
    ]
    for label, payload, code, expect_rc in bad_cases:
        rc, d, _ = run_cli(json.dumps(payload))
        check(rc == expect_rc and d is not None and d.get("ok") is False
              and d.get("error_code") == code,
              f"CLI error {label}: rc={rc} code={d.get('error_code') if d else None}")
    rc, d, _ = run_cli("not-json-at-all")
    check(rc == 2 and d and d.get("error_code") == "INVALID_JSON", "CLI invalid JSON rejected")


def check_recharge_payload(label: str, d: dict, n: int = 128) -> None:
    check(d.get("ok") is True and d.get("schema") == "sandbox-recharge/v1",
          f"{label}: recharge ok + schema")
    groups = d.get("groups") or d.get("results")
    check(isinstance(groups, list) and len(groups) >= 1, f"{label}: groups present")
    if not groups:
        return
    g = groups[0]
    cells = g.get("cells")
    check(isinstance(cells, list) and len(cells) == 4 * n,
          f"{label}: 4N={4 * n} wall segments, got {len(cells) if cells else 0}")
    if not cells:
        return
    # 逐格守恒：两井分配量之和 == 补水量（绝对误差 <=1e-6）
    max_split = 0.0
    sum_to = [0.0, 0.0]
    sum_via = [0.0, 0.0]
    west_via1 = 0.0
    for c in cells:
        rec = c["recharge"]
        to = c["to_well"]
        via = c["via_other"]
        max_split = max(max_split, abs(rec - sum(to)))
        sum_to[0] += to[0]
        sum_to[1] += to[1]
        sum_via[0] += via[0]
        sum_via[1] += via[1]
        check(via[0] >= -1e-12 and via[1] >= -1e-12, f"{label}: via non-negative")
        check(via[0] <= to[0] + 1e-12 and via[1] <= to[1] + 1e-12,
              f"{label}: via not exceed pumped")
        if c["wall"] == 0:
            west_via1 += via[1]
    check(max_split <= 1e-6, f"{label}: per-cell split err {max_split:.2e} <= 1e-6")
    # 四壁汇总复原各井实抽量
    flows = g["actual_flows"]
    check(abs(sum_to[0] - flows[0]) <= 1e-6 and abs(sum_to[1] - flows[1]) <= 1e-6,
          f"{label}: four-wall totals match actual flows {flows}")
    return west_via1


def test_recharge_cli() -> None:
    print("\n== CLI / C++ JSON ABI: recharge ==")
    if not CLI.exists():
        check(False, f"CLI built at {CLI} (run make)")
        return
    rc, d, err = run_cli(file=ROOT / "examples" / "example_request.json", recharge=True)
    check(rc == 0, f"recharge example CLI exit 0 (rc={rc}, {err[:200]})")
    if d:
        west_via1 = check_recharge_payload("CLI/recharge", d, n=128)
        check(west_via1 is not None and 0.275 - 1e-9 <= west_via1 <= 0.283 + 1e-9,
              f"CLI/recharge: west via-well1 {west_via1:.6f} in [0.275,0.283]")

    # 指定墙面 + 沿墙格号
    sel = json.dumps({
        "n": 64, "wells": [[0.3, 0.5], [0.7, 0.5]],
        "groups": [{"target": [2, 2], "stop_head": [0, 0]}],
        "walls": ["west"], "cells": [0, 1, 5],
    })
    rc, d, _ = run_cli(sel, recharge=True)
    check(rc == 0 and d and d.get("ok"), "recharge wall+cells selection accepted")
    if d:
        cells = d["groups"][0]["cells"]
        check(len(cells) == 3 and all(c["wall_name"] == "west" for c in cells),
              "selection returns 3 west-wall cells")
        # 两井都足额抽 -> via 全 0
        check(all(abs(v) < 1e-9 for c in cells for v in c["via_other"]),
              "both-pump via is zero")

    # 两井实抽量均为零 -> 各项返回零
    zero = json.dumps({
        "n": 64, "wells": [[0.3, 0.5], [0.7, 0.5]],
        "groups": [{"target": [0, 0], "stop_head": [0, 0]}],
    })
    rc, d, _ = run_cli(zero, recharge=True)
    if d:
        g = d["groups"][0]
        check(g.get("all_zero") is True, "zero-flow all_zero flag")
        check(all(abs(c["recharge"]) == 0 and all(abs(v) == 0 for v in c["to_well"])
                  and all(abs(v) == 0 for v in c["via_other"])
                  for c in g["cells"]), "zero-flow all per-cell values zero")

    # 越界格号整单拒绝
    bad = json.dumps({
        "n": 64, "wells": [[0.3, 0.5], [0.7, 0.5]],
        "groups": [{"target": [2, 2], "stop_head": [0, 0]}], "cells": [64],
    })
    rc, d, _ = run_cli(bad, recharge=True)
    check(rc == 2 and d and d.get("error_code") == "INVALID_SELECTION",
          f"recharge out-of-range cell rejected (got {d and d.get('error_code')})")

    # /solve 同格式的别名请求也能被 recharge 接受
    rc, d, _ = run_cli(file=ROOT / "examples" / "multi_groups.json", recharge=True)
    check(rc == 0 and d and d.get("ok") and len(d["groups"]) == 4,
          "recharge accepts multi_groups alias schema")


def free_port() -> int:
    s = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    s.bind(("127.0.0.1", 0))
    port = s.getsockname()[1]
    s.close()
    return port


def http_request(port: int, method: str, path: str, body: bytes | None = None,
                 timeout: float = 30.0) -> tuple[int, dict | None, bytes]:
    url = f"http://127.0.0.1:{port}{path}"
    req = urllib.request.Request(url, data=body, method=method)
    if body is not None:
        req.add_header("Content-Type", "application/json")
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read()
            status = resp.status
    except urllib.error.HTTPError as e:
        raw = e.read()
        status = e.code
    try:
        return status, json.loads(raw.decode("utf-8")), raw
    except json.JSONDecodeError:
        return status, None, raw


def test_http() -> None:
    print("\n== HTTP service (stdlib server -> ctypes -> C++ lib) ==")
    if not SERVER.exists() or not LIB.exists():
        check(False, "server.py and libsandbox.so exist (run make)")
        return
    port = free_port()
    env = os.environ.copy()
    env["PORT"] = str(port)
    env["HOST"] = "127.0.0.1"
    env["SB_LIB"] = str(LIB)
    log_path = ROOT / "build" / "server_verify.log"
    log_f = open(log_path, "w", encoding="utf-8")
    proc = subprocess.Popen([sys.executable, "-I", str(SERVER)], env=env,
                            stdout=log_f, stderr=subprocess.STDOUT, text=True)
    try:
        ready = False
        for _ in range(100):
            try:
                status, d, _ = http_request(port, "GET", "/healthz", timeout=2)
                if status == 200 and d and d.get("ok") and d.get("library_loaded"):
                    ready = True
                    print(f"  healthz ok: {d}")
                    break
            except Exception:  # noqa: BLE001
                time.sleep(0.1)
        check(ready, "server became healthy with C++ library loaded")
        if not ready:
            log_f.flush()
            print(log_path.read_text(encoding="utf-8")[-2000:])
            return

        status, d, _ = http_request(port, "GET", "/healthz")
        check(status == 200 and d.get("library_loaded") is True, "GET /healthz")

        status, d, _ = http_request(port, "GET", "/")
        check(status == 200 and d and d.get("service") == "sandbox-trial-api", "GET / usage")

        status, d, raw = http_request(port, "GET", "/example")
        check(status == 200 and json.loads(raw)["n"] == 128, "GET /example serves request")

        body = (ROOT / "examples" / "example_request.json").read_bytes()
        status, d, _ = http_request(port, "POST", "/solve", body)
        check(status == 200, f"POST /solve official example -> HTTP {status}")
        if d:
            check_official_payload("HTTP /solve", d)

        # 任意 POST 路径兼容
        status, d, _ = http_request(port, "POST", "/api/v1/solve", body)
        check(status == 200 and d and d.get("ok"), "POST /api/v1/solve alias path")

        # 错误映射为 400 且整单拒绝
        bad = json.dumps({"n": 128, "wells": [[0.375, 0.5], [0.625, 0.5]],
                          "groups": [{"target": [9, 3], "stop_head": [0.5, 0.5]}]}).encode()
        status, d, _ = http_request(port, "POST", "/solve", bad)
        check(status == 400 and d and d.get("error_code") == "INVALID_TARGET",
              f"HTTP validation error -> 400 (got {status} {d and d.get('error_code')})")

        status, d, _ = http_request(port, "POST", "/solve", b"{broken")
        check(status == 400 and d and d.get("error_code") == "INVALID_JSON",
              f"HTTP bad JSON -> 400 (got {status})")

        status, _, _ = http_request(port, "GET", "/unknown-path")
        check(status == 404, "unknown GET -> 404")

        # ---- 补水去向 /recharge ----
        body = (ROOT / "examples" / "example_request.json").read_bytes()
        status, d, _ = http_request(port, "POST", "/recharge", body)
        check(status == 200, f"POST /recharge official -> HTTP {status}")
        if d:
            west_via1 = check_recharge_payload("HTTP /recharge", d, n=128)
            check(west_via1 is not None and 0.275 - 1e-9 <= west_via1 <= 0.283 + 1e-9,
                  f"HTTP /recharge west via-well1 {west_via1:.6f} in [0.275,0.283]")

        # 别名路径
        status, d, _ = http_request(port, "POST", "/api/v1/recharge", body)
        check(status == 200 and d and d.get("schema") == "sandbox-recharge/v1",
              "POST /api/v1/recharge alias path")

        # 墙面/格号选择
        sel = json.dumps({
            "n": 64, "wells": [[0.3, 0.5], [0.7, 0.5]],
            "groups": [{"target": [2, 2], "stop_head": [0, 0]}],
            "walls": [0], "cells": [0, 1, 2],
        }).encode()
        status, d, _ = http_request(port, "POST", "/recharge", sel)
        check(status == 200 and d and len(d["groups"][0]["cells"]) == 3,
              "HTTP recharge wall/cells selection")

        # 校验错误 -> 400
        bad = json.dumps({
            "n": 64, "wells": [[0.3, 0.5], [0.7, 0.5]],
            "groups": [{"target": [2, 2], "stop_head": [0, 0]}], "cells": [99],
        }).encode()
        status, d, _ = http_request(port, "POST", "/recharge", bad)
        check(status == 400 and d and d.get("error_code") == "INVALID_SELECTION",
              f"HTTP recharge invalid selection -> 400 (got {status})")
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            proc.kill()
        log_f.close()


def main() -> int:
    test_cli()
    test_recharge_cli()
    test_http()
    print("\n" + "=" * 60)
    if FAILURES:
        print(f"VERIFY FAILED: {len(FAILURES)} issue(s)")
        for m in FAILURES:
            print(" - " + m)
        return 1
    print("ALL END-TO-END CHECKS PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
