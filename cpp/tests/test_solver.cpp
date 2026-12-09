// test_solver.cpp — 核心库回归测试：官方算例区间、水量守恒、整单校验、多组批量
#include "sandbox/sandbox.h"

#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>

using namespace sandbox;

static int g_failures = 0;

#define CHECK(cond, msg)                                                                          \
  do {                                                                                           \
    if (!(cond)) {                                                                               \
      std::cerr << "  FAIL: " << msg << "  (" << __FILE__ << ":" << __LINE__ << ")\n";           \
      ++g_failures;                                                                              \
    }                                                                                            \
  } while (0)

static Request official_request(int n) {
  Request req;
  req.n = n;
  req.wells[0] = WellInput{3.0 / 8.0, 0.5};
  req.wells[1] = WellInput{5.0 / 8.0, 0.5};
  GroupInput g;
  g.target = {3.0, 3.0};
  g.stop_head = {0.95, 0.5};
  req.groups.push_back(g);
  return req;
}

static void check_official_case(int n) {
  std::cout << "[case] official example N=" << n << "\n";
  Request req = official_request(n);
  Result res;
  Error err;
  bool ok = solve(req, res, err);
  CHECK(ok, ("solve failed: " + err.message).c_str());
  if (!ok) return;
  CHECK(res.groups.size() == 1, "one group result");
  const GroupResult &g = res.groups[0];

  std::printf("  H1=%.6f H2=%.6f Q1=%.6f Q2=%.6f\n", g.head[0], g.head[1], g.flow[0],
              g.flow[1]);
  std::printf("  walls W=%.6f E=%.6f S=%.6f N=%.6f bal=%.3e\n", g.wall[0], g.wall[1],
              g.wall[2], g.wall[3], g.balance_error);
  std::printf("  modes=%d,%d\n", g.mode[0], g.mode[1]);

  // 题面给定的 128 格验收区间（我们的离散在 32/64 也应落在其中）
  CHECK(g.head[0] >= 0.77 - 1e-9 && g.head[0] <= 0.81 + 1e-9,
        "front well head in [0.77,0.81], got " + std::to_string(g.head[0]));
  CHECK(g.flow[1] >= 1.57 - 1e-9 && g.flow[1] <= 1.75 + 1e-9,
        "rear well flow in [1.57,1.75], got " + std::to_string(g.flow[1]));
  CHECK(std::fabs(g.flow[0]) < 1e-6, "front well stopped (Q1~0)");
  CHECK(g.mode[0] == static_cast<int>(PumpMode::Stopped), "front mode=stopped");
  CHECK(std::fabs(g.head[1] - 0.5) < 1e-6, "rear head at stop head 0.5");
  CHECK(g.mode[1] == static_cast<int>(PumpMode::Threshold), "rear mode=threshold");
  CHECK(std::fabs(g.balance_error) <= 1e-4,
        "balance |err|<=1e-4, got " + std::to_string(g.balance_error));
  CHECK(std::fabs(g.wall[2] - g.wall[3]) < 1e-8, "south==north by symmetry");
  const double wall_sum = g.wall[0] + g.wall[1] + g.wall[2] + g.wall[3];
  const double q_sum = g.flow[0] + g.flow[1];
  CHECK(std::fabs(wall_sum - q_sum) <= 1e-4, "wall sum == pump sum");
  for (double w : g.wall) CHECK(w >= -1e-10, "wall recharge non-negative");
}

static void check_validation() {
  std::cout << "[case] validation errors (whole order rejected)\n";
  auto expect_error = [](Request req, ErrorCode expected, const std::string &label) {
    Result res;
    Error err;
    bool ok = solve(req, res, err);
    CHECK(!ok, label + ": should be rejected");
    CHECK(err.code == expected,
          label + ": expected code " + std::string(error_code_name(expected)) + ", got " +
              error_code_name(err.code) + " (" + err.message + ")");
  };

  // 越界：井心太靠外
  {
    Request r = official_request(128);
    r.wells[0] = WellInput{0.02, 0.5}; // 左缘 0.02-1/16 < 0
    expect_error(r, ErrorCode::WellOutOfBounds, "out-of-bounds x");
  }
  {
    Request r = official_request(128);
    r.wells[1] = WellInput{0.5, 0.99}; // 上缘 >1
    expect_error(r, ErrorCode::WellOutOfBounds, "out-of-bounds y");
  }
  // 贴壁：井心在 1/16 格点 => 井边恰好落在墙线上
  {
    Request r = official_request(128);
    r.wells[0] = WellInput{1.0 / 16.0, 0.5};
    expect_error(r, ErrorCode::WellTouchingWall, "touching west wall");
  }
  {
    Request r = official_request(64);
    r.wells[1] = WellInput{0.5, 15.0 / 16.0};
    expect_error(r, ErrorCode::WellTouchingWall, "touching north wall");
  }
  // 相碰：两井 x 间距 1/16 < 边长 1/8（矩形重叠）
  {
    Request r = official_request(128);
    r.wells[0] = WellInput{3.0 / 8.0, 0.5};
    r.wells[1] = WellInput{3.0 / 8.0 + 1.0 / 16.0, 0.5};
    expect_error(r, ErrorCode::WellsColliding, "overlapping wells");
  }
  // 相切也算相碰：中心距恰为 1/8
  {
    Request r = official_request(128);
    r.wells[1] = WellInput{3.0 / 8.0 + 1.0 / 8.0, 0.5};
    expect_error(r, ErrorCode::WellsColliding, "touching wells");
  }
  // 非法格数
  {
    Request r = official_request(48);
    expect_error(r, ErrorCode::InvalidGrid, "bad N=48");
  }
  {
    Request r = official_request(0);
    expect_error(r, ErrorCode::InvalidGrid, "bad N=0");
  }
  // 组数越界
  {
    Request r = official_request(128);
    r.groups.clear();
    expect_error(r, ErrorCode::InvalidGroups, "zero groups");
  }
  {
    Request r = official_request(128);
    r.groups.resize(33);
    expect_error(r, ErrorCode::InvalidGroups, "33 groups");
  }
  // 目标流量 / 停泵水头越界
  {
    Request r = official_request(128);
    r.groups[0].target[0] = 5.01;
    expect_error(r, ErrorCode::InvalidTarget, "target >5");
  }
  {
    Request r = official_request(128);
    r.groups[0].target[1] = -0.1;
    expect_error(r, ErrorCode::InvalidTarget, "target <0");
  }
  {
    Request r = official_request(128);
    r.groups[0].stop_head[0] = 1.01;
    expect_error(r, ErrorCode::InvalidStopHead, "stop >1");
  }
  {
    Request r = official_request(128);
    r.groups[0].stop_head[1] = -0.01;
    expect_error(r, ErrorCode::InvalidStopHead, "stop <0");
  }
  // 非有限坐标
  {
    Request r = official_request(128);
    r.wells[0].x = std::nan("");
    expect_error(r, ErrorCode::InvalidWellCenter, "NaN center");
  }
}

static void check_multi_groups_and_zero() {
  std::cout << "[case] 32 groups batch + zero targets\n";
  Request req;
  req.n = 64;
  req.wells[0] = WellInput{0.25, 0.5};
  req.wells[1] = WellInput{0.75, 0.5};
  for (int i = 0; i < 32; ++i) {
    GroupInput g;
    g.target = {static_cast<double>(i % 6), static_cast<double>((i + 2) % 6)};
    g.stop_head = {0.05 + 0.03 * (i % 10), 0.1 + 0.02 * (i % 5)};
    req.groups.push_back(g);
  }
  Result res;
  Error err;
  bool ok = solve(req, res, err);
  CHECK(ok, ("32 groups solve failed: " + err.message).c_str());
  if (!ok) return;
  CHECK(res.groups.size() == 32, "32 results");
  for (size_t i = 0; i < res.groups.size(); ++i) {
    const GroupResult &g = res.groups[i];
    CHECK(std::fabs(g.balance_error) <= 1e-4,
          "group " + std::to_string(i) + " balance " + std::to_string(g.balance_error));
    for (double h : g.head) CHECK(h >= -1e-6 && h <= 1.0 + 1e-6, "head in [0,1]");
    for (double q : g.flow) CHECK(q >= -1e-8 && q <= 5.0 + 1e-6, "flow in [0,5]");
  }

  // 目标全 0：不应抽水，全场水头 1，四壁补水 0
  Request z = official_request(128);
  z.groups[0].target = {0.0, 0.0};
  z.groups[0].stop_head = {0.0, 0.0};
  Result zr;
  Error ze;
  CHECK(solve(z, zr, ze), "zero-target solve");
  if (zr.groups.size()) {
    const GroupResult &g = zr.groups[0];
    CHECK(std::fabs(g.flow[0]) < 1e-8 && std::fabs(g.flow[1]) < 1e-8, "zero flows");
    CHECK(std::fabs(g.head[0] - 1.0) < 1e-6 && std::fabs(g.head[1] - 1.0) < 1e-6,
          "heads = 1");
    CHECK(std::fabs(g.wall[0]) < 1e-6 && std::fabs(g.wall[1]) < 1e-6 &&
              std::fabs(g.wall[2]) < 1e-6 && std::fabs(g.wall[3]) < 1e-6,
          "walls zero");
  }
}

static void check_recharge() {
  std::cout << "[case] recharge destination tracking\n";

  // 官方 128 格工况：西壁补水中经井 0 回流后由井 1 抽出的合计落在题给区间
  {
    Request req = official_request(128);
    RechargeSelection sel; // 四壁所有格
    RechargeResult res;
    Error err;
    CHECK(solve_recharge(req, sel, res, err), ("recharge solve: " + err.message).c_str());
    CHECK(res.groups.size() == 1, "one recharge group");
    const RechargeGroupResult &g = res.groups[0];
    CHECK(g.cells.size() == static_cast<size_t>(4 * 128), "4N wall segments (corner twice)");
    double west_via1 = 0.0, west_rec = 0.0;
    double sum_to[2] = {0.0, 0.0};
    for (const RechargeCell &c : g.cells) {
      CHECK(std::fabs(c.recharge - (c.to_well[0] + c.to_well[1])) <= 1e-9,
            "per-cell to-well sum == recharge");
      CHECK(c.via_other[0] >= -1e-12 && c.via_other[1] >= -1e-12, "via non-negative");
      CHECK(c.via_other[0] <= c.to_well[0] + 1e-12 &&
                c.via_other[1] <= c.to_well[1] + 1e-12,
            "via <= pumped amount");
      sum_to[0] += c.to_well[0];
      sum_to[1] += c.to_well[1];
      if (c.wall == 0) {
        west_via1 += c.via_other[1];
        west_rec += c.recharge;
      }
    }
    std::printf("  west recharge=%.6f via-well1=%.6f\n", west_rec, west_via1);
    CHECK(west_via1 >= 0.275 - 1e-9 && west_via1 <= 0.283 + 1e-9,
          "west via-other in [0.275,0.283], got " + std::to_string(west_via1));
    // 四壁汇总复原 /solve 各井实抽量
    Result sr;
    Error se;
    CHECK(solve(req, sr, se), "parallel /solve");
    CHECK(std::fabs(sum_to[0] - sr.groups[0].flow[0]) <= 1e-6 &&
              std::fabs(sum_to[1] - sr.groups[0].flow[1]) <= 1e-6,
          "four-wall totals reproduce /solve actual flows");
    CHECK(std::fabs(g.flow[0] - sr.groups[0].flow[0]) <= 1e-12 &&
              std::fabs(g.flow[1] - sr.groups[0].flow[1]) <= 1e-12,
          "recharge flows equal /solve flows");
  }

  // 两井都足额抽（无回流）：各项 via 必须为 0
  {
    Request req;
    req.n = 64;
    req.wells[0] = WellInput{0.3, 0.5};
    req.wells[1] = WellInput{0.7, 0.5};
    GroupInput grp;
    grp.target = {2.0, 2.0};
    grp.stop_head = {0.0, 0.0};
    req.groups.push_back(grp);
    RechargeSelection sel;
    RechargeResult res;
    Error err;
    CHECK(solve_recharge(req, sel, res, err), "both-pump recharge");
    double via[2] = {0.0, 0.0};
    for (const RechargeCell &c : res.groups[0].cells) {
      via[0] += c.via_other[0];
      via[1] += c.via_other[1];
    }
    CHECK(std::fabs(via[0]) < 1e-9 && std::fabs(via[1]) < 1e-9,
          "no return flow when both wells pump");
  }

  // 两井实抽量均为零：所有项返回零
  {
    Request req = official_request(64);
    req.groups[0].target = {0.0, 0.0};
    req.groups[0].stop_head = {0.0, 0.0};
    RechargeSelection sel;
    RechargeResult res;
    Error err;
    CHECK(solve_recharge(req, sel, res, err), "zero-flow recharge");
    const RechargeGroupResult &g = res.groups[0];
    CHECK(g.all_zero, "all_zero flag set");
    for (const RechargeCell &c : g.cells) {
      CHECK(c.recharge == 0.0 && c.to_well[0] == 0.0 && c.to_well[1] == 0.0 &&
                c.via_other[0] == 0.0 && c.via_other[1] == 0.0,
            "all-zero group returns zero per cell");
    }
  }

  // 指定墙面与沿墙格号；角格两墙分别计量
  {
    Request req = official_request(64);
    RechargeSelection sel;
    sel.all_walls = false;
    sel.wall_enabled = {true, false, false, false}; // 仅西墙
    sel.cells = {0, 1, 63};
    RechargeResult res;
    Error err;
    CHECK(solve_recharge(req, sel, res, err), "selected recharge");
    const auto &cells = res.groups[0].cells;
    CHECK(cells.size() == 3, "three selected cells");
    for (const RechargeCell &c : cells) {
      CHECK(c.wall == 0, "all on west wall");
      CHECK(c.i == 0, "west wall adjacent cell i=0");
    }
    // 越界格号整单拒绝
    RechargeSelection bad;
    bad.cells = {64};
    RechargeResult dummy;
    Error berr;
    CHECK(!solve_recharge(req, bad, dummy, berr), "out-of-range cell rejected");
    CHECK(berr.code == ErrorCode::InvalidSelection, "error code InvalidSelection");
  }

  // 32 组批量 + 全部网格规模均可解且守恒
  for (int n : {32, 64, 128}) {
    Request req;
    req.n = n;
    req.wells[0] = WellInput{0.35, 0.5};
    req.wells[1] = WellInput{0.65, 0.5};
    for (int i = 0; i < 32; ++i) {
      GroupInput grp;
      grp.target = {static_cast<double>(i % 5) + 0.3, static_cast<double>((i + 2) % 5) + 0.3};
      grp.stop_head = {0.05 + 0.02 * (i % 8), 0.1 + 0.03 * (i % 6)};
      req.groups.push_back(grp);
    }
    RechargeSelection sel;
    RechargeResult res;
    Error err;
    CHECK(solve_recharge(req, sel, res, err),
          ("32-group recharge N=" + std::to_string(n) + ": " + err.message).c_str());
    if (!res.groups.empty()) {
      CHECK(res.groups.size() == 32, "32 recharge groups");
      for (const RechargeGroupResult &g : res.groups) {
        double s0 = 0.0, s1 = 0.0, rec = 0.0;
        for (const RechargeCell &c : g.cells) {
          s0 += c.to_well[0];
          s1 += c.to_well[1];
          rec += c.recharge;
          CHECK(std::fabs(c.recharge - c.to_well[0] - c.to_well[1]) <= 1e-9,
                "batch per-cell conservation");
        }
        CHECK(std::fabs(rec - s0 - s1) <= 1e-9, "batch group conservation");
        CHECK(std::fabs(s0 - g.flow[0]) <= 1e-6 && std::fabs(s1 - g.flow[1]) <= 1e-6,
              "batch totals match flows");
      }
    }
  }
}

int main() {
  check_official_case(128);
  check_official_case(64);
  check_official_case(32);
  check_validation();
  check_multi_groups_and_zero();
  check_recharge();
  if (g_failures == 0) {
    std::cout << "\nALL C++ TESTS PASSED\n";
    return 0;
  }
  std::cerr << "\n" << g_failures << " CHECK(S) FAILED\n";
  return 1;
}
