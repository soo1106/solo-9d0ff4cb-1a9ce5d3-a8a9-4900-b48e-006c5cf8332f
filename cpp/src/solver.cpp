// solver.cpp — 砂箱双井稳态达西渗流核心实现
//
// 离散：N×N 单元中心有限体积（N=32/64/128，Δ=1/N）。
// 方井边界与网格线对齐，井块内单元不参与砂体未知量；井周界面按
// “界面到相邻砂单元中心距离 Δ/2”的两点通量处理（面导纳 T=K·Δ/(Δ/2)=2K=2），
// 井边界水头为单一未知量 H_k（井内等水头）。外墙 Dirichlet h=1 同样取 T=2。
//
// 对固定几何，砂体矩阵 A（SPD）与井头耦合 W 给出仿射关系：
//   h(H) = h0 + H0·hW0 + H1·hW1
//   Q_k  = q0_k + Σ_l G_kl H_l，  C = -G（2×2 SPD，Q = C·d，d=1-H 为降深）
// 每组泵设定在 9 种模式（每井 足额F / 停抽Z / 临界E）中枚举自洽解，
// 再由重构场直接积分四壁与井周通量，保证离散水量守恒。
#include "sandbox/sandbox.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <string>
#include <vector>

namespace sandbox {

namespace {

constexpr double kEps = 1e-9;
constexpr double kModeTol = 1e-7;

bool is_finite(double v) { return std::isfinite(v); }

struct Triplet {
  int row, col;
  double value;
};

// 紧凑 CSR 稀疏矩阵
struct SparseMatrix {
  int n = 0;
  std::vector<int> row_ptr;
  std::vector<int> col_idx;
  std::vector<double> values;
  std::vector<double> diag;

  double matvec(int i, const std::vector<double> &x) const {
    double s = 0.0;
    for (int k = row_ptr[i]; k < row_ptr[i + 1]; ++k)
      s += values[k] * x[col_idx[k]];
    return s;
  }
};

SparseMatrix build_csr(int n, std::vector<Triplet> trips) {
  std::sort(trips.begin(), trips.end(), [](const Triplet &a, const Triplet &b) {
    if (a.row != b.row) return a.row < b.row;
    return a.col < b.col;
  });
  SparseMatrix A;
  A.n = n;
  A.row_ptr.assign(n + 1, 0);
  for (const auto &t : trips) ++A.row_ptr[t.row + 1];
  for (int i = 1; i <= n; ++i) A.row_ptr[i] += A.row_ptr[i - 1];
  std::vector<int> cursor = A.row_ptr;
  A.col_idx.resize(trips.size());
  A.values.resize(trips.size());
  for (const auto &t : trips) {
    int k = cursor[t.row]++;
    A.col_idx[k] = t.col;
    A.values[k] = t.value;
  }
  A.diag.assign(n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int k = A.row_ptr[i]; k < A.row_ptr[i + 1]; ++k)
      if (A.col_idx[k] == i) A.diag[i] = A.values[k];
  return A;
}

// Jacobi 预条件 CG，求解 A x = b（A 对称正定）
bool cg_solve(const SparseMatrix &A, const std::vector<double> &b,
              std::vector<double> &x, double rel_tol = 1e-13, int max_iter = 20000) {
  const int m = A.n;
  x.assign(m, 0.0);
  std::vector<double> r = b; // x0 = 0
  std::vector<double> z(m), p(m), Ap(m);
  double b_norm2 = 0.0;
  for (double v : b) b_norm2 += v * v;
  const double b_norm = std::sqrt(b_norm2);
  for (int i = 0; i < m; ++i) z[i] = r[i] / A.diag[i];
  p = z;
  double rz = 0.0;
  for (int i = 0; i < m; ++i) rz += r[i] * z[i];
  const double threshold = rel_tol * std::max(1.0, b_norm);
  for (int it = 0; it < max_iter; ++it) {
    for (int i = 0; i < m; ++i) Ap[i] = A.matvec(i, p);
    double pAp = 0.0;
    for (int i = 0; i < m; ++i) pAp += p[i] * Ap[i];
    if (pAp == 0.0 || !std::isfinite(pAp)) return false;
    const double alpha = rz / pAp;
    double r_norm2 = 0.0;
    for (int i = 0; i < m; ++i) {
      x[i] += alpha * p[i];
      r[i] -= alpha * Ap[i];
      r_norm2 += r[i] * r[i];
    }
    if (std::sqrt(r_norm2) <= threshold) return true;
    for (int i = 0; i < m; ++i) z[i] = r[i] / A.diag[i];
    double rz_new = 0.0;
    for (int i = 0; i < m; ++i) rz_new += r[i] * z[i];
    const double beta = rz_new / rz;
    rz = rz_new;
    for (int i = 0; i < m; ++i) p[i] = z[i] + beta * p[i];
  }
  return false;
}

struct Model {
  int n = 0;
  double dx = 0.0;
  int half_grid = 0; // 井半边长在网格线单位下的格数 N/16
  std::array<std::array<int, 2>, kWellCount> center_grid{};
  std::array<std::array<int, 4>, kWellCount> block{}; // i0,i1,j0,j1
  std::vector<int> id;                                // n*n，井单元为 -1
  std::vector<int> cell_i;                            // 砂体 id -> 网格 i
  std::vector<int> cell_j;                            // 砂体 id -> 网格 j
  int M = 0;
  std::vector<double> h0;                             // H=0 基准场
  std::array<std::vector<double>, kWellCount> hW;     // 单位井头基场
  std::array<std::vector<int>, kWellCount> faces;     // 每段井周界面对应的砂单元 id
  std::array<int, kWellCount> face_count{};
  double C[2][2] = {{0.0, 0.0}, {0.0, 0.0}}; // Q = C d
};

bool validate_request(const Request &req, Error &err) {
  auto fail = [&](ErrorCode code, const std::string &msg) {
    err.code = code;
    err.message = msg;
    return false;
  };

  bool grid_ok = false;
  for (int g : kGridChoices)
    if (req.n == g) grid_ok = true;
  if (!grid_ok)
    return fail(ErrorCode::InvalidGrid,
                "每边格数 n 必须是 32、64 或 128 之一，收到 " + std::to_string(req.n));

  if (req.groups.empty() || static_cast<int>(req.groups.size()) > kMaxGroups)
    return fail(ErrorCode::InvalidGroups,
                "泵设定组数必须在 1..32 之间，收到 " + std::to_string(req.groups.size()));

  for (int gi = 0; gi < static_cast<int>(req.groups.size()); ++gi) {
    const GroupInput &grp = req.groups[gi];
    for (int k = 0; k < kWellCount; ++k) {
      const double t = grp.target[k];
      const double s = grp.stop_head[k];
      if (!is_finite(t) || t < 0.0 || t > 5.0)
        return fail(ErrorCode::InvalidTarget,
                    "第 " + std::to_string(gi + 1) + " 组第 " + std::to_string(k + 1) +
                        " 井目标流量必须在 0..5 之间，收到 " + std::to_string(t));
      if (!is_finite(s) || s < 0.0 || s > 1.0)
        return fail(ErrorCode::InvalidStopHead,
                    "第 " + std::to_string(gi + 1) + " 组第 " + std::to_string(k + 1) +
                        " 井停泵水头必须在 0..1 之间，收到 " + std::to_string(s));
    }
  }

  for (int k = 0; k < kWellCount; ++k) {
    const double x = req.wells[k].x;
    const double y = req.wells[k].y;
    if (!is_finite(x) || !is_finite(y))
      return fail(ErrorCode::InvalidWellCenter,
                  "第 " + std::to_string(k + 1) + " 井中心坐标必须是有限数值");
  }

  // 几何三查：越界 / 贴壁 / 相碰（按名义方井边长 1/8、半边长 1/16）
  double rect[2][4]; // 每井 minx,maxx,miny,maxy
  for (int k = 0; k < kWellCount; ++k) {
    const double x = req.wells[k].x;
    const double y = req.wells[k].y;
    rect[k][0] = x - kWellHalf;
    rect[k][1] = x + kWellHalf;
    rect[k][2] = y - kWellHalf;
    rect[k][3] = y + kWellHalf;
    if (rect[k][0] < -kEps || rect[k][1] > 1.0 + kEps || rect[k][2] < -kEps ||
        rect[k][3] > 1.0 + kEps)
      return fail(ErrorCode::WellOutOfBounds,
                  "第 " + std::to_string(k + 1) + " 口方井（边长 1/8，中心 (" +
                      std::to_string(x) + ", " + std::to_string(y) +
                      ")）超出单位砂箱边界，整单拒绝");
  }
  for (int k = 0; k < kWellCount; ++k) {
    if (rect[k][0] <= kEps || rect[k][1] >= 1.0 - kEps || rect[k][2] <= kEps ||
        rect[k][3] >= 1.0 - kEps)
      return fail(ErrorCode::WellTouchingWall,
                  "第 " + std::to_string(k + 1) + " 口方井与砂箱四壁接触（贴壁），整单拒绝");
  }
  const double dx = std::fabs(req.wells[0].x - req.wells[1].x);
  const double dy = std::fabs(req.wells[0].y - req.wells[1].y);
  if (dx <= kWellSide + kEps && dy <= kWellSide + kEps)
    return fail(ErrorCode::WellsColliding,
                "两口方井相碰或相切（中心距 dx=" + std::to_string(dx) + ", dy=" +
                    std::to_string(dy) + "，方井边长 1/8），整单拒绝");

  return true;
}

int well_at_cell(const Model &m, int i, int j) {
  for (int k = 0; k < kWellCount; ++k) {
    const auto &b = m.block[k];
    if (i >= b[0] && i < b[1] && j >= b[2] && j < b[3]) return k;
  }
  return -1;
}

bool build_model(const Request &req, Model &m, Error &err) {
  m.n = req.n;
  m.dx = 1.0 / static_cast<double>(req.n);
  m.half_grid = req.n / 16; // 32->2, 64->4, 128->8

  std::vector<unsigned char> is_well(static_cast<size_t>(req.n) * req.n, 0);
  for (int k = 0; k < kWellCount; ++k) {
    const int cxg = static_cast<int>(std::llround(req.wells[k].x * req.n));
    const int cyg = static_cast<int>(std::llround(req.wells[k].y * req.n));
    m.center_grid[k] = {cxg, cyg};
    const int i0 = cxg - m.half_grid;
    const int i1 = cxg + m.half_grid;
    const int j0 = cyg - m.half_grid;
    const int j1 = cyg + m.half_grid;
    m.block[k] = {i0, i1, j0, j1};
    if (i0 < 0 || i1 > req.n || j0 < 0 || j1 > req.n) {
      err.code = ErrorCode::WellOutOfBounds;
      err.message = "井在网格离散后越界";
      return false;
    }
    for (int j = j0; j < j1; ++j)
      for (int i = i0; i < i1; ++i)
        is_well[static_cast<size_t>(j) * req.n + i] = 1;
  }

  m.id.assign(static_cast<size_t>(req.n) * req.n, -1);
  m.M = 0;
  for (int j = 0; j < req.n; ++j)
    for (int i = 0; i < req.n; ++i)
      if (!is_well[static_cast<size_t>(j) * req.n + i])
        m.id[static_cast<size_t>(j) * req.n + i] = m.M++;
  m.cell_i.resize(m.M);
  m.cell_j.resize(m.M);
  for (int j = 0; j < req.n; ++j)
    for (int i = 0; i < req.n; ++i) {
      const int r = m.id[static_cast<size_t>(j) * req.n + i];
      if (r >= 0) {
        m.cell_i[r] = i;
        m.cell_j[r] = j;
      }
    }

  // 井周界面：每段网格面记录相邻砂单元 id（面导纳系数 2 在组装/积分时使用）
  for (int k = 0; k < kWellCount; ++k) {
    const auto &b = m.block[k];
    const int i0 = b[0], i1 = b[1], j0 = b[2], j1 = b[3];
    for (int j = j0; j < j1; ++j) {
      m.faces[k].push_back(m.id[static_cast<size_t>(j) * req.n + i1]);     // 右边
      m.faces[k].push_back(m.id[static_cast<size_t>(j) * req.n + (i0 - 1)]); // 左边
    }
    for (int i = i0; i < i1; ++i) {
      m.faces[k].push_back(m.id[static_cast<size_t>(j1) * req.n + i]);     // 上边
      m.faces[k].push_back(m.id[static_cast<size_t>(j0 - 1) * req.n + i]);  // 下边
    }
    m.face_count[k] = static_cast<int>(m.faces[k].size());
    for (int r : m.faces[k]) {
      if (r < 0) {
        err.code = ErrorCode::WellsColliding;
        err.message = "井周界面未落在砂体上（井贴壁或井间相碰）";
        return false;
      }
    }
  }

  std::vector<Triplet> trips;
  trips.reserve(static_cast<size_t>(m.M) * 6);
  std::vector<double> b0(m.M, 0.0);
  std::array<std::vector<double>, kWellCount> W;
  W[0].assign(m.M, 0.0);
  W[1].assign(m.M, 0.0);

  auto add_face_link = [&](int r, int ni, int nj, int side) {
    // side: 0=西(i-1) 1=东(i+1) 2=南(j-1) 3=北(j+1)
    (void)side;
    const int q = m.id[static_cast<size_t>(nj) * req.n + ni];
    if (q >= 0) {
      trips.push_back({r, q, -1.0});
      return 1.0; // 内部砂-砂面 T=1，对角累加
    }
    const int wk = well_at_cell(m, ni, nj);
    if (wk < 0) {
      err.code = ErrorCode::Internal;
      err.message = "组装时遇到非砂非井单元";
      return -1.0;
    }
    W[wk][r] += 2.0; // 井边界界面 T=2，H_k 在 RHS
    return 2.0;
  };

  for (int j = 0; j < req.n; ++j) {
    for (int i = 0; i < req.n; ++i) {
      const int r = m.id[static_cast<size_t>(j) * req.n + i];
      if (r < 0) continue;
      double diag = 0.0;

      // 西
      if (i == 0) {
        diag += 2.0;
        b0[r] += 2.0; // 外墙 h=1，T=2
      } else {
        double t = add_face_link(r, i - 1, j, 0);
        if (t < 0) return false;
        diag += t;
      }
      // 东
      if (i == req.n - 1) {
        diag += 2.0;
        b0[r] += 2.0;
      } else {
        double t = add_face_link(r, i + 1, j, 1);
        if (t < 0) return false;
        diag += t;
      }
      // 南
      if (j == 0) {
        diag += 2.0;
        b0[r] += 2.0;
      } else {
        double t = add_face_link(r, i, j - 1, 2);
        if (t < 0) return false;
        diag += t;
      }
      // 北
      if (j == req.n - 1) {
        diag += 2.0;
        b0[r] += 2.0;
      } else {
        double t = add_face_link(r, i, j + 1, 3);
        if (t < 0) return false;
        diag += t;
      }
      trips.push_back({r, r, diag});
    }
  }

  SparseMatrix A = build_csr(m.M, std::move(trips));

  if (!cg_solve(A, b0, m.h0)) {
    err.code = ErrorCode::Internal;
    err.message = "砂体基准场 CG 求解未收敛";
    return false;
  }
  for (int k = 0; k < kWellCount; ++k) {
    if (!cg_solve(A, W[k], m.hW[k])) {
      err.code = ErrorCode::Internal;
      err.message = "井头基场 CG 求解未收敛";
      return false;
    }
  }

  // Q = q0 + G H；C = -G（Q = C d，d = 1-H）
  double q0[kWellCount] = {0.0, 0.0};
  double G[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
  for (int k = 0; k < kWellCount; ++k) {
    for (int r : m.faces[k]) {
      q0[k] += 2.0 * m.h0[r];
      for (int l = 0; l < kWellCount; ++l) G[k][l] += 2.0 * m.hW[l][r];
    }
    G[k][k] -= 2.0 * m.face_count[k];
  }
  for (int k = 0; k < kWellCount; ++k)
    for (int l = 0; l < kWellCount; ++l) m.C[k][l] = -G[k][l];

  return true;
}

struct Candidate {
  std::array<int, kWellCount> mode{0, 0}; // 0=F 足额, 1=Z 停, 2=E 临界
  std::array<double, kWellCount> d{0.0, 0.0};
  std::array<double, kWellCount> q{0.0, 0.0};
};

// 9 模式枚举求互补控制的自洽解，按固定优先级返回第一个可行候选。
// 详细版额外返回两井水头 H、井周直接积分实抽量 q_direct 与重构砂体水头场 head。
bool solve_group_detail(const Model &m, const GroupInput &grp, GroupResult &out,
                        double H[2], double q_direct[2], std::vector<double> &head) {
  const double T[2] = {grp.target[0], grp.target[1]};
  const double D[2] = {1.0 - grp.stop_head[0], 1.0 - grp.stop_head[1]}; // 允许降深阈值

  Candidate chosen;
  bool found = false;

  for (int mode0 = 0; mode0 < 3 && !found; ++mode0) {
    for (int mode1 = 0; mode1 < 3; ++mode1) {
      const int mode[2] = {mode0, mode1};
      double A[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
      double b[2] = {0.0, 0.0};
      for (int k = 0; k < 2; ++k) {
        if (mode[k] == 2) {          // 临界：d_k = D_k（即 H_k = S_k）
          A[k][k] = 1.0;
          b[k] = D[k];
        } else if (mode[k] == 0) {   // 足额：Q_k = T_k
          A[k][0] = m.C[k][0];
          A[k][1] = m.C[k][1];
          b[k] = T[k];
        } else {                     // 停抽：Q_k = 0
          A[k][0] = m.C[k][0];
          A[k][1] = m.C[k][1];
          b[k] = 0.0;
        }
      }
      const double det = A[0][0] * A[1][1] - A[0][1] * A[1][0];
      if (std::fabs(det) < 1e-15) continue;
      const double d0 = (b[0] * A[1][1] - A[0][1] * b[1]) / det;
      const double d1 = (A[0][0] * b[1] - b[0] * A[1][0]) / det;
      const double d[2] = {d0, d1};
      const double q[2] = {m.C[0][0] * d[0] + m.C[0][1] * d[1],
                           m.C[1][0] * d[0] + m.C[1][1] * d[1]};
      if (!is_finite(d[0]) || !is_finite(d[1]) || !is_finite(q[0]) || !is_finite(q[1]))
        continue;

      bool valid = true;
      for (int k = 0; k < 2; ++k) {
        if (mode[k] == 0 && d[k] > D[k] + kModeTol) valid = false;       // 足额要求 H>=S
        if (mode[k] == 1 && d[k] < D[k] - kModeTol) valid = false;       // 停抽要求 H<=S
        if (mode[k] == 2 && (q[k] < -kModeTol || q[k] > T[k] + kModeTol))
          valid = false;                                                 // 临界节流量∈[0,T]
      }
      if (!valid) continue;

      chosen.mode = {mode[0], mode[1]};
      chosen.d = {d[0], d[1]};
      chosen.q = {q[0], q[1]};
      found = true;
      break;
    }
  }

  if (!found) return false;

  H[0] = 1.0 - chosen.d[0];
  H[1] = 1.0 - chosen.d[1];
  head.assign(m.M, 0.0);
  for (int r = 0; r < m.M; ++r)
    head[r] = m.h0[r] + H[0] * m.hW[0][r] + H[1] * m.hW[1][r];

  // 四壁补水量（正=由墙外流入砂箱），顺序 西/东/南/北
  double wall[4] = {0.0, 0.0, 0.0, 0.0};
  for (int j = 0; j < m.n; ++j) {
    wall[0] += 2.0 * (kWallHead - head[m.id[static_cast<size_t>(j) * m.n + 0]]);
    wall[1] += 2.0 * (kWallHead - head[m.id[static_cast<size_t>(j) * m.n + (m.n - 1)]]);
  }
  for (int i = 0; i < m.n; ++i) {
    wall[2] += 2.0 * (kWallHead - head[m.id[0 * m.n + i]]);
    wall[3] += 2.0 * (kWallHead - head[m.id[static_cast<size_t>(m.n - 1) * m.n + i]]);
  }

  // 井实抽量：由重构场在井周界面直接积分（与四壁同一套面通量，保证守恒）
  q_direct[0] = q_direct[1] = 0.0;
  for (int k = 0; k < 2; ++k)
    for (int r : m.faces[k]) q_direct[k] += 2.0 * (head[r] - H[k]);

  for (int k = 0; k < 2; ++k) {
    if (std::fabs(q_direct[k]) < 1e-10) q_direct[k] = 0.0;
    out.head[k] = H[k];
    out.flow[k] = q_direct[k];
    out.mode[k] = chosen.mode[k];
  }
  for (int w = 0; w < 4; ++w) out.wall[w] = wall[w];
  out.total_recharge = wall[0] + wall[1] + wall[2] + wall[3];
  out.total_pumped = q_direct[0] + q_direct[1];
  out.balance_error = out.total_recharge - out.total_pumped;
  return true;
}

bool solve_group(const Model &m, const GroupInput &grp, GroupResult &out) {
  double H[2], q_direct[2];
  std::vector<double> head;
  return solve_group_detail(m, grp, out, H, q_direct, head);
}

// ----------------------------------------------------------------------------
// 补水去向追踪：以离散面通量构造有向流动网络（砂格、井内充分混合；泵为吸收态），
// 求解捕获概率线性系统。
// ----------------------------------------------------------------------------

// 重启动 GMRES（restart=60）：BiCGStab 的回退求解器，对近奇异 M-矩阵稳健。
// 近奇异的 M-矩阵稳健；只需矩阵-向量乘。
bool gmres_solve(const SparseMatrix &A, const std::vector<double> &b,
               std::vector<double> &x, double tol = 1e-12, int max_iter = 20000) {
  const int mm = A.n;
  constexpr int kRestart = 60;
  x.assign(mm, 0.0);
  double b_norm2 = 0.0;
  for (double vv : b) b_norm2 += vv * vv;
  const double b_norm = std::sqrt(b_norm2);
  const double threshold = tol * std::max(1.0, b_norm);

  std::vector<std::vector<double>> V(kRestart + 1, std::vector<double>(mm));
  std::vector<std::vector<double>> H(kRestart + 1, std::vector<double>(kRestart, 0.0));
  std::vector<double> cs(kRestart), sn(kRestart), e1(kRestart + 1), y(kRestart + 1), Ax(mm);
  auto dot = [&](const std::vector<double> &u, const std::vector<double> &v) {
    double s = 0.0;
    for (int i = 0; i < mm; ++i) s += u[i] * v[i];
    return s;
  };

  for (int outer = 0; outer < max_iter; outer += kRestart) {
    for (int i = 0; i < mm; ++i) Ax[i] = A.matvec(i, x);
    for (int i = 0; i < mm; ++i) V[0][i] = b[i] - Ax[i];
    double r_norm = std::sqrt(dot(V[0], V[0]));
    if (r_norm <= threshold) return true;
    for (int i = 0; i < mm; ++i) V[0][i] /= r_norm;
    for (auto &a : e1) a = 0.0;
    e1[0] = r_norm;
    int k = 0;
    for (; k < kRestart; ++k) {
      for (int i = 0; i < mm; ++i) Ax[i] = A.matvec(i, V[k]); // w = A v_k
      for (int i = 0; i <= k; ++i) {
        H[i][k] = dot(Ax, V[i]);
        for (int j = 0; j < mm; ++j) Ax[j] -= H[i][k] * V[i][j];
      }
      H[k + 1][k] = std::sqrt(dot(Ax, Ax));
      if (H[k + 1][k] > 1e-300)
        for (int i = 0; i < mm; ++i) V[k + 1][i] = Ax[i] / H[k + 1][k];
      // 应用此前的 Givens 旋转
      for (int i = 0; i < k; ++i) {
        const double t = cs[i] * H[i][k] + sn[i] * H[i + 1][k];
        H[i + 1][k] = -sn[i] * H[i][k] + cs[i] * H[i + 1][k];
        H[i][k] = t;
      }
      const double denom = std::hypot(H[k][k], H[k + 1][k]);
      cs[k] = (denom > 1e-300) ? H[k][k] / denom : 1.0;
      sn[k] = (denom > 1e-300) ? H[k + 1][k] / denom : 0.0;
      H[k][k] = cs[k] * H[k][k] + sn[k] * H[k + 1][k];
      H[k + 1][k] = 0.0;
      const double et = -sn[k] * e1[k];
      e1[k] = cs[k] * e1[k];
      e1[k + 1] = et;
      if (std::fabs(e1[k + 1]) <= threshold) { ++k; break; }
    }
    // 回代解上三角 R y = g
    for (int i = k - 1; i >= 0; --i) {
      double s = e1[i];
      for (int j = i + 1; j < k; ++j) s -= H[i][j] * y[j];
      y[i] = s / (std::fabs(H[i][i]) > 1e-300 ? H[i][i] : 1e-300);
    }
    for (int j = 0; j < k; ++j)
      for (int i = 0; i < mm; ++i) x[i] += y[j] * V[j][i];
    for (int i = 0; i < mm; ++i) Ax[i] = A.matvec(i, x);
    double e2 = 0.0;
    for (int i = 0; i < mm; ++i) { const double ri = b[i] - Ax[i]; e2 += ri * ri; }
    if (std::sqrt(e2) <= threshold) return true;
  }
  return false;
}

// BiCGStab 解一般非对称线性系统（行对角元须非零）；失败回退高斯-赛德尔。
bool bicgstab_solve(const SparseMatrix &A, const std::vector<double> &b,
                    std::vector<double> &x, double tol = 1e-12, int max_iter = 20000) {
  const int mm = A.n;
  x.assign(mm, 0.0);
  std::vector<double> r = b, r_hat = b, p(mm), v(mm), s(mm), t(mm), y(mm), z(mm);
  double b_norm2 = 0.0;
  for (double vv : b) b_norm2 += vv * vv;
  const double threshold = tol * std::max(1.0, std::sqrt(b_norm2));
  auto residual_norm = [&]() {
    double e = 0.0;
    for (double vv : r) e += vv * vv;
    return std::sqrt(e);
  };
  if (residual_norm() <= threshold) return true;
  // 零对角（被抹掉泵吸收的井节点）用 1 兜底，避免预条件除零
  auto precon = [&](int i) { return std::fabs(A.diag[i]) > 1e-300 ? A.diag[i] : 1.0; };
  double rho_prev = 1.0, alpha = 1.0, omega = 1.0;
  for (int it = 0; it < max_iter; ++it) {
    double rho = 0.0;
    for (int i = 0; i < mm; ++i) rho += r_hat[i] * r[i];
    if (std::fabs(rho) < 1e-30) break; // BiCGStab 崩溃，交由回退求解器
    double beta = (rho / rho_prev) * (alpha / omega);
    for (int i = 0; i < mm; ++i) p[i] = r[i] + beta * (p[i] - omega * v[i]);
    for (int i = 0; i < mm; ++i) y[i] = p[i] / precon(i); // 对角（Jacobi）预条件
    for (int i = 0; i < mm; ++i) v[i] = A.matvec(i, y);
    double rhat_v = 0.0;
    for (int i = 0; i < mm; ++i) rhat_v += r_hat[i] * v[i];
    if (std::fabs(rhat_v) < 1e-30) break;
    alpha = rho / rhat_v;
    for (int i = 0; i < mm; ++i) s[i] = r[i] - alpha * v[i];
    double s_norm = 0.0;
    for (double vv : s) s_norm += vv * vv;
    if (std::sqrt(s_norm) <= threshold) {
      for (int i = 0; i < mm; ++i) x[i] += alpha * y[i];
      return true;
    }
    for (int i = 0; i < mm; ++i) z[i] = s[i] / precon(i);
    for (int i = 0; i < mm; ++i) t[i] = A.matvec(i, z);
    double tt = 0.0, ts = 0.0;
    for (int i = 0; i < mm; ++i) {
      tt += t[i] * t[i];
      ts += t[i] * s[i];
    }
    if (tt < 1e-30) break;
    omega = ts / tt;
    for (int i = 0; i < mm; ++i) x[i] += alpha * y[i] + omega * z[i];
    for (int i = 0; i < mm; ++i) r[i] = s[i] - omega * t[i];
    if (residual_norm() <= threshold) return true;
    if (std::fabs(omega) < 1e-30) break;
    rho_prev = rho;
  }
  // 回退：高斯-赛德尔迭代（对角占优 M-矩阵，保证收敛）；零对角行直接取 -非对角项
  r = b;
  x.assign(mm, 0.0);
  for (int it = 0; it < 200000; ++it) {
    for (int i = 0; i < mm; ++i) {
      double sigma = 0.0;
      for (int k = A.row_ptr[i]; k < A.row_ptr[i + 1]; ++k) {
        const int c = A.col_idx[k];
        if (c != i) sigma += A.values[k] * x[c];
      }
      x[i] = (std::fabs(A.diag[i]) > 1e-300) ? (b[i] - sigma) / A.diag[i] : -sigma;
    }
    double e2 = 0.0;
    for (int i = 0; i < mm; ++i) {
      const double ri = b[i] - A.matvec(i, x);
      e2 += ri * ri;
    }
    if (std::sqrt(e2) <= threshold) return true;
  }
  return false;
}

// 追踪系统统一求解：先 BiCGStab（对 (I-P) 类 M-矩阵收敛快），失败再重启动 GMRES。
bool trace_solve(const SparseMatrix &A, const std::vector<double> &b,
                 std::vector<double> &x) {
  if (bicgstab_solve(A, b, x)) return true;
  return gmres_solve(A, b, x);
}

struct FlowNetwork {
  // 增强系统尺寸：0..M-1 砂格，M、M+1 为两口井节点
  int dim = 0;
  SparseMatrix A;                 // (I - P)，停滞节点行为单位行
  std::vector<double> through;    // 各节点总出流量 F_i（井节点为 IN_k）
};

// 由重构场构造有向流动网络（同一套面通量：砂-砂 T=1，砂-井/外墙 T=2）。
bool build_network(const Model &m, const double H[2], const std::vector<double> &head,
                   FlowNetwork &net) {
  const int n = m.n;
  const int M = m.M;
  net.dim = M + 2;
  net.through.assign(net.dim, 0.0);

  std::vector<Triplet> trips;
  trips.reserve(static_cast<size_t>(M) * 6 + 16);

  auto gid = [&](int i, int j) { return m.id[static_cast<size_t>(j) * n + i]; };

  // 砂格行：统计出流边（通量 >0 表示自该格流出），汇入 through[r]
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < n; ++i) {
      const int r = gid(i, j);
      if (r < 0) continue;
      std::vector<Triplet> row_edges; // 本行出流边（col, 原始通量）
      double fr = 0.0;
      auto add_sand_edge = [&](int q, double f) {
        if (f > 0.0) {
          row_edges.push_back({r, q, f});
          fr += f;
        }
      };
      // 西（外墙或相邻格/井）。外墙只是补水来源（h<=1 时通量恒为入流），
      // 不是流动网络的出流转移，故不建边。
      if (i == 0) {
        // 无出流边
      } else {
        const int q = gid(i - 1, j);
        if (q >= 0) add_sand_edge(q, head[r] - head[q]);
        else {
          const int wk = well_at_cell(m, i - 1, j);
          add_sand_edge(M + wk, 2.0 * (head[r] - H[wk]));
        }
      }
      // 东
      if (i == n - 1) {
        // 外墙：无出流边
      } else {
        const int q = gid(i + 1, j);
        if (q >= 0) add_sand_edge(q, head[r] - head[q]);
        else {
          const int wk = well_at_cell(m, i + 1, j);
          add_sand_edge(M + wk, 2.0 * (head[r] - H[wk]));
        }
      }
      // 南
      if (j == 0) {
        // 外墙：无出流边
      } else {
        const int q = gid(i, j - 1);
        if (q >= 0) add_sand_edge(q, head[r] - head[q]);
        else {
          const int wk = well_at_cell(m, i, j - 1);
          add_sand_edge(M + wk, 2.0 * (head[r] - H[wk]));
        }
      }
      // 北
      if (j == n - 1) {
        // 外墙：无出流边
      } else {
        const int q = gid(i, j + 1);
        if (q >= 0) add_sand_edge(q, head[r] - head[q]);
        else {
          const int wk = well_at_cell(m, i, j + 1);
          add_sand_edge(M + wk, 2.0 * (head[r] - H[wk]));
        }
      }
      net.through[r] = fr;
      if (fr > 0.0) {
        for (const auto &e : row_edges) trips.push_back({r, e.col, -e.value / fr});
      }
      trips.push_back({r, r, 1.0}); // 对角；停滞节点为单位行（解取 RHS=0）
    }
  }

  // 井节点行：IN_k = 井周界面入流之和；出流 = 抽走 Q_k + 回流砂体
  for (int k = 0; k < kWellCount; ++k) {
    double in_k = 0.0;
    for (int r : m.faces[k]) {
      const double f = 2.0 * (head[r] - H[k]); // 入井为正
      if (f > 0.0) in_k += f;
    }
    const int wnode = M + k;
    net.through[wnode] = in_k;
    if (in_k > 0.0) {
      // 回流边（井 -> 砂格），通量 = 界面上自井向砂的流量
      for (int r : m.faces[k]) {
        const double f = 2.0 * (head[r] - H[k]);
        if (f < 0.0) trips.push_back({wnode, r, -((-f) / in_k)});
      }
    }
    trips.push_back({wnode, wnode, 1.0}); // 对角；无入水时为单位行
  }

  net.A = build_csr(net.dim, std::move(trips));
  return true;
}

// 单组补水去向：返回逐墙面格结果（仅含被选择的墙面格）。
bool recharge_group(const Model &m, const GroupInput &grp,
                    const RechargeSelection &sel, RechargeGroupResult &out, Error &err) {
  GroupResult gr;
  double H[2], q_direct[2];
  std::vector<double> head;
  if (!solve_group_detail(m, grp, gr, H, q_direct, head)) {
    err.code = ErrorCode::Internal;
    err.message = "泵设定未找到自洽运行状态";
    return false;
  }
  out.flow[0] = q_direct[0];
  out.flow[1] = q_direct[1];
  out.all_zero = (std::fabs(q_direct[0]) < 1e-10 && std::fabs(q_direct[1]) < 1e-10);
  for (auto &row : out.wall_summary) row.fill(0.0);

  // 收集被选择的墙面段（墙, 沿墙号），角格两墙分别成段
  struct Seg {
    int wall, cell, i, j;
  };
  std::vector<Seg> segs;
  const bool all = sel.all_walls;
  auto seg_coord = [&](int w, int c, int &ci, int &cj) {
    if (w == 0) { ci = 0; cj = c; }       // 西墙 x=0，沿墙号即 j
    else if (w == 1) { ci = m.n - 1; cj = c; } // 东墙 x=1
    else if (w == 2) { ci = c; cj = 0; }  // 南墙 y=0，沿墙号即 i
    else { ci = c; cj = m.n - 1; }        // 北墙 y=1
  };
  for (int w = 0; w < kWallCount; ++w) {
    if (!all && !sel.wall_enabled[w]) continue;
    if (!sel.cells.empty()) {
      for (int c : sel.cells) {
        int ci, cj;
        seg_coord(w, c, ci, cj);
        segs.push_back({w, c, ci, cj});
      }
    } else {
      for (int c = 0; c < m.n; ++c) {
        int ci, cj;
        seg_coord(w, c, ci, cj);
        segs.push_back({w, c, ci, cj});
      }
    }
  }

  out.cells.clear();
  out.cells.reserve(segs.size());
  if (out.all_zero) {
    for (const Seg &s : segs)
      out.cells.push_back(RechargeCell{s.wall, s.cell, s.i, s.j, 0.0, {0.0, 0.0}, {0.0, 0.0}});
    return true;
  }

  FlowNetwork net;
  if (!build_network(m, H, head, net)) {
    err.code = ErrorCode::Internal;
    err.message = "补水去向流动网络组装失败";
    return false;
  }
  const int M = m.M, dim = net.dim;

  auto well_rhs = [&](int k) {
    return net.through[M + k] > 0.0 ? q_direct[k] / net.through[M + k] : 0.0;
  };
  // “直抽”矩阵变体：把被排除井变成吸收陷阱（节点行改为单位行、对应 RHS 置 0），
  // 其余所有行（含砂格指向该井的边、该井回流指向砂格的边）保持不变。物理含义：
  // 到达被排除井的包不计入目标井的“直抽”（在该节点取值 0）；由该井回流放出的包
  // 仍在网络中继续传播。单位行保证系统始终非奇异。
  auto direct_matrix = [&](const SparseMatrix &base, int excluded_well) {
    SparseMatrix B = base;
    const int node = M + excluded_well;
    for (int k = B.row_ptr[node]; k < B.row_ptr[node + 1]; ++k) {
      B.values[k] = (B.col_idx[k] == node) ? 1.0 : 0.0;
    }
    B.diag[node] = 1.0;
    return B;
  };

  // 系统 1（捕获）：x0 = 最终被井 0 捕获的概率（两井泵吸收边均保留）。
  std::vector<double> rhs_x0(dim, 0.0), x0;
  rhs_x0[M] = well_rhs(0);
  if (!trace_solve(net.A, rhs_x0, x0)) {
    err.code = ErrorCode::Internal;
    err.message = "捕获概率线性系统求解未收敛";
    return false;
  }
  // 系统 2（井 0 直抽 b0）：排除井 1（进入井 1 即不计入井 0 直抽），井 0 仍吸收。
  const SparseMatrix A_dir1 = direct_matrix(net.A, 1);
  std::vector<double> rhs_b0(dim, 0.0), b0;
  rhs_b0[M] = well_rhs(0);
  if (!trace_solve(A_dir1, rhs_b0, b0)) {
    err.code = ErrorCode::Internal;
    err.message = "回流追踪线性系统求解未收敛";
    return false;
  }
  // 系统 3（井 1 直抽 b1）：排除井 0（进入井 0 即不计入井 1 直抽），井 1 仍吸收。
  const SparseMatrix A_dir0 = direct_matrix(net.A, 0);
  std::vector<double> rhs_b1(dim, 0.0), b1;
  rhs_b1[M + 1] = well_rhs(1);
  if (!trace_solve(A_dir0, rhs_b1, b1)) {
    err.code = ErrorCode::Internal;
    err.message = "回流追踪线性系统求解未收敛";
    return false;
  }

  double total_recharge = 0.0;
  for (const Seg &s : segs) {
    const int r = m.id[static_cast<size_t>(s.j) * m.n + s.i];
    const double recharge = 2.0 * (kWallHead - head[r]); // 该段墙面补水量
    const double f0 = x0[r];
    const double f1 = 1.0 - f0;
    double to0 = recharge * f0;
    double to1 = recharge * f1;
    // 经另一口井“回流”后才被抽出的部分 = 抽出量 - 未经该井回流的直抽量。
    // b0/b1 为不经过另一口井（不被其回流边放出）即到达本井的概率。
    double via0 = to0 - recharge * b0[r]; // 井 0 抽出量中先经井 1 回流的部分
    double via1 = to1 - recharge * b1[r]; // 井 1 抽出量中先经井 0 回流的部分
    // 数值残差清理（物理量非负，且不超过各自抽出量）
    if (std::fabs(to0) < 1e-12) to0 = 0.0;
    if (std::fabs(to1) < 1e-12) to1 = 0.0;
    via0 = std::min(std::max(via0, 0.0), to0);
    via1 = std::min(std::max(via1, 0.0), to1);
    RechargeCell cell;
    cell.wall = s.wall;
    cell.cell = s.cell;
    cell.i = s.i;
    cell.j = s.j;
    cell.recharge = recharge;
    cell.to_well = {to0, to1};
    cell.via_other = {via0, via1};
    out.cells.push_back(cell);

    auto &summ = out.wall_summary[s.wall];
    summ[0] += recharge;
    summ[1] += to0;
    summ[2] += to1;
    summ[3] += via0;
    summ[4] += via1;
    total_recharge += recharge;
  }
  out.total_recharge = total_recharge;
  out.total_pumped = q_direct[0] + q_direct[1];
  return true;
}

} // namespace

const char *error_code_name(ErrorCode code) {
  switch (code) {
    case ErrorCode::Ok: return "OK";
    case ErrorCode::InvalidJson: return "INVALID_JSON";
    case ErrorCode::InvalidGrid: return "INVALID_GRID";
    case ErrorCode::InvalidWellCenter: return "INVALID_WELL_CENTER";
    case ErrorCode::WellOutOfBounds: return "WELL_OUT_OF_BOUNDS";
    case ErrorCode::WellTouchingWall: return "WELL_TOUCHING_WALL";
    case ErrorCode::WellsColliding: return "WELLS_COLLIDING";
    case ErrorCode::InvalidGroups: return "INVALID_GROUPS";
    case ErrorCode::InvalidTarget: return "INVALID_TARGET";
    case ErrorCode::InvalidStopHead: return "INVALID_STOP_HEAD";
    case ErrorCode::InvalidSelection: return "INVALID_SELECTION";
    case ErrorCode::Internal: return "INTERNAL";
  }
  return "UNKNOWN";
}

const char *pump_mode_name(int mode) {
  switch (mode) {
    case static_cast<int>(PumpMode::Full): return "full";
    case static_cast<int>(PumpMode::Stopped): return "stopped";
    case static_cast<int>(PumpMode::Threshold): return "threshold";
  }
  return "unknown";
}

bool solve(const Request &request, Result &result, Error &error) {
  result = Result{};
  Error validation_error;
  if (!validate_request(request, validation_error)) {
    error = validation_error;
    return false;
  }

  Model model;
  Error build_error;
  if (!build_model(request, model, build_error)) {
    error = build_error;
    return false;
  }

  result.n = request.n;
  result.dx = model.dx;
  result.center_grid = model.center_grid;
  result.block = model.block;
  result.groups.resize(request.groups.size());
  for (size_t gi = 0; gi < request.groups.size(); ++gi) {
    if (!solve_group(model, request.groups[gi], result.groups[gi])) {
      error.code = ErrorCode::Internal;
      error.message = "第 " + std::to_string(gi + 1) + " 组泵设定未找到自洽运行状态";
      return false;
    }
  }
  return true;
}

bool solve_recharge(const Request &request, const RechargeSelection &selection,
                    RechargeResult &result, Error &error) {
  result = RechargeResult{};
  Error validation_error;
  if (!validate_request(request, validation_error)) {
    error = validation_error;
    return false;
  }
  // 选择校验：墙面号由 wall_enabled 固定 4 项；格号须在 0..N-1
  for (int c : selection.cells) {
    if (c < 0 || c >= request.n) {
      error.code = ErrorCode::InvalidSelection;
      error.message = "沿墙格号必须在 0.." + std::to_string(request.n - 1) + " 之间，收到 " +
                      std::to_string(c);
      return false;
    }
  }

  Model model;
  Error build_error;
  if (!build_model(request, model, build_error)) {
    error = build_error;
    return false;
  }

  result.n = request.n;
  result.dx = model.dx;
  result.groups.resize(request.groups.size());
  for (size_t gi = 0; gi < request.groups.size(); ++gi) {
    if (!recharge_group(model, request.groups[gi], selection, result.groups[gi], error))
      return false;
  }
  return true;
}

} // namespace sandbox
