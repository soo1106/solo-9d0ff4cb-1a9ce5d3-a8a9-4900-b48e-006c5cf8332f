// sandbox/sandbox.h — 砂箱双井稳态达西渗流试算核心库（C++17）
//
// 模型：单位方形砂箱 [0,1]^2，渗透系数 K=1，四壁水头恒为 1。
// 两口方井边长 1/8（半边长 1/16），井内等水头（未知量 H_i），
// 井心位于 1/16 格点（对 N∈{32,64,128} 的 N×N 网格与网格线严格对齐）。
// 逐组泵设定按“停泵水头”规则求解互补问题，返回井水头、实抽量与四壁补水量。
//
// 该头文件是供试验台直接链接调用的 C++ API；另有 extern "C" ABI 见 c_api.h，
// 以及 JSON 行接口（sandbox-cli / HTTP 服务）。
#ifndef SANDBOX_SANDBOX_H
#define SANDBOX_SANDBOX_H

#include <array>
#include <cstddef>
#include <string>
#include <vector>

namespace sandbox {

inline constexpr int kGridChoices[3] = {32, 64, 128};
inline constexpr int kMaxGroups = 32;
inline constexpr int kWellCount = 2;

inline constexpr double kBoxSize = 1.0;     // 单位方形砂箱边长
inline constexpr double kWallHead = 1.0;  // 四壁水头
inline constexpr double kConductivity = 1.0;
inline constexpr double kWellSide = 1.0 / 8.0;   // 方井边长
inline constexpr double kWellHalf = 1.0 / 16.0;  // 方井半边长

// 错误码（同时用于 JSON 响应中的 error_code 字符串）
enum class ErrorCode {
  Ok = 0,
  InvalidJson = 10,       // 请求 JSON 无法解析
  InvalidGrid = 11,       // 每边格数不是 32/64/128
  InvalidWellCenter = 12, // 井心坐标非法（非有限数等）
  WellOutOfBounds = 13,   // 井越界
  WellTouchingWall = 14,  // 井贴壁（与外边界接触）
  WellsColliding = 15,    // 两井相碰（相交或相切）
  InvalidGroups = 16,     // 泵设定组数不在 1..32
  InvalidTarget = 17,     // 目标流量不在 0..5
  InvalidStopHead = 18,   // 停泵水头不在 0..1
  InvalidSelection = 19,  // 补水去向查询的墙面/格号选择非法
  Internal = 99           // 数值求解内部错误
};

struct WellInput {
  double x = 0.0;
  double y = 0.0;
};

struct GroupInput {
  std::array<double, kWellCount> target{0.0, 0.0};      // 各井目标流量 0..5
  std::array<double, kWellCount> stop_head{0.0, 0.0};    // 各井停泵水头 0..1
};

struct Request {
  int n = 128;                                   // 每边格数
  std::array<WellInput, kWellCount> wells{
      WellInput{3.0 / 8.0, 0.5}, WellInput{5.0 / 8.0, 0.5}};
  std::vector<GroupInput> groups;                // 1..32 组
};

// 泵状态：足额抽 / 停抽 / 恰在停泵水头（节流，实抽量在 [0,目标]）
enum class PumpMode { Full = 0, Stopped = 1, Threshold = 2 };

struct GroupResult {
  std::array<double, kWellCount> head{0.0, 0.0};       // 各井水头 H_i
  std::array<double, kWellCount> flow{0.0, 0.0};       // 各井实抽量 Q_i（正=抽出）
  // 四壁补水量，顺序固定为：西墙 x=0、东墙 x=1、南墙 y=0、北墙 y=1
  std::array<double, 4> wall{0.0, 0.0, 0.0, 0.0};
  double total_recharge = 0.0; // 四壁补水之和
  double total_pumped = 0.0;   // 两井实抽之和
  double balance_error = 0.0;  // total_recharge - total_pumped
  std::array<int, kWellCount> mode{0, 0};              // PumpMode 整数
};

struct Result {
  int n = 0;
  double dx = 0.0;
  // 每口井在网格线索引下的中心 (cxg, cyg) 与井块半开区间 [i0,i1)×[j0,j1)
  std::array<std::array<int, 2>, kWellCount> center_grid{};
  std::array<std::array<int, 4>, kWellCount> block{};  // i0,i1,j0,j1
  std::vector<GroupResult> groups;
};

struct Error {
  ErrorCode code = ErrorCode::Ok;
  std::string message; // 面向调用方的中文说明
};

// 校验整单并逐组求解。任何校验失败都返回 false 且不产生部分结果。
bool solve(const Request &request, Result &result, Error &error);

// 错误码对应的稳定机器可读名称，如 "WELLS_COLLIDING"
const char *error_code_name(ErrorCode code);

// 泵状态名称："full" / "stopped" / "threshold"
const char *pump_mode_name(int mode);

// JSON 便捷接口：解析容错 schema 的请求 JSON，返回响应 JSON 字符串。
// 无论成功或校验失败，返回的 JSON 都含 "ok" 字段。
std::string solve_json(const std::string &request_json);

// 同上，但额外返回状态：0 成功；1 请求/校验错误；2 内部错误。
// 供 C ABI 与 CLI 决定退出码 / HTTP 状态。
struct JsonReply {
  int status = 0; // 0 ok, 1 validation, 2 internal
  std::string body;
};
JsonReply solve_json_reply(const std::string &request_json);

// ============================================================================
// 补水去向（recharge destination）：逐墙面格给出补水如何分配到两口井，
// 以及各井抽出量中“先经另一口井回到砂体”的部分。
//
// 模型约定（与 /solve 同一套离散面通量）：
//   - 砂格与井内各自充分混合：进入节点的水按各出流边的流量比例分流；
//   - 停抽井仍可有水进出（净抽量为 0，进入的水全部从井周界面返回砂体）；
//   - 墙面每段网格面（同一角格的两个墙面分别计量）是一个补水来源；
//   - 每格两井分配量之和严格等于该段补水量；四壁汇总复原 /solve 各井实抽量。
// ============================================================================

// 墙面编号：0=西 x=0、1=东 x=1、2=南 y=0、3=北 y=1
inline constexpr int kWallCount = 4;

// 查询选择：wall<0（或 all_walls=true）表示四壁所有格；否则查询指定墙面
struct RechargeSelection {
  bool all_walls = true;          // true：四壁所有格（4N 段，角格两墙各计一次）
  std::array<bool, kWallCount> wall_enabled{true, true, true, true};
  std::vector<int> cells;         // 沿墙格号（0..N-1）；空表示该墙全取
};

// 单段墙面补水的去向
struct RechargeCell {
  int wall = 0;                   // 0/1/2/3 = 西/东/南/北
  int cell = 0;                   // 沿墙格号 j 或 i（0..N-1）
  int i = 0;                      // 该墙面相邻砂格的网格坐标 (i,j)
  int j = 0;
  double recharge = 0.0;          // 该段墙面补水量（正=由墙外流入）
  std::array<double, kWellCount> to_well{0.0, 0.0};   // 分配到两井的量
  std::array<double, kWellCount> via_other{0.0, 0.0}; // 各井抽出量中先经另一口井回流的部分
};

struct RechargeGroupResult {
  std::array<double, kWellCount> flow{0.0, 0.0};      // 两井实抽量（与 /solve 一致）
  std::vector<RechargeCell> cells;                    // 逐墙面格结果
  // 四壁汇总（顺序 西/东/南/北）：每壁 {补水量, 到井0, 到井1, 井0经井1, 井1经井0}
  std::array<std::array<double, 5>, kWallCount> wall_summary{};
  double total_recharge = 0.0;
  double total_pumped = 0.0;
  bool all_zero = false;          // 两井实抽量均为零（各项返回零）
};

struct RechargeResult {
  int n = 0;
  double dx = 0.0;
  std::vector<RechargeGroupResult> groups;
};

// 计算补水去向。请求（井位、网格、泵组）校验规则与 solve 完全相同；
// selection 非法（墙面号越界、格号越界）时返回 false 且 code=InvalidSelection。
bool solve_recharge(const Request &request, const RechargeSelection &selection,
                    RechargeResult &result, Error &error);

// 补水去向 JSON 便捷接口（请求与 /solve 同格式，另可带 wall/walls/cells/all_walls 选择）。
std::string recharge_json(const std::string &request_json);
JsonReply recharge_json_reply(const std::string &request_json);

} // namespace sandbox

#endif // SANDBOX_SANDBOX_H
