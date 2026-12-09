// cli.cpp — 命令行入口：从文件参数或 stdin 读取请求 JSON，向 stdout 输出响应 JSON。
// 退出码：0 成功；2 请求/校验错误；3 内部错误；64 用法/读文件错误。
// 用法：
//   sandbox-cli [--recharge] [请求文件]
//   --recharge / recharge：调用补水去向 API（默认调用 /solve 试算 API）
#include "sandbox/c_api.h"

#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

int main(int argc, char **argv) {
  bool recharge = false;
  const char *file_arg = nullptr;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    if (a == "--recharge" || a == "recharge" || a == "--trace") {
      recharge = true;
    } else if (a == "--solve" || a == "solve") {
      recharge = false;
    } else if (!a.empty() && a[0] == '-') {
      std::fprintf(stderr, "未知参数: %s\n", argv[i]);
      return 64;
    } else {
      file_arg = argv[i];
    }
  }

  std::string input;
  if (file_arg != nullptr) {
    std::ifstream in(file_arg, std::ios::binary);
    if (!in) {
      std::fprintf(stderr, "无法打开请求文件: %s\n", file_arg);
      return 64;
    }
    std::ostringstream ss;
    ss << in.rdbuf();
    input = ss.str();
  } else {
    std::ostringstream ss;
    ss << std::cin.rdbuf();
    input = ss.str();
  }

  char *out = nullptr;
  int status = recharge
                   ? sb_recharge_json(input.c_str(), input.size(), &out)
                   : sb_solve_json(input.c_str(), input.size(), &out);
  if (out != nullptr) {
    std::fwrite(out, 1, std::strlen(out), stdout);
    std::fputc('\n', stdout);
    sb_free_string(out);
  } else {
    std::fprintf(stderr, "求解库未返回结果（status=%d）\n", status);
    return 3;
  }
  if (status == 0) return 0;
  return status == 1 ? 2 : 3;
}
