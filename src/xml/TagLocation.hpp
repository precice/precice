#pragma once

#include <string>
#include "fmt/format.h"

namespace precice::xml {

class ConfigParser;

struct TagLocation {
  int           first  = -1;
  int           last   = -1;
  ConfigParser *parser = nullptr;

  void operator=(int line)
  {
    first = line;
    last  = line;
  }

  std::string formatContext() const;
};
} // namespace precice::xml

template <>
struct precice::fmt::formatter<::precice::xml::TagLocation> : formatter<string_view> {
  template <typename FormatContext>
  auto format(const ::precice::xml::TagLocation &v, FormatContext &ctx) const
  {
    if (v.first == v.last || v.last == -1) {
      return precice::fmt::format_to(ctx.out(), "line {}", v.first);
    } else {
      return precice::fmt::format_to(ctx.out(), "lines {}-{}", v.first, v.last);
    }
  }
};
