#pragma once

#include "fmt/format.h"

namespace precice::xml {

struct TagLocation {
  int first = -1;
  int last  = -1;

  void operator=(int line)
  {
    first = line;
    last  = line;
  }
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
