#pragma once

#include "compas.h"
#include <nanobind/stl/string.h>
#include <string>

namespace exact_curve {
// 公开构造器接收 NumPy 和坐标序列，只转换实数，不丢弃复数的虚部。
template<class Dense>
Dense numeric_rows(nb::handle coordinates) {
    const auto np=nb::module_::import_("numpy");
    const auto rows=np.attr("asarray")(coordinates);
    const auto kind=nb::cast<std::string>(rows.attr("dtype").attr("kind"));
    if (kind!="i" && kind!="u" && kind!="f")
        throw std::invalid_argument("Exact curve geometry needs real numeric coordinates");
    const auto array=np.attr("ascontiguousarray")(rows,"dtype"_a="float64");
    return nb::cast<Dense>(array);
}
}
