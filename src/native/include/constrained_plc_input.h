// 通用 PLC 的验证后约束实体与紧凑标签映射。
#pragma once
#include "tri3_common.h"

namespace constrained_plc {
using Polygons = std::vector<std::vector<std::size_t>>;

struct ValidatedInput {
    Polygons faces;
    std::vector<int> patch_numbers, labels;
};

ValidatedInput validate(const tri3::Rows& rows, const tri3::Indices& indices,
                        const tri3::Indices& starts, const tri3::Indices& patches);
} // namespace constrained_plc
