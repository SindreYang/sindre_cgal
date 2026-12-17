// 仅在一次性算法进程调用会直接写原生日志的求解入口。
#pragma once

#include <nanobind/nanobind.h>
#include <stdexcept>

namespace surface_uv {
inline void require_single_task_worker()
{
    namespace nb = nanobind;
    const auto active=nb::module_::import_("sindre_cgal.isolation").attr("_is_single_task_worker")();
    if (!nb::cast<bool>(active))
        throw std::runtime_error("This native algorithm requires the one-off worker in sindre_cgal.parameterization");
}
}
