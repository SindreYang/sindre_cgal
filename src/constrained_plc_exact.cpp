// 通用 PLC 的精确谓词、精确构造原生后端。
#include "constrained_plc_common.h"

void bind_constrained_plc_exact(nb::module_& m)
{
    using namespace constrained_plc;
    register_plc<PLC<K>>(m, "ExactConstrainedPLC");
}
