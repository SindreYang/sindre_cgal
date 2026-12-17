// 通用 PLC 的精确谓词、浮点构造原生后端。
#include "constrained_plc_common.h"

void bind_constrained_plc_exact(nb::module_& m);
NB_MODULE(_constrained_plc, m)
{
    using namespace constrained_plc;
    register_plc<PLC<compas::Kernel>>(m, "ConstrainedPLC");
    bind_constrained_plc_exact(m);
}
