#pragma once
#include "exact_polynomial_io.h"
#include <CGAL/Algebraic_kernel_d_1.h>

namespace algebraic_root_state {
using AK=CGAL::Algebraic_kernel_d_1<exact_polynomial::Q>;
struct Root {
    AK::Algebraic_real_1 value;
};
}
