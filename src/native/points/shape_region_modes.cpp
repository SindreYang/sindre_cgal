#include "compas.h"

void register_shape_regions_2(nb::module_&);
void register_shape_regions_3(nb::module_&);
void register_shape_regions_mesh(nb::module_&);
void register_shape_regions_segments(nb::module_&);

NB_MODULE(_shape_region_modes,m)
{
    register_shape_regions_2(m);
    register_shape_regions_3(m);
    register_shape_regions_mesh(m);
    register_shape_regions_segments(m);
}
