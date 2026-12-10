// 选定孔补面的边界、拓扑和数组契约。
#pragma once
#include "checked_mesh_query.h"
#include <array>
#include <utility>
#include <vector>

namespace hole_filling {
using mesh_query::Mesh;
using mesh_query::VRef;
using mesh_query::FRef;
using Matrix=compas::RowMatrixXd;
using Faces=compas::RowMatrixXi;
using Loop=std::vector<int>;
using LoopEntry=std::pair<Loop,Mesh::Halfedge_index>;
using Tri=std::array<int,3>;
Mesh checked_input(VRef v,FRef f,bool check_geometry);
std::vector<LoopEntry> loops(const Mesh& mesh);
Tri face_rows(const Mesh& mesh,Mesh::Face_index face);
void validate_patch(const Mesh& mesh,int old_vertices,int old_faces,const Loop& boundary);
void validate_output(VRef v,FRef f);
}
