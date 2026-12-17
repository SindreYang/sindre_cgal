# CGAL 6.2.1 将 POLYLINE 扫掠后生成的孤立点接入所属面。
# 保持原始批量扫掠和集合标记，只补齐点与面的拓扑关联。
file(SHA256 "${INPUT}" digest)
if(NOT digest STREQUAL "0362817b50e1cfda32f1b2a26a978ff676c07ae14b8b161d3eb6ba92cb19a8f3")
    message(FATAL_ERROR "Unexpected CGAL Nef_2 overlayer header; recheck isolated polyline vertices")
endif()
file(READ "${INPUT}" source)
string(REPLACE "  (void)/* Face_handle f_outer = */ this->new_face();"
               "  Face_handle f_outer = this->new_face();" patched "${source}")
set(before [=[
    link_as_hole(f,e);
  }
}

template <typename Below_info>
Face_handle determine_face(]=])
set(after [=[
    link_as_hole(f,e);
  }
  // Modified by sindre-cgal on 2026-12-17: link isolated polyline points like polygon points.
  Vertex_iterator v, v_end = this->vertices_end();
  for (v = this->vertices_begin(); v != v_end; ++v) {
    if ( !is_isolated(v) ) continue;
    Halfedge_handle e_below = D.halfedge_below(v);
    if ( e_below == Halfedge_handle() )
      link_as_isolated_vertex(f_outer,v);
    else
      link_as_isolated_vertex(face(e_below),v);
  }
}

template <typename Below_info>
Face_handle determine_face(]=])
string(REPLACE "${before}" "${after}" patched "${patched}")
if(EXISTS "${OUTPUT}")
    file(READ "${OUTPUT}" current)
    if("${current}" STREQUAL "${patched}")
        return()
    endif()
endif()
file(WRITE "${OUTPUT}" "${patched}")
