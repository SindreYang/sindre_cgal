# 仅目标 _streamline_tracing 的 CGAL 6.2.1 原生布线安全适配。
# 保留上游版权、Delaunay 候选、步进和饱和策略，不改安装的上游头文件。
if(NOT DEFINED INPUT OR NOT DEFINED OUTPUT OR NOT EXISTS "${INPUT}" OR "${INPUT}" STREQUAL "${OUTPUT}")
    message(FATAL_ERROR "Expected the pinned original CGAL header and a distinct build-tree output")
endif()
file(SHA256 "${INPUT}" input_sha)
if(NOT input_sha STREQUAL "5290ce7910fe36f036c437d60481c5183dcb1b9ec3bc527eddde671c285eed0f")
    message(FATAL_ERROR "CGAL 6.2.1 Stream_lines_2.h changed; review the safety overlay")
endif()
file(READ "${INPUT}" src)
string(REPLACE [===[#include <iostream>]===] [===[#include <iostream>
#include <stdexcept>]===] src "${src}")
string(REPLACE [===[  while(!vector_field_2.is_in_domain(seed_point))
    {
      // std::cout << "searching valid seed point..\n";
      seed_point = Point_2(die_x(), die_y());
    }
]===] [===[  for (int attempts=0; !vector_field_2.is_in_domain(seed_point); ++attempts)
    {
      if (attempts==16'384)
        throw std::runtime_error("CGAL streamline layout could not find a seed inside the field");
      seed_point = Point_2(die_x(), die_y());
    }
]===] src "${src}")
string(REPLACE [===[      FT fDist =
  CGAL::squared_radius(
           pFace_handle->vertex(0)->point(),
           pFace_handle->vertex(1)->point(),
           pFace_handle->vertex(2)->point()) * 4.0;]===] [===[      if (m_DT.is_infinite(Face_handle(pFace_handle))) continue;
      FT fDist = m_DT.geom_traits().compute_squared_radius_2_object()(
           pFace_handle->vertex(0)->point(),
           pFace_handle->vertex(1)->point(),
           pFace_handle->vertex(2)->point()) * 4.0;]===] src "${src}")
string(REPLACE [===[  FT dist;
  Point_2 new_point = Point_2 (]===] [===[  FT dist;
  bool trial_inserted = false;
  const auto insert_trial = [&](const Point_2& p, const Face_handle& hint)
    {
      const auto before = m_DT.number_of_vertices();
      const auto v = insert_point(p,hint,dist,true);
      trial_inserted = m_DT.number_of_vertices() != before;
      return v;
    };
  Point_2 new_point = Point_2 (]===] src "${src}")
string(REPLACE [===[insert_point(new_point, stl_vertices.front()->face(), dist, true);]===] [===[insert_trial(new_point, stl_vertices.front()->face());]===] src "${src}")
string(REPLACE [===[insert_point(new_point, stl_vertices.front()->face(), dist,true);]===] [===[insert_trial(new_point, stl_vertices.front()->face());]===] src "${src}")
string(REPLACE [===[insert_point(new_point, stl_vertices.back()->face(), dist, true);]===] [===[insert_trial(new_point, stl_vertices.back()->face());]===] src "${src}")
string(REPLACE [===[insert_point(new_point, stl_vertices.back()->face(), dist,true);]===] [===[insert_trial(new_point, stl_vertices.back()->face());]===] src "${src}")
string(REPLACE [===[Vertex_handle m_Vertex_handle = insert_point(new_point, dist, true);
        while]===] [===[Vertex_handle m_Vertex_handle = insert_trial(new_point, Face_handle());
        while]===] src "${src}")
string(REPLACE [===[while ((dist <= separating_distance)&&(!list_of_point.empty()))]===] [===[while (trial_inserted && dist <= separating_distance && !list_of_point.empty()
              && stl.size() > static_cast<std::size_t>(sampling_step)+1)]===] src "${src}")
string(REPLACE [===[const Vector_field_2 & vector_field_2, Vertex_container_2 stl_vertices, int i,]===] [===[const Vector_field_2 & vector_field_2, const Vertex_container_2& stl_vertices, int i,]===] src "${src}")
string(REPLACE [===[if ((i!=0) && (i!=(size_))){// && (std::div(i,10).rem!=0)){]===] [===[if (i>1 && i<size_) {]===] src "${src}")
string(REPLACE [===[      (m_DT.is_edge(pVertex_handle,m_Vertex_handle,pFace_handle,iIndex))]===] [===[      (pVertex_handle!=m_Vertex_handle &&
       m_DT.is_edge(pVertex_handle,m_Vertex_handle,pFace_handle,iIndex))]===] src "${src}")
string(REPLACE [===[  Point_2 p0 = pVertex_handle->point();
  Point_2 c = m_DT.circumcenter(pFace_handle);
  FT fDist = distance(p0,c);
  bool b = vector_field_2.is_in_domain(c) && (fDist >= fSepStl_seed);]===] [===[  Point_2 c;
  FT fDist = 0;
  const auto candidate = [&](const Face_handle& face) {
    if (m_DT.is_infinite(face)) return false;
    c = m_DT.circumcenter(face);
    if (!vector_field_2.is_in_domain(c)) return false;
    fDist = distance(face->vertex(0)->point(),c);
    return fDist >= fSepStl_seed;
  };
  bool b = candidate(pFace_handle);]===] src "${src}")
string(REPLACE [===[  p0 = pFace_handle->neighbor(iIndex)->vertex(0)->point();
  c = m_DT.circumcenter(pFace_handle->neighbor(iIndex));
  fDist = distance(p0,c);
  b = vector_field_2.is_in_domain(c) && (fDist >= fSepStl_seed);]===] [===[  b = candidate(pFace_handle->neighbor(iIndex));]===] src "${src}")
string(REPLACE [===[  pq.push(Pq_element_max_l);
  pq.push(Pq_element_max_r);]===] [===[  if (il>0) pq.push(Pq_element_max_l);
  if (ir>0) pq.push(Pq_element_max_r);]===] src "${src}")
string(REPLACE [===[  Point_2 p0 = pFace_handle->vertex(0)->point();
  Point_2 c = m_DT.circumcenter(pFace_handle);]===] [===[  if (m_DT.is_infinite(Face_handle(pFace_handle))) continue;
  Point_2 p0 = pFace_handle->vertex(0)->point();
  Point_2 c = m_DT.circumcenter(pFace_handle);]===] src "${src}")
string(REPLACE [===[  Vertex_handle v0, v1, v2;
  Face_handle fr;
  bool b0,b;
  Pq_element m_Pq_element;
  do{
    CGAL_assertion(!pq.empty());
    m_Pq_element = pq.top();
    v0 = m_Pq_element.template get<0>();
    v1 = m_Pq_element.template get<1>();
    v2 = m_Pq_element.template get<2>();
    distance = m_Pq_element.template get<3>().second;
    pq.pop();
    b0 = m_DT.is_face(v0,v1,v2,fr);
    if (b0){
      seed_point_ = m_Pq_element.template get<3>().first;}
    b = (!pq.empty());
  }while ((b)&&(!b0));
  Biggest_circle = m_Pq_element;
  return b;]===] [===[  while (!pq.empty())
    {
      const Pq_element element = pq.top();
      pq.pop();
      Face_handle face;
      if (m_DT.is_face(element.template get<0>(),element.template get<1>(),
                       element.template get<2>(),face) && !m_DT.is_infinite(face))
        {
          const auto& circle = element.template get<3>();
          distance = circle.second;
          seed_point_ = circle.first;
          Biggest_circle = element;
          return true;
        }
    }
  return false;]===] src "${src}")
set(expected_sha "d722121913c2afad6769f3afe37a655746d7ddeddded21bf78e9c249208ba41e")
string(SHA256 actual_sha "${src}")
if(NOT actual_sha STREQUAL expected_sha)
    message(FATAL_ERROR "Unexpected generated CGAL Stream_lines_2.h contents")
endif()
if(EXISTS "${OUTPUT}")
    file(SHA256 "${OUTPUT}" old_sha)
    if(old_sha STREQUAL expected_sha)
        return()
    endif()
endif()
get_filename_component(parent "${OUTPUT}" DIRECTORY)
file(MAKE_DIRECTORY "${parent}")
# file(WRITE) 在 Windows 上将 LF 变为 CRLF；显式生成和已锁定字节一致的头文件。
# CONFIGURE 自带最后一个 LF，替换模板变量一次，不展开上游内容中的模板字符。
string(REGEX REPLACE "\n$" "" overlay_payload "${src}")
file(CONFIGURE OUTPUT "${OUTPUT}.tmp" CONTENT "@overlay_payload@" @ONLY NEWLINE_STYLE LF)
file(SHA256 "${OUTPUT}.tmp" written_sha)
if(NOT written_sha STREQUAL expected_sha)
    message(FATAL_ERROR "Generated streamline header bytes differ from the expected overlay")
endif()
file(RENAME "${OUTPUT}.tmp" "${OUTPUT}")
