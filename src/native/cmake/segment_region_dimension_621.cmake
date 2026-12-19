# CGAL 6.2.1: use the existing dimension-aware kernel operations for both
# Segment_2 and Segment_3 in the angular test of the native seed-line region.
file(SHA256 "${INPUT}" digest)
if(NOT digest STREQUAL "9d31f39c7736bbb0c6ac9f7247f6288284d5cdb4f1c17933dd44bb8b30ffe3d7")
    message(FATAL_ERROR "Unexpected Line_segment_region header; recheck the dimension adaptation")
endif()
file(READ "${INPUT}" source)
set(old [=[
        typename GeomTraits::Compute_scalar_product_3 scalar_product = m_traits.compute_scalar_product_3_object();
        typename GeomTraits::Construct_vector_3 vector = m_traits.construct_vector_3_object();
        typename GeomTraits::Compute_squared_length_3 sq_length = m_traits.compute_squared_length_3_object();

        const Vector_3 seed_dir = vector(seed_s, seed_t);
        const Vector_3 query_dir = vector(s, t);

        typename GeomTraits::FT sc_prod = scalar_product(seed_dir, query_dir);

        return CGAL::compare(CGAL::square(m_cos_value_threshold)
          * sq_length(seed_dir) * sq_length(query_dir),
          CGAL::square(sc_prod)) == SMALLER;]=])
set(new [=[
        const Vector seed_dir = seed_t - seed_s;
        const Vector query_dir = t - s;
        const FT sc_prod = m_scalar_product(seed_dir, query_dir);

        return CGAL::compare(CGAL::square(m_cos_value_threshold)
          * m_squared_length(seed_dir) * m_squared_length(query_dir),
          CGAL::square(sc_prod)) == SMALLER;]=])
string(FIND "${source}" "${old}" marker)
if(marker LESS 0)
    message(FATAL_ERROR "Expected the upstream hardcoded 3D angular check")
endif()
string(REPLACE "${old}" "${new}" result "${source}")
string(LENGTH "${source}" before)
string(LENGTH "${result}" after)
string(LENGTH "${old}" old_size)
string(LENGTH "${new}" new_size)
math(EXPR expected "${before} - ${old_size} + ${new_size}")
if(NOT after EQUAL expected)
    message(FATAL_ERROR "Expected exactly one segment angular check to adapt")
endif()
if(EXISTS "${OUTPUT}")
    file(READ "${OUTPUT}" current)
    if(result STREQUAL current)
        return()
    endif()
endif()
file(WRITE "${OUTPUT}" "${result}")
