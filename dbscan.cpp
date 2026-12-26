#include "dbscan.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <nanoflann/nanoflann.hpp>
#include <vector>

#if defined(__AVX2__)
#include <immintrin.h>
#elif defined(__SSE2__)
#include <emmintrin.h>
#endif

namespace {

inline float get_pt(const point2& p, std::size_t dim)
{
    if (dim == 0) return p.x;
    return p.y;
}

inline float get_pt(const point3& p, std::size_t dim)
{
    if (dim == 0) return p.x;
    if (dim == 1) return p.y;
    return p.z;
}

template<typename Point>
struct adaptor
{
    const std::span<const Point>& points;
    explicit adaptor(const std::span<const Point>& points) : points(points) {}

    inline std::size_t kdtree_get_point_count() const { return points.size(); }

    inline float kdtree_get_pt(const std::size_t idx, const std::size_t dim) const
    {
        return get_pt(points[idx], dim);
    }

    template <class BBOX>
    bool kdtree_get_bbox(BBOX& /*bb*/) const { return false; }

    const float* elem_ptr(const std::size_t idx) const
    {
        return &points[idx].x;
    }
};

template<int n_cols, typename DataSource>
struct L2_Direct_Adaptor
{
    using ElementType = float;
    using DistanceType = float;

    const DataSource& data_source;

    explicit L2_Direct_Adaptor(const DataSource& ds) : data_source(ds) {}

    inline DistanceType evalMetric(const float* a, const std::size_t b_idx, std::size_t) const
    {
        const auto& b = data_source.points[b_idx];
        const float dx = a[0] - b.x;
        const float dy = a[1] - b.y;
        float res = 0.0f;
        res += dx * dx;
        res += dy * dy;
        if constexpr (n_cols == 3)
        {
            const float dz = a[2] - b.z;
            res += dz * dz;
        }
        return res;
    }

    template <typename U, typename V>
    inline DistanceType accum_dist(const U a, const V b, const std::size_t) const
    {
        const DistanceType diff = a - b;
        return diff * diff;
    }
};

struct RadiusIndexResultSet
{
    using DistanceType = float;
    using IndexType = std::size_t;

    const float radius;
    std::vector<std::size_t>& hits;

    RadiusIndexResultSet(float r, std::vector<std::size_t>& out)
        : radius(r), hits(out)
    {
        hits.clear();
    }

    inline void init() { hits.clear(); }
    inline void clear() { hits.clear(); }
    inline std::size_t size() const { return hits.size(); }
    inline bool full() const { return true; }

    inline bool addPoint(float dist, std::size_t index)
    {
        if (dist < radius) hits.push_back(index);
        return true;
    }

    inline float worstDist() const { return radius; }
};

void sort_clusters(std::vector<std::vector<size_t>>& clusters)
{
    for (auto& cluster : clusters)
    {
        std::sort(cluster.begin(), cluster.end());
    }
}

template<int n_cols, typename Adaptor>
auto dbscan_kdtree(const Adaptor& adapt, float eps, int min_pts) -> std::vector<std::vector<size_t>>
{
    const float eps_sq = eps * eps;
    const auto min_pts_u = static_cast<std::size_t>(min_pts);
    using namespace nanoflann;
    using my_kd_tree_t = KDTreeSingleIndexAdaptor<L2_Direct_Adaptor<n_cols, Adaptor>, Adaptor, n_cols>;

    auto index = my_kd_tree_t(n_cols, adapt, KDTreeSingleIndexAdaptorParams(10));
    index.buildIndex();

    const auto n_points = adapt.kdtree_get_point_count();
    auto visited = std::vector<std::uint8_t>(n_points, 0);
    auto clusters = std::vector<std::vector<size_t>>();
    auto hits = std::vector<size_t>();
    auto worklist = std::vector<size_t>();
    const SearchParams params(32, 0.f, false);

    for (size_t i = 0; i < n_points; i++)
    {
        if (visited[i]) continue;

        RadiusIndexResultSet seed_set(eps_sq, hits);
        index.radiusSearchCustomCallback(adapt.elem_ptr(i), seed_set, params);
        if (hits.size() < min_pts_u) continue;

        visited[i] = 1;
        auto cluster = std::vector<size_t>{i};
        worklist.clear();
        for (const size_t nb : hits)
        {
            if (!visited[nb])
            {
                visited[nb] = 1;
                worklist.push_back(nb);
                cluster.push_back(nb);
            }
        }

        while (!worklist.empty())
        {
            const auto nb_idx = worklist.back();
            worklist.pop_back();

            RadiusIndexResultSet sub_set(eps_sq, hits);
            index.radiusSearchCustomCallback(adapt.elem_ptr(nb_idx), sub_set, params);
            if (hits.size() >= min_pts_u)
            {
                for (const size_t sub : hits)
                {
                    if (!visited[sub])
                    {
                        visited[sub] = 1;
                        worklist.push_back(sub);
                        cluster.push_back(sub);
                    }
                }
            }
        }
        clusters.emplace_back(std::move(cluster));
    }
    sort_clusters(clusters);
    return clusters;
}

inline std::uint64_t hash_key(std::uint64_t k)
{
    k ^= k >> 33;
    k *= 0xff51afd7ed558ccdULL;
    k ^= k >> 33;
    k *= 0xc4ceb9fe1a85ec53ULL;
    k ^= k >> 33;
    return k;
}

inline std::uint64_t pack_key2(std::uint32_t cx, std::uint32_t cy)
{
    return (static_cast<std::uint64_t>(cx) << 32) | static_cast<std::uint64_t>(cy);
}

inline std::uint64_t pack_key3(std::uint32_t cx, std::uint32_t cy, std::uint32_t cz)
{
    return (static_cast<std::uint64_t>(cx) << 42) |
           (static_cast<std::uint64_t>(cy) << 21) |
           static_cast<std::uint64_t>(cz);
}

struct CellEntry
{
    std::uint64_t key;
    std::uint32_t start;
    std::uint32_t end;
};

constexpr std::uint64_t EMPTY_KEY = std::numeric_limits<std::uint64_t>::max();

inline const CellEntry* find_cell(const CellEntry* table, std::size_t mask, std::uint64_t key)
{
    std::size_t slot = static_cast<std::size_t>(hash_key(key)) & mask;
    while (true)
    {
        const std::uint64_t tk = table[slot].key;
        if (tk == key) return &table[slot];
        if (tk == EMPTY_KEY) return nullptr;
        slot = (slot + 1) & mask;
    }
}

template<int n_cols>
inline std::size_t scan_cell_l2(
    const float* px, const float* py, const float* pz,
    std::uint32_t start, std::uint32_t end,
    float qx, float qy, float qz, float eps_sq,
    const std::uint8_t* visited,
    std::vector<std::uint32_t>& unvisited_hits)
{
    std::size_t count = 0;
    std::uint32_t k = start;

#if defined(__AVX2__)
    const __m256 vqx = _mm256_set1_ps(qx);
    const __m256 vqy = _mm256_set1_ps(qy);
    const __m256 vqz = (n_cols == 3) ? _mm256_set1_ps(qz) : _mm256_setzero_ps();
    const __m256 veps = _mm256_set1_ps(eps_sq);
#if defined(__GNUC__) || defined(__clang__)
    __extension__ typedef float v8f __attribute__((vector_size(32)));
    const v8f vzero = {};
#endif

    for (; k + 8 <= end; k += 8)
    {
        const __m256 dx = _mm256_sub_ps(vqx, _mm256_loadu_ps(px + k));
        const __m256 dy = _mm256_sub_ps(vqy, _mm256_loadu_ps(py + k));
#if defined(__GNUC__) || defined(__clang__)
        // Accumulate from zero in x, y[, z] order so FP contraction matches nanoflann's L2 loop.
        const v8f vdx = reinterpret_cast<v8f>(dx);
        const v8f vdy = reinterpret_cast<v8f>(dy);
        v8f vd2 = vzero;
        vd2 += vdx * vdx;
        vd2 += vdy * vdy;
        if constexpr (n_cols == 3)
        {
            const v8f vdz = reinterpret_cast<v8f>(_mm256_sub_ps(vqz, _mm256_loadu_ps(pz + k)));
            vd2 += vdz * vdz;
        }
        const __m256 d2 = reinterpret_cast<__m256>(vd2);
#else
        __m256 d2 = _mm256_add_ps(_mm256_mul_ps(dx, dx), _mm256_mul_ps(dy, dy));
        if constexpr (n_cols == 3)
        {
            const __m256 dz = _mm256_sub_ps(vqz, _mm256_loadu_ps(pz + k));
            d2 = _mm256_add_ps(d2, _mm256_mul_ps(dz, dz));
        }
#endif
        unsigned mask = static_cast<unsigned>(_mm256_movemask_ps(_mm256_cmp_ps(d2, veps, _CMP_LT_OQ)));
        if (mask)
        {
            count += static_cast<std::size_t>(std::popcount(mask));
            while (mask)
            {
                const unsigned bit = static_cast<unsigned>(std::countr_zero(mask));
                const std::uint32_t idx = k + bit;
                if (!visited[idx]) unvisited_hits.push_back(idx);
                mask &= mask - 1;
            }
        }
    }
#elif defined(__SSE2__)
    const __m128 vqx = _mm_set1_ps(qx);
    const __m128 vqy = _mm_set1_ps(qy);
    const __m128 vqz = (n_cols == 3) ? _mm_set1_ps(qz) : _mm_setzero_ps();
    const __m128 veps = _mm_set1_ps(eps_sq);
#if defined(__GNUC__) || defined(__clang__)
    __extension__ typedef float v4f __attribute__((vector_size(16)));
    const v4f vzero = {};
#endif

    for (; k + 4 <= end; k += 4)
    {
        const __m128 dx = _mm_sub_ps(vqx, _mm_loadu_ps(px + k));
        const __m128 dy = _mm_sub_ps(vqy, _mm_loadu_ps(py + k));
#if defined(__GNUC__) || defined(__clang__)
        const v4f vdx = reinterpret_cast<v4f>(dx);
        const v4f vdy = reinterpret_cast<v4f>(dy);
        v4f vd2 = vzero;
        vd2 += vdx * vdx;
        vd2 += vdy * vdy;
        if constexpr (n_cols == 3)
        {
            const v4f vdz = reinterpret_cast<v4f>(_mm_sub_ps(vqz, _mm_loadu_ps(pz + k)));
            vd2 += vdz * vdz;
        }
        const __m128 d2 = reinterpret_cast<__m128>(vd2);
#else
        __m128 d2 = _mm_add_ps(_mm_mul_ps(dx, dx), _mm_mul_ps(dy, dy));
        if constexpr (n_cols == 3)
        {
            const __m128 dz = _mm_sub_ps(vqz, _mm_loadu_ps(pz + k));
            d2 = _mm_add_ps(d2, _mm_mul_ps(dz, dz));
        }
#endif
        unsigned mask = static_cast<unsigned>(_mm_movemask_ps(_mm_cmplt_ps(d2, veps)));
        if (mask)
        {
            count += static_cast<std::size_t>(std::popcount(mask));
            while (mask)
            {
                const unsigned bit = static_cast<unsigned>(std::countr_zero(mask));
                const std::uint32_t idx = k + bit;
                if (!visited[idx]) unvisited_hits.push_back(idx);
                mask &= mask - 1;
            }
        }
    }
#endif

    for (; k < end; ++k)
    {
        const float dx = qx - px[k];
        const float dy = qy - py[k];
        float d2 = 0.0f;
        d2 += dx * dx;
        d2 += dy * dy;
        if constexpr (n_cols == 3)
        {
            const float dz = qz - pz[k];
            d2 += dz * dz;
        }
        if (d2 < eps_sq)
        {
            ++count;
            if (!visited[k]) unvisited_hits.push_back(k);
        }
    }
    return count;
}

template<int n_cols, typename Point>
auto dbscan_grid(const std::span<const Point>& data, float eps, int min_pts) -> std::vector<std::vector<size_t>>
{
    const std::size_t n = data.size();
    if (n == 0) return {};

    const float eps_sq = eps * eps;
    const auto min_pts_u = static_cast<std::size_t>(min_pts);

    // Fall back to the KD-tree when eps or coordinates cannot be safely binned.
    bool use_grid = (eps > 0.0f) && std::isfinite(eps_sq) && (eps_sq > 0.0f) &&
                    (n <= static_cast<std::size_t>(std::numeric_limits<std::uint32_t>::max() - 1));
    double min_x = std::numeric_limits<double>::infinity(), max_x = -min_x;
    double min_y = min_x, max_y = -min_x;
    double min_z = min_x, max_z = -min_x;

    if (use_grid)
    {
        for (std::size_t i = 0; i < n; ++i)
        {
            const float x = data[i].x;
            const float y = data[i].y;
            if (!std::isfinite(x) || !std::isfinite(y)) { use_grid = false; break; }
            if (x < min_x) min_x = x;
            if (x > max_x) max_x = x;
            if (y < min_y) min_y = y;
            if (y > max_y) max_y = y;
            if constexpr (n_cols == 3)
            {
                const float z = data[i].z;
                if (!std::isfinite(z)) { use_grid = false; break; }
                if (z < min_z) min_z = z;
                if (z > max_z) max_z = z;
            }
        }
    }

    // Pad cell width slightly in double so |a - b| < eps implies |cell(a) - cell(b)| <= 1.
    const double cell_width = static_cast<double>(eps) * (1.0 + 1e-6);
    const double inv_cell = 1.0 / cell_width;
    const double max_axis = (n_cols == 3) ? 2000000.0 : 1000000000.0;
    if (use_grid)
    {
        const double sx = (max_x - min_x) * inv_cell;
        const double sy = (max_y - min_y) * inv_cell;
        if (!std::isfinite(sx) || !std::isfinite(sy) || sx > max_axis || sy > max_axis)
            use_grid = false;
        if constexpr (n_cols == 3)
        {
            const double sz = (max_z - min_z) * inv_cell;
            if (!std::isfinite(sz) || sz > max_axis) use_grid = false;
        }
    }

    if (!use_grid)
    {
        const auto adapt = adaptor<Point>(data);
        return dbscan_kdtree<n_cols>(adapt, eps, min_pts);
    }

    std::size_t table_cap = 16;
    while (table_cap < n * 2) table_cap <<= 1;
    const std::size_t table_mask = table_cap - 1;

    std::vector<CellEntry> table(table_cap, CellEntry{EMPTY_KEY, 0, 0});
    std::vector<std::uint32_t> pt_slot(n);
    std::vector<std::uint32_t> orig_cx(n), orig_cy(n), orig_cz(n_cols == 3 ? n : 0);
    std::vector<std::uint32_t> active_slots;
    active_slots.reserve(std::min<std::size_t>(n, 4096));

    // Shift by +1 so neighbor offset -1 never underflows unsigned cell indices.
    for (std::size_t i = 0; i < n; ++i)
    {
        const auto cx = static_cast<std::uint32_t>((static_cast<double>(data[i].x) - min_x) * inv_cell) + 1u;
        const auto cy = static_cast<std::uint32_t>((static_cast<double>(data[i].y) - min_y) * inv_cell) + 1u;
        orig_cx[i] = cx;
        orig_cy[i] = cy;

        std::uint64_t key;
        if constexpr (n_cols == 2)
        {
            key = pack_key2(cx, cy);
        }
        else
        {
            const auto cz = static_cast<std::uint32_t>((static_cast<double>(data[i].z) - min_z) * inv_cell) + 1u;
            orig_cz[i] = cz;
            key = pack_key3(cx, cy, cz);
        }

        std::size_t slot = static_cast<std::size_t>(hash_key(key)) & table_mask;
        while (true)
        {
            if (table[slot].key == key)
            {
                table[slot].end++;
                break;
            }
            if (table[slot].key == EMPTY_KEY)
            {
                table[slot].key = key;
                table[slot].end = 1;
                active_slots.push_back(static_cast<std::uint32_t>(slot));
                break;
            }
            slot = (slot + 1) & table_mask;
        }
        pt_slot[i] = static_cast<std::uint32_t>(slot);
    }

    // Prefix sum cell counts into contiguous CSR ranges.
    std::uint32_t running = 0;
    for (const std::uint32_t slot : active_slots)
    {
        const std::uint32_t cnt = table[slot].end;
        table[slot].start = running;
        table[slot].end = running;
        running += cnt;
    }

    // Pack points into cell-contiguous SoA arrays for vector L2 scans.
    std::vector<float> px(n), py(n), pz(n_cols == 3 ? n : 0);
    std::vector<std::uint32_t> orig_of_sorted(n);
    std::vector<std::uint32_t> sorted_of_orig(n);
    std::vector<std::uint32_t> cell_x(n), cell_y(n), cell_z(n_cols == 3 ? n : 0);

    for (std::size_t i = 0; i < n; ++i)
    {
        const std::uint32_t dst = table[pt_slot[i]].end++;
        px[dst] = data[i].x;
        py[dst] = data[i].y;
        cell_x[dst] = orig_cx[i];
        cell_y[dst] = orig_cy[i];
        if constexpr (n_cols == 3)
        {
            pz[dst] = data[i].z;
            cell_z[dst] = orig_cz[i];
        }
        orig_of_sorted[dst] = static_cast<std::uint32_t>(i);
        sorted_of_orig[i] = dst;
    }

    const float* px_ptr = px.data();
    const float* py_ptr = py.data();
    const float* pz_ptr = (n_cols == 3) ? pz.data() : nullptr;
    const CellEntry* tbl = table.data();

    auto query_neighbors = [&](std::uint32_t s_idx, const std::uint8_t* vis, std::vector<std::uint32_t>& hits) -> std::size_t {
        hits.clear();
        const float qx = px_ptr[s_idx];
        const float qy = py_ptr[s_idx];
        const float qz = (n_cols == 3) ? pz_ptr[s_idx] : 0.0f;
        const std::uint32_t cx = cell_x[s_idx];
        const std::uint32_t cy = cell_y[s_idx];
        std::size_t total = 0;

        if constexpr (n_cols == 2)
        {
            for (int dx = -1; dx <= 1; ++dx)
            {
                const std::uint32_t nx = static_cast<std::uint32_t>(static_cast<int>(cx) + dx);
                for (int dy = -1; dy <= 1; ++dy)
                {
                    const std::uint32_t ny = static_cast<std::uint32_t>(static_cast<int>(cy) + dy);
                    if (const CellEntry* ce = find_cell(tbl, table_mask, pack_key2(nx, ny)))
                    {
                        total += scan_cell_l2<2>(px_ptr, py_ptr, nullptr, ce->start, ce->end,
                                                 qx, qy, 0.0f, eps_sq, vis, hits);
                    }
                }
            }
        }
        else
        {
            const std::uint32_t cz = cell_z[s_idx];
            for (int dx = -1; dx <= 1; ++dx)
            {
                const std::uint32_t nx = static_cast<std::uint32_t>(static_cast<int>(cx) + dx);
                for (int dy = -1; dy <= 1; ++dy)
                {
                    const std::uint32_t ny = static_cast<std::uint32_t>(static_cast<int>(cy) + dy);
                    for (int dz = -1; dz <= 1; ++dz)
                    {
                        const std::uint32_t nz = static_cast<std::uint32_t>(static_cast<int>(cz) + dz);
                        if (const CellEntry* ce = find_cell(tbl, table_mask, pack_key3(nx, ny, nz)))
                        {
                            total += scan_cell_l2<3>(px_ptr, py_ptr, pz_ptr, ce->start, ce->end,
                                                     qx, qy, qz, eps_sq, vis, hits);
                        }
                    }
                }
            }
        }
        return total;
    };

    // Traverse in original point order so cluster ordering matches upstream.
    std::vector<std::uint8_t> visited(n, 0);
    std::vector<std::vector<size_t>> clusters;
    std::vector<std::uint32_t> hits;
    std::vector<std::uint32_t> worklist;

    for (std::size_t i = 0; i < n; ++i)
    {
        const std::uint32_t s_i = sorted_of_orig[i];
        if (visited[s_i]) continue;

        const std::size_t total = query_neighbors(s_i, visited.data(), hits);
        if (total < min_pts_u) continue;

        visited[s_i] = 1;
        std::vector<size_t> cluster{i};
        worklist.clear();

        for (const std::uint32_t nb : hits)
        {
            if (!visited[nb])
            {
                visited[nb] = 1;
                worklist.push_back(nb);
                cluster.push_back(orig_of_sorted[nb]);
            }
        }

        while (!worklist.empty())
        {
            const std::uint32_t nb_s = worklist.back();
            worklist.pop_back();

            const std::size_t sub_total = query_neighbors(nb_s, visited.data(), hits);
            if (sub_total >= min_pts_u)
            {
                for (const std::uint32_t sub : hits)
                {
                    if (!visited[sub])
                    {
                        visited[sub] = 1;
                        worklist.push_back(sub);
                        cluster.push_back(orig_of_sorted[sub]);
                    }
                }
            }
        }

        clusters.emplace_back(std::move(cluster));
    }

    sort_clusters(clusters);
    return clusters;
}

} // namespace

auto dbscan(const std::span<const point2>& data, float eps, int min_pts) -> std::vector<std::vector<size_t>>
{
    return dbscan_grid<2>(data, eps, min_pts);
}

auto dbscan(const std::span<const point3>& data, float eps, int min_pts) -> std::vector<std::vector<size_t>>
{
    return dbscan_grid<3>(data, eps, min_pts);
}
