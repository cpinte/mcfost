#include <voro++/voro++.hh>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <random>
#include <vector>
using namespace voro;

/*
  Parallel Voronoi tesselation with voro++ 0.4.6.

  voro++ sorts the points in a uniform grid of blocks and computes a cell by testing every point
  of the cell's own block, then the neighbouring blocks. The grid is sized for 5.6 points per
  block on average, so concentrated point sets (discs, stitched simulations) put up to ~1e6
  points in a few blocks and the cells there cost ~0.05 us per point of the block (X132).

  Subdomains: the points are split by a kd-tree (median splits along the longest axis) into
  subdomains of at most subdomain_size points. Each subdomain is tesselated in its own voro++
  container, built from the points of its bounding box enlarged by a halo, with a grid sized for
  these points. A cell computed in such a container is exact if no point outside the container
  can cut it: every point that can cut a cell of maximum radius r lies within 2 r of the cell's
  point, so the cell is accepted if the distance to every face of the container that is not a
  face of the global domain is at least 2 r (the cell then does not touch these faces either).

  Rejected cells (near the halo boundary, or large cells: surface of discs, edges of the point
  set) are repaired: the cell is rebuilt in the global domain from the neighbours it had in the
  container, then the point nearest to each vertex of the cell (kd-tree search) cuts the cell if
  it lies inside the sphere centred on the vertex and passing through the cell's point, until
  these spheres are empty, which defines the exact Voronoi cell. The global container is only used for the cells of the
  stars and for cells removed by voro++. Large cells are not shortcut by the cut at threshold h:
  the transport uses the full cell of cut cells.

  The subdomains do not depend on the number of threads, and the points are put in every
  container in the same shuffled order: the tesselation is the same for any number of threads
  and with any compiler. All the cells use the tolerance of the global container.

  The threads are OpenMP threads created on the Fortran side (Voronoi.f90), so this file needs
  no OpenMP. Threads take subdomains from a shared atomic counter. Call sequence:
    voro_init_C        serial: global container, stellar neighbours, kd-tree, per-thread buffers
    voro_compute_C     once per thread, inside an OpenMP parallel region
    voro_neighbours_C  serial: neighbour counts -> first/last indices, total
    voro_get_neighbours_C  copies the neighbour list (Fortran indices) and frees everything
*/

namespace {

const int subdomain_size = 8192;     // maximum number of points of a subdomain (kd-tree node)
const int kd_bucket = 32;            // maximum number of points of a kd-tree leaf (queries)
const double halo_spacing = 6.0;     // halo around a subdomain, in mean inter-point spacings
const double points_per_block = 5.6; // as in voro++ pre_container

container *con = nullptr; // global container
std::vector<voro_compute<container> *> vcs;
int n_cells_ = 0, nx_ = 0, ny_ = 0, nz_ = 0, n_threads_ = 0;
double limits_[6];
double max_len_sq_ = 0.; // of the global container: same tolerance for all the cells

// inputs (Fortran arrays that stay allocated during the tesselation)
double *x_ = nullptr, *y_ = nullptr, *z_ = nullptr, *h_ = nullptr;
double threshold_ = 0., cutting_distance_o_h_ = 0.;
std::vector<double> cutting_vectors_; // 3 * n_vectors
std::vector<int> stellar_id_;
std::vector<double> stellar_radius_;
std::vector<int> has_a_star; // id of the star a cell is a neighbour of, -1 otherwise

// outputs
double *volume_ = nullptr;
bool *was_cell_cut_ = nullptr, *stellar_neighb_ = nullptr;

// neighbours: per-thread buffers, located per cell
std::vector<std::vector<int>> nb_buf;
std::vector<int> cell_thread, cell_count;
std::vector<long long> cell_offset, first_nb;

// position of each point in the global container (block, index in the block), -1 if absent
std::vector<int> glob_ijk, glob_q;

// shuffled insertion order: rank of each point
std::vector<int> rank_;

// kd-tree
struct kd_node
{
  int lo, hi;        // points perm[lo:hi)
  int left, right;   // children, -1 for a leaf
  double bb[6];      // bounding box of the points
};
std::vector<kd_node> nodes;
std::vector<int> perm;
std::vector<int> subdomains;  // kd-tree nodes of the subdomains
std::vector<int> owner_;      // subdomain of each point, -1 if not in the global container

std::atomic<int> next_subdomain(0), cells_done(0), error_flag(0);
std::atomic<long long> n_exact(0), n_repaired(0), n_global(0);
int n_kd = 0;

void progress_bar(float progress)
{
  int barWidth = 50;
  std::cout << " " << std::setfill(' ') << std::setw(3) << int(progress * 100.0) << "%";
  std::cout << " |";
  int pos = barWidth * progress;
  for (int i = 0; i < barWidth; ++i)
    std::cout << (i < pos ? "=" : " ");
  std::cout << "| \r";
  std::cout.flush();
  if (progress >= 1.0)
    std::cout << std::endl;
}

int index_star(int icell)
{
  for (size_t k = 0; k < stellar_id_.size(); k++)
    if (icell == stellar_id_[k])
      return int(k);
  return -1;
}

inline void block_coordinates(int ijk, int nx, int ny, int &i, int &j, int &k)
{
  k = ijk / (nx * ny);
  j = (ijk - k * nx * ny) / nx;
  i = ijk - k * nx * ny - j * nx;
}

inline double coord(int id, int axis)
{
  return axis == 0 ? x_[id] : (axis == 1 ? y_[id] : z_[id]);
}

// Grid of blocks for a box holding n points, as in voro++ pre_container (at least 1 block per
// dimension, at most 1024)
void grid_size(int n, const double b[6], int &nx, int &ny, int &nz)
{
  double dx = b[1] - b[0], dy = b[3] - b[2], dz = b[5] - b[4];
  double ilscale = std::cbrt(n / (points_per_block * dx * dy * dz));
  nx = std::max(1, std::min(1024, int(dx * ilscale + 1)));
  ny = std::max(1, std::min(1024, int(dy * ilscale + 1)));
  nz = std::max(1, std::min(1024, int(dz * ilscale + 1)));
}

// kd-tree of the points of the global container, down to kd_bucket points per leaf. The first
// nodes with at most subdomain_size points (depth first) are the subdomains.
void build_kd_tree()
{
  nodes.clear();
  subdomains.clear();
  n_kd = int(perm.size());
  owner_.assign(n_cells_, -1);
  if (n_kd == 0)
    return;
  nodes.reserve(4 * (n_kd / kd_bucket + 1));
  std::vector<std::pair<int, bool>> stack; // node, inside a subdomain
  nodes.push_back(kd_node{0, n_kd, -1, -1, {0, 0, 0, 0, 0, 0}});
  stack.push_back(std::make_pair(0, false));
  while (!stack.empty())
  {
    int in = stack.back().first;
    bool in_sub = stack.back().second;
    stack.pop_back();
    kd_node nd = nodes[in];
    double bb[6] = {1e300, -1e300, 1e300, -1e300, 1e300, -1e300};
    for (int m = nd.lo; m < nd.hi; m++)
    {
      int id = perm[m];
      bb[0] = std::min(bb[0], x_[id]); bb[1] = std::max(bb[1], x_[id]);
      bb[2] = std::min(bb[2], y_[id]); bb[3] = std::max(bb[3], y_[id]);
      bb[4] = std::min(bb[4], z_[id]); bb[5] = std::max(bb[5], z_[id]);
    }
    for (int a = 0; a < 6; a++)
      nodes[in].bb[a] = bb[a];
    if (!in_sub && nd.hi - nd.lo <= subdomain_size)
    {
      in_sub = true;
      int l = int(subdomains.size());
      subdomains.push_back(in);
      for (int m = nd.lo; m < nd.hi; m++)
        owner_[perm[m]] = l;
    }
    if (nd.hi - nd.lo <= kd_bucket)
      continue;
    int axis = 0;
    double ext = bb[1] - bb[0];
    if (bb[3] - bb[2] > ext) { axis = 1; ext = bb[3] - bb[2]; }
    if (bb[5] - bb[4] > ext) { axis = 2; }
    int mid = nd.lo + (nd.hi - nd.lo) / 2;
    // strict total order (coordinate, then index): the two halves do not depend on the
    // nth_element implementation
    std::nth_element(perm.begin() + nd.lo, perm.begin() + mid, perm.begin() + nd.hi,
                     [axis](int a, int b) {
                       double ca = coord(a, axis), cb = coord(b, axis);
                       return ca < cb || (ca == cb && a < b);
                     });
    int left = int(nodes.size());
    nodes.push_back(kd_node{nd.lo, mid, -1, -1, {0, 0, 0, 0, 0, 0}});
    nodes.push_back(kd_node{mid, nd.hi, -1, -1, {0, 0, 0, 0, 0, 0}});
    nodes[in].left = left;
    nodes[in].right = left + 1;
    stack.push_back(std::make_pair(left + 1, in_sub));
    stack.push_back(std::make_pair(left, in_sub));
  }
}

inline bool in_box(int id, const double b[6])
{
  return x_[id] >= b[0] && x_[id] <= b[1] && y_[id] >= b[2] && y_[id] <= b[3] && z_[id] >= b[4] && z_[id] <= b[5];
}

inline bool disjoint(const double bb[6], const double b[6])
{
  return bb[0] > b[1] || bb[1] < b[0] || bb[2] > b[3] || bb[3] < b[2] || bb[4] > b[5] || bb[5] < b[4];
}

inline bool box_inside(const double bb[6], const double b[6])
{
  return bb[0] >= b[0] && bb[1] <= b[1] && bb[2] >= b[2] && bb[3] <= b[3] && bb[4] >= b[4] && bb[5] <= b[5];
}

// Points of the kd-tree in the (closed) box b, appended to out
void collect_box(const double b[6], std::vector<int> &out)
{
  if (nodes.empty())
    return;
  std::vector<int> stack;
  stack.push_back(0);
  while (!stack.empty())
  {
    const kd_node &nd = nodes[stack.back()];
    stack.pop_back();
    if (disjoint(nd.bb, b))
      continue;
    if (box_inside(nd.bb, b))
      out.insert(out.end(), perm.begin() + nd.lo, perm.begin() + nd.hi);
    else if (nd.left < 0)
    {
      for (int m = nd.lo; m < nd.hi; m++)
        if (in_box(perm[m], b))
          out.push_back(perm[m]);
    }
    else
    {
      stack.push_back(nd.right);
      stack.push_back(nd.left);
    }
  }
}

// Number of points of the kd-tree in the (closed) box b; stops counting above max_count.
// (Separate from collect_box: with a "count only if out == nullptr" argument, classic icpc 2023
// -O2/-O3 dropped the null test and crashed in vector::insert.)
long long count_box(const double b[6], long long max_count)
{
  long long count = 0;
  if (nodes.empty())
    return 0;
  std::vector<int> stack;
  stack.push_back(0);
  while (!stack.empty())
  {
    const kd_node &nd = nodes[stack.back()];
    stack.pop_back();
    if (disjoint(nd.bb, b))
      continue;
    if (box_inside(nd.bb, b))
      count += nd.hi - nd.lo;
    else if (nd.left < 0)
    {
      for (int m = nd.lo; m < nd.hi; m++)
        if (in_box(perm[m], b))
          count++;
    }
    else
    {
      stack.push_back(nd.right);
      stack.push_back(nd.left);
    }
    if (count > max_count)
      return count;
  }
  return count;
}

// Nearest point of the kd-tree to c, strictly closer than sqrt(r2), excluding the points in
// excl (small, unsorted). Returns -1 if there is none.
int query_nearest(const double c[3], double r2, const std::vector<int> &excl, std::vector<int> &stack)
{
  int best = -1;
  double best_d2 = r2;
  if (nodes.empty())
    return -1;
  stack.clear();
  stack.push_back(0);
  while (!stack.empty())
  {
    const kd_node &nd = nodes[stack.back()];
    stack.pop_back();
    double d2 = 0.;
    for (int a = 0; a < 3; a++)
    {
      double d = 0.;
      if (c[a] < nd.bb[2 * a]) d = nd.bb[2 * a] - c[a];
      else if (c[a] > nd.bb[2 * a + 1]) d = c[a] - nd.bb[2 * a + 1];
      d2 += d * d;
    }
    if (d2 >= best_d2)
      continue;
    if (nd.left < 0)
    {
      for (int m = nd.lo; m < nd.hi; m++)
      {
        int id = perm[m];
        double dx = x_[id] - c[0], dy = y_[id] - c[1], dz = z_[id] - c[2];
        double e2 = dx * dx + dy * dy + dz * dz;
        if (e2 < best_d2 && std::find(excl.begin(), excl.end(), id) == excl.end())
        {
          best_d2 = e2;
          best = id;
        }
      }
    }
    else
    {
      // nearer child last (popped first)
      const kd_node &a = nodes[nd.left], &b = nodes[nd.right];
      double da = 0., db = 0.;
      for (int ax = 0; ax < 3; ax++)
      {
        double d = 0.;
        if (c[ax] < a.bb[2 * ax]) d = a.bb[2 * ax] - c[ax];
        else if (c[ax] > a.bb[2 * ax + 1]) d = c[ax] - a.bb[2 * ax + 1];
        da += d * d;
        d = 0.;
        if (c[ax] < b.bb[2 * ax]) d = b.bb[2 * ax] - c[ax];
        else if (c[ax] > b.bb[2 * ax + 1]) d = c[ax] - b.bb[2 * ax + 1];
        db += d * d;
      }
      if (da <= db) { stack.push_back(nd.right); stack.push_back(nd.left); }
      else { stack.push_back(nd.left); stack.push_back(nd.right); }
    }
  }
  return best;
}

void free_all()
{
  for (auto vc : vcs)
    delete vc;
  vcs.clear();
  delete con;
  con = nullptr;
  std::vector<std::vector<int>>().swap(nb_buf);
  std::vector<int>().swap(cell_thread);
  std::vector<int>().swap(cell_count);
  std::vector<long long>().swap(cell_offset);
  std::vector<long long>().swap(first_nb);
  std::vector<int>().swap(has_a_star);
  std::vector<int>().swap(glob_ijk);
  std::vector<int>().swap(glob_q);
  std::vector<int>().swap(rank_);
  std::vector<kd_node>().swap(nodes);
  std::vector<int>().swap(perm);
  std::vector<int>().swap(subdomains);
  std::vector<int>().swap(owner_);
}

// Neighbours, cut at threshold h and at the surface of the stars, volume: from the (exact) cell
// c of point pid. Returns false on error.
bool finalise_cell(voronoicell_neighbor &c, int pid, int thread_id, std::vector<int> &vi)
{
  std::vector<int> &buf = nb_buf[thread_id];
  const int n_vectors = int(cutting_vectors_.size() / 3);

  // Neighbours: Fortran index of the cell, or the (negative) wall id
  c.neighbors(vi);
  cell_thread[pid] = thread_id;
  cell_offset[pid] = (long long)buf.size();
  cell_count[pid] = int(vi.size());
  for (size_t f = 0; f < vi.size(); f++)
    buf.push_back(vi[f] >= 0 ? vi[f] + 1 : vi[f]);

  // If the Voronoi cell is elongated, we intersect it with a dodecahedron
  double delta_edge = sqrt(c.max_radius_squared());
  if (delta_edge > threshold_ * h_[pid])
  {
    double cutting_distance = cutting_distance_o_h_ * h_[pid];
    // planes at 0.5 x vector length from the centre of the cell --> extra factor 2
    for (int l = 0; l < n_vectors; l++)
      c.plane(cutting_vectors_[3 * l], cutting_vectors_[3 * l + 1], cutting_vectors_[3 * l + 2],
              2 * cutting_distance);
    was_cell_cut_[pid] = true;
  }
  volume_[pid] = c.volume(); // after the eventual cut

  // If the cell is a star's neighbour, cut it at the surface of the star
  int icell_star = has_a_star[pid];
  if (icell_star > -1)
  {
    stellar_neighb_[pid] = true;
    int i_star = index_star(icell_star);
    double sx = x_[icell_star] - x_[pid];
    double sy = y_[icell_star] - y_[pid];
    double sz = z_[icell_star] - z_[pid];
    double d_to_star = sqrt(sx * sx + sy * sy + sz * sz);

    if (d_to_star < 2 * stellar_radius_[i_star])
    {
      double cutting_distance = d_to_star - stellar_radius_[i_star];
      if (cutting_distance < 0)
      {
        std::cout << "Voro++ error: cell " << pid << " is inside star " << i_star << std::endl;
        return false;
      }
      double f = 1. / d_to_star;
      c.plane(sx * f, sy * f, sz * f, cutting_distance);
      volume_[pid] = c.volume();
    }
  }
  return true;
}

// Per-thread work arrays
struct work_arrays
{
  std::vector<int> vi, pts, cut_ids, stack, removed;
  std::vector<double> v;
};

// Repairs the cell c of point pid computed in a sub-container: rebuilt in the global domain
// from its neighbours, then, for every vertex, cut by the point nearest to the vertex if it is
// closer than the cell's point (inside the vertex sphere), until all these spheres are empty. Returns false if the cell was removed or
// did not converge (it is then computed in the global container).
bool repair_cell(voronoicell_neighbor &c, int pid, work_arrays &w)
{
  const double px = x_[pid], py = y_[pid], pz = z_[pid];
  c.neighbors(w.vi);
  c.init(limits_[0] - px, limits_[1] - px, limits_[2] - py, limits_[3] - py, limits_[4] - pz, limits_[5] - pz);
  w.cut_ids.clear();
  for (int id : w.vi)
    if (id >= 0)
    {
      if (!c.nplane(x_[id] - px, y_[id] - py, z_[id] - pz, id))
        return false;
      w.cut_ids.push_back(id);
    }

  // cut_ids also holds pid, so that the nearest-point search skips them
  w.cut_ids.push_back(pid);
  for (int iter = 0; iter < 10000; iter++)
  {
    c.vertices(px, py, pz, w.v);
    int n_new = 0;
    for (size_t m = 0; m < w.v.size(); m += 3)
    {
      double vc[3] = {w.v[m], w.v[m + 1], w.v[m + 2]};
      double dx = vc[0] - px, dy = vc[1] - py, dz = vc[2] - pz;
      double r2 = (dx * dx + dy * dy + dz * dz) * (1. - 1e-12);
      int id = query_nearest(vc, r2, w.cut_ids, w.stack);
      if (id < 0)
        continue;
      if (!c.nplane(x_[id] - px, y_[id] - py, z_[id] - pz, id))
        return false;
      w.cut_ids.push_back(id);
      n_new++;
    }
    if (n_new == 0)
      return true;
  }
  return false;
}

// Sub-container: box b (closed query box) and which of its faces are faces of the global domain
struct sub_box
{
  double b[6];
  bool global_face[6];
};

// Clips box b to the global domain and flags the faces on the domain boundary
void clip_box(sub_box &s)
{
  for (int a = 0; a < 3; a++)
  {
    if (s.b[2 * a] <= limits_[2 * a]) { s.b[2 * a] = limits_[2 * a]; s.global_face[2 * a] = true; }
    else s.global_face[2 * a] = false;
    if (s.b[2 * a + 1] >= limits_[2 * a + 1]) { s.b[2 * a + 1] = limits_[2 * a + 1]; s.global_face[2 * a + 1] = true; }
    else s.global_face[2 * a + 1] = false;
  }
}

// Cell of point pid (of maximum radius r) is exact in sub-box s
inline bool accepted(const sub_box &s, int pid, double r)
{
  double d2 = 2. * r * (1. + 1e-9);
  double p[3] = {x_[pid], y_[pid], z_[pid]};
  for (int a = 0; a < 3; a++)
  {
    if (!s.global_face[2 * a] && p[a] - s.b[2 * a] < d2) return false;
    if (!s.global_face[2 * a + 1] && s.b[2 * a + 1] - p[a] < d2) return false;
  }
  return true;
}

// Cells of the points of subdomain l, in a container built from the points of sub-box s.
// Exact cells are finalised, the others repaired; the cells removed by voro++ or not repaired
// are returned in w.removed.
bool compute_subdomain(const sub_box &s, int l, int thread_id, work_arrays &w, int &n_in)
{
  w.removed.clear();
  w.pts.clear();
  collect_box(s.b, w.pts);
  std::sort(w.pts.begin(), w.pts.end(), [](int a, int b) { return rank_[a] < rank_[b]; });

  // container box: faces inside the domain moved out slightly, so that points on them are inside
  double cb[6];
  for (int f = 0; f < 6; f++)
  {
    cb[f] = s.b[f];
    if (!s.global_face[f])
    {
      double eps = 1e-9 * (limits_[(f / 2) * 2 + 1] - limits_[(f / 2) * 2]);
      cb[f] += (f % 2 == 0) ? -eps : eps;
    }
  }
  int nx, ny, nz;
  grid_size(int(w.pts.size()), cb, nx, ny, nz);
  container sub(cb[0], cb[1], cb[2], cb[3], cb[4], cb[5], nx, ny, nz, false, false, false, 8);
  for (int id : w.pts)
    sub.put(id, x_[id], y_[id], z_[id]);
  voro_compute<container> vc(sub, nx, ny, nz);
  voronoicell_neighbor c(max_len_sq_);
  int i, j, k;
  for (int ijk = 0; ijk < sub.nxyz; ijk++)
    for (int q = 0; q < sub.co[ijk]; q++)
    {
      int pid = sub.id[ijk][q];
      if (owner_[pid] != l)
        continue;
      block_coordinates(ijk, nx, ny, i, j, k);
      if (!vc.compute_cell(c, ijk, q, i, j, k))
      {
        w.removed.push_back(pid);
        continue;
      }
      if (accepted(s, pid, sqrt(c.max_radius_squared())))
        n_exact++;
      else if (repair_cell(c, pid, w))
        n_repaired++;
      else
      {
        w.removed.push_back(pid);
        continue;
      }
      n_in++;
      if (!finalise_cell(c, pid, thread_id, w.vi))
        return false;
    }
  return true;
}

} // namespace

extern "C"
{
  void voro_init_C(int n, double limits[6], double x[], double y[], double z[], double h[], double threshold,
                   int n_vectors, double cutting_vectors[][3], double cutting_distance_o_h,
                   int n_stars, int stellar_id[], double stellar_radius[], int n_threads,
                   double volume[], bool was_cell_cut[], bool stellar_neighb[], int &ierr)
  {
    ierr = 0;
    free_all();

    n_cells_ = n;
    n_threads_ = n_threads;
    x_ = x; y_ = y; z_ = z; h_ = h;
    threshold_ = threshold;
    cutting_distance_o_h_ = cutting_distance_o_h;
    cutting_vectors_.assign(&cutting_vectors[0][0], &cutting_vectors[0][0] + 3 * n_vectors);
    stellar_id_.assign(stellar_id, stellar_id + n_stars);
    stellar_radius_.assign(stellar_radius, stellar_radius + n_stars);
    volume_ = volume;
    was_cell_cut_ = was_cell_cut;
    stellar_neighb_ = stellar_neighb;
    for (int f = 0; f < 6; f++)
      limits_[f] = limits[f];

    // Global container (cells of the stars, cells removed by voro++)
    double ax = limits[0], bx = limits[1], ay = limits[2], by = limits[3], az = limits[4], bz = limits[5];
    double dx = bx - ax, dy = by - ay, dz = bz - az;
    double ilscale = pow(n / (points_per_block * dx * dy * dz), 1 / 3.0);
    nx_ = int(dx * ilscale + 1);
    ny_ = int(dy * ilscale + 1);
    nz_ = int(dz * ilscale + 1);

    con = new container(ax, bx, ay, by, az, bz, nx_, ny_, nz_, false, false, false, 16);
    max_len_sq_ = con->max_len_sq;
    // Points are put in the containers in a shuffled order (cells keep the index of the input
    // points). voro++ tests the points of a block in storage order: when neighbouring points are
    // stored one after the other (file order of SPH dumps), each of them cuts a cell that is still
    // large, which costs much more in dense blocks (stitched phantom dumps, 1e7 points: x2.1 in CPU
    // time). The shuffle uses mt19937 (sequence fixed by the C++ standard) with its own index
    // mapping, not std::shuffle or std::uniform_int_distribution (implementation defined), so the
    // tesselation is the same with every compiler.
    {
      std::vector<int> order(n);
      for (int i = 0; i < n; i++) order[i] = i;
      std::mt19937 gen(42);
      for (int i = n - 1; i > 0; i--)
      {
        int j = int((uint64_t(gen()) * uint64_t(i + 1)) >> 32);
        std::swap(order[i], order[j]);
      }
      rank_.assign(n, 0);
      for (int k = 0; k < n; k++)
      {
        int i = order[k];
        rank_[i] = k;
        con->put(i, x[i], y[i], z[i]);
      }
    }

    vcs.resize(n_threads);
    for (int t = 0; t < n_threads; t++)
      vcs[t] = new voro_compute<container>(*con, nx_, ny_, nz_); // non-periodic: one mask cell per block

    for (int i = 0; i < n; i++)
    {
      volume[i] = 0.;
      was_cell_cut[i] = false;
      stellar_neighb[i] = false;
    }
    nb_buf.assign(n_threads, std::vector<int>());
    for (int t = 0; t < n_threads; t++)
      nb_buf[t].reserve((size_t)(16.0 * n / n_threads));
    cell_thread.assign(n, -1);
    cell_count.assign(n, 0);
    cell_offset.assign(n, 0);

    // Points in the global container (the points outside the limits are not) and their position
    glob_ijk.assign(n, -1);
    glob_q.assign(n, -1);
    perm.clear();
    perm.reserve(n);
    for (int ijk = 0; ijk < con->nxyz; ijk++)
      for (int q = 0; q < con->co[ijk]; q++)
      {
        int pid = con->id[ijk][q];
        glob_ijk[pid] = ijk;
        glob_q[pid] = q;
        perm.push_back(pid);
      }

    // Neighbours of the stars, before the parallel loop (a few cells only)
    has_a_star.assign(n, -1);
    if (n_stars > 0)
    {
      voronoicell_neighbor c(max_len_sq_);
      std::vector<int> vi;
      int i, j, k;
      for (int ijk = 0; ijk < con->nxyz; ijk++)
        for (int q = 0; q < con->co[ijk]; q++)
        {
          int pid = con->id[ijk][q];
          if (index_star(pid) < 0)
            continue;
          block_coordinates(ijk, nx_, ny_, i, j, k);
          if (!vcs[0]->compute_cell(c, ijk, q, i, j, k))
          {
            std::cout << "Voro++ error: stellar cell " << pid << " has been removed" << std::endl;
            ierr = 1;
            return;
          }
          c.neighbors(vi);
          for (size_t f = 0; f < vi.size(); f++)
            if (vi[f] >= 0)
              has_a_star[vi[f]] = pid;
        }
    }

    build_kd_tree();

    next_subdomain = 0;
    cells_done = 0;
    error_flag = 0;
    n_exact = 0;
    n_repaired = 0;
    n_global = 0;
  }

  void voro_compute_C(int thread_id, int &n_in, int &ierr)
  {
    ierr = 0;
    n_in = 0;
    if (thread_id < 0 || thread_id >= n_threads_ || con == nullptr)
    {
      ierr = 1;
      return;
    }

    voro_compute<container> &vc = *vcs[thread_id];
    voronoicell_neighbor c(max_len_sq_);
    work_arrays w;
    const int n_sub = int(subdomains.size());
    float next_progress = 0.01f;
    int i, j, k;
    const double V_global = (limits_[1] - limits_[0]) * (limits_[3] - limits_[2]) * (limits_[5] - limits_[4]);

    while (error_flag == 0)
    {
      int l = next_subdomain.fetch_add(1);
      if (l >= n_sub)
        break;
      const kd_node &nd = nodes[subdomains[l]];
      const int n_l = nd.hi - nd.lo;

      // Sub-box: bounding box of the subdomain + halo of a few mean spacings, reduced if it
      // reaches into a much denser region (more cells near the boundary are then repaired)
      double ext[3] = {nd.bb[1] - nd.bb[0], nd.bb[3] - nd.bb[2], nd.bb[5] - nd.bb[4]};
      double s_mean = std::cbrt(ext[0] * ext[1] * ext[2] / n_l);
      if (!(s_mean > 0.)) // flat or single-point subdomain
        s_mean = std::max(std::max(ext[0], ext[1]), ext[2]) / std::cbrt(double(n_l));
      if (!(s_mean > 0.))
        s_mean = std::cbrt(V_global / n_kd);
      double hw = halo_spacing * s_mean;
      sub_box s;
      for (int it = 0; it < 8; it++, hw *= 0.5)
      {
        for (int a = 0; a < 3; a++)
        {
          s.b[2 * a] = nd.bb[2 * a] - hw;
          s.b[2 * a + 1] = nd.bb[2 * a + 1] + hw;
        }
        clip_box(s);
        long long max_pts = 16 * (long long)n_l;
        if (count_box(s.b, max_pts) <= max_pts)
          break;
      }

      if (!compute_subdomain(s, l, thread_id, w, n_in))
      {
        error_flag = 1;
        break;
      }

      // Cells removed by voro++ in the sub-container, or not repaired: global container
      for (int pid : w.removed)
      {
        int ijk = glob_ijk[pid];
        block_coordinates(ijk, nx_, ny_, i, j, k);
        if (!vc.compute_cell(c, ijk, glob_q[pid], i, j, k))
          continue; // removed cell: volume 0, no neighbour
        n_in++;
        n_global++;
        if (!finalise_cell(c, pid, thread_id, w.vi))
        {
          error_flag = 1;
          break;
        }
      }

      int done = (cells_done += n_l);
      if (thread_id == 0 && float(done) / n_kd >= next_progress)
      {
        progress_bar(float(done) / n_kd);
        next_progress = float(done) / n_kd + 0.01f;
      }
    }
    if (error_flag != 0)
      ierr = 1;
  }

  // First and last neighbour of each cell (C indices into the neighbour list), total number of
  // neighbours. Removed cells get last = first - 1 (no neighbour).
  void voro_neighbours_C(int n, int first_neighbours[], int last_neighbours[], int &n_neighbours_tot, int &ierr)
  {
    ierr = 0;
    if (con == nullptr || n != n_cells_)
    {
      ierr = 1;
      return;
    }
    progress_bar(1.0);
    {
      double tot_cells = double(n_exact + n_repaired + n_global);
      if (tot_cells > 0)
        std::cout << " Voronoi subdomains: " << subdomains.size() << ", cells exact in their subdomain "
                  << std::setprecision(4) << 100. * n_exact / tot_cells << " %, repaired "
                  << 100. * n_repaired / tot_cells << " %, global container " << 100. * n_global / tot_cells
                  << " %" << std::endl;
    }
    first_nb.assign(n_cells_, 0);
    long long tot = 0;
    for (int pid = 0; pid < n_cells_; pid++)
    {
      first_nb[pid] = tot;
      tot += cell_count[pid];
    }
    if (tot > 2147483647LL)
    {
      std::cout << "Voro++ error: more than 2^31 neighbours in total" << std::endl;
      ierr = 1;
      return;
    }
    for (int pid = 0; pid < n_cells_; pid++)
    {
      first_neighbours[pid] = int(first_nb[pid]);
      last_neighbours[pid] = int(first_nb[pid] + cell_count[pid] - 1);
    }
    n_neighbours_tot = int(tot);
  }

  // Copies the neighbour list in cell order and frees the tesselation.
  void voro_get_neighbours_C(int n_neighbours_tot, int neighbours_list[])
  {
    (void)n_neighbours_tot; // size of neighbours_list, from voro_neighbours_C
    for (int pid = 0; pid < n_cells_; pid++)
    {
      int t = cell_thread[pid];
      if (t < 0)
        continue;
      const int *src = nb_buf[t].data() + cell_offset[pid];
      int *dst = neighbours_list + first_nb[pid];
      for (int f = 0; f < cell_count[pid]; f++)
        dst[f] = src[f];
    }
    free_all();
  }
}
