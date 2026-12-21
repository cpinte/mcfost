#include <voro++/voro++.hh>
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

  One container holds all the points, built once. Each thread computes cells with its own
  voro_compute object (the search mask and queue are the only state written by compute_cell;
  the container is only read), the same scheme as the multithreaded voro++ 1.0. Threads take
  chunks of cells (in block order, for memory locality) from a shared atomic counter: the load
  balances itself, also where the resolution changes steeply (stitched simulations) or where
  most points fall in a few blocks (the grid of blocks is uniform), and the cells keep the
  order of the input points.

  The threads are OpenMP threads created on the Fortran side (Voronoi.f90), so this file needs
  no OpenMP. Call sequence:
    voro_init_C        serial: container, stellar neighbours, per-thread buffers
    voro_compute_C     once per thread, inside an OpenMP parallel region
    voro_neighbours_C  serial: neighbour counts -> first/last indices, total
    voro_get_neighbours_C  copies the neighbour list (Fortran indices) and frees everything
*/

namespace {

const int cells_per_chunk = 64;

container *con = nullptr;
std::vector<voro_compute<container> *> vcs;
int n_cells_ = 0, nx_ = 0, ny_ = 0, nz_ = 0, n_threads_ = 0;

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

// cells in block order: block and position in the block
std::vector<int> flat_ijk, flat_q;

std::atomic<int> next_cell(0), cells_done(0), error_flag(0);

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

inline void block_coordinates(int ijk, int &i, int &j, int &k)
{
  k = ijk / (nx_ * ny_);
  j = (ijk - k * nx_ * ny_) / nx_;
  i = ijk - k * nx_ * ny_ - j * nx_;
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
  std::vector<int>().swap(flat_ijk);
  std::vector<int>().swap(flat_q);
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

    // Grid of blocks, as in voro++ pre_container
    double ax = limits[0], bx = limits[1], ay = limits[2], by = limits[3], az = limits[4], bz = limits[5];
    double dx = bx - ax, dy = by - ay, dz = bz - az;
    double optimal_particles = 5.6;
    double ilscale = pow(n / (optimal_particles * dx * dy * dz), 1 / 3.0);
    nx_ = int(dx * ilscale + 1);
    ny_ = int(dy * ilscale + 1);
    nz_ = int(dz * ilscale + 1);

    con = new container(ax, bx, ay, by, az, bz, nx_, ny_, nz_, false, false, false, 16);
    // Points are put in the container in a shuffled order (cells keep the index of the input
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
      for (int k = 0; k < n; k++)
      {
        int i = order[k];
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

    // Neighbours of the stars, before the parallel loop (a few cells only)
    has_a_star.assign(n, -1);
    if (n_stars > 0)
    {
      voronoicell_neighbor c(*con);
      std::vector<int> vi;
      int i, j, k;
      for (int ijk = 0; ijk < con->nxyz; ijk++)
        for (int q = 0; q < con->co[ijk]; q++)
        {
          int pid = con->id[ijk][q];
          if (index_star(pid) < 0)
            continue;
          block_coordinates(ijk, i, j, k);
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

    flat_ijk.clear();
    flat_q.clear();
    flat_ijk.reserve(n);
    flat_q.reserve(n);
    for (int ijk = 0; ijk < con->nxyz; ijk++)
      for (int q = 0; q < con->co[ijk]; q++)
      {
        flat_ijk.push_back(ijk);
        flat_q.push_back(q);
      }

    next_cell = 0;
    cells_done = 0;
    error_flag = 0;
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
    std::vector<int> &buf = nb_buf[thread_id];
    voronoicell_neighbor c(*con);
    std::vector<int> vi;
    const int n_flat = int(flat_ijk.size());
    const int n_vectors = int(cutting_vectors_.size() / 3);
    float next_progress = 0.01f;
    int i, j, k;

    while (error_flag == 0)
    {
      int f0 = next_cell.fetch_add(cells_per_chunk);
      if (f0 >= n_flat)
        break;
      int f1 = std::min(f0 + cells_per_chunk, n_flat);

      for (int fl = f0; fl < f1; fl++)
      {
        int ijk = flat_ijk[fl], q = flat_q[fl];
        block_coordinates(ijk, i, j, k);
        {
          int pid = con->id[ijk][q];
          if (!vc.compute_cell(c, ijk, q, i, j, k))
            continue; // removed cell: volume 0, no neighbour
          n_in++;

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
                error_flag = 1;
                ierr = 1;
                return;
              }
              double f = 1. / d_to_star;
              c.plane(sx * f, sy * f, sz * f, cutting_distance);
              volume_[pid] = c.volume();
            }
          }
        }
      } // fl

      int done = (cells_done += f1 - f0);
      if (thread_id == 0 && float(done) / n_flat >= next_progress)
      {
        progress_bar(float(done) / n_flat);
        next_progress = float(done) / n_flat + 0.01f;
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
