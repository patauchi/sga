#ifndef SGA_NEIGHBORS_H
#define SGA_NEIGHBORS_H

#include <RcppArmadillo.h>
#include <vector>
#include <cstddef>

namespace sga {

// Lightweight 2D k-d tree over point coordinates. Supports:
//   - radius queries  (for compact-support kernels: only w>0 neighbours)
//   - k-nearest       (for adaptive bandwidths: the k closest points)
// Avoids materialising the dense n x n distance matrix, so memory is O(n).
class KDTree2D {
public:
  // coords: n x 2 matrix of (x, y).
  explicit KDTree2D(const arma::mat& coords);

  // Indices of all points within Euclidean distance `radius` of (qx, qy),
  // INCLUDING the query point itself if it is in the set.
  std::vector<arma::uword> radius(double qx, double qy, double radius) const;

  // Indices of the k nearest points to (qx, qy) (k clamped to n).
  std::vector<arma::uword> knn(double qx, double qy, std::size_t k) const;

  std::size_t size() const { return n_; }

private:
  struct Node { arma::uword idx; int axis; int left; int right; };
  arma::mat pts_;                 // n x 2, copy of coords
  std::vector<Node> nodes_;       // node pool
  int root_;
  std::size_t n_;

  int build(std::vector<arma::uword>& ids, std::size_t lo, std::size_t hi, int depth);
  void radius_rec(int node, double qx, double qy, double r2,
                  std::vector<arma::uword>& out) const;
};

} // namespace sga

#endif
