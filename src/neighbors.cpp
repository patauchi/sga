// [[Rcpp::depends(RcppArmadillo)]]
#include "neighbors.h"
#include <algorithm>
#include <queue>
#include <cmath>
#include <functional>
#include <limits>
#include <utility>

using namespace arma;

namespace sga {

KDTree2D::KDTree2D(const mat& coords)
  : pts_(coords), root_(-1), n_(coords.n_rows) {
  std::vector<uword> ids(n_);
  for (uword i = 0; i < n_; ++i) ids[i] = i;
  nodes_.reserve(n_);
  if (n_ > 0) root_ = build(ids, 0, n_, 0);
}

int KDTree2D::build(std::vector<uword>& ids, std::size_t lo, std::size_t hi,
                    int depth) {
  if (lo >= hi) return -1;
  int axis = depth & 1;
  std::size_t mid = lo + (hi - lo) / 2;
  std::nth_element(ids.begin() + lo, ids.begin() + mid, ids.begin() + hi,
                   [&](uword a, uword b) { return pts_(a, axis) < pts_(b, axis); });
  Node node;
  node.idx = ids[mid];
  node.axis = axis;
  node.left = build(ids, lo, mid, depth + 1);
  node.right = build(ids, mid + 1, hi, depth + 1);
  int id = static_cast<int>(nodes_.size());
  nodes_.push_back(node);
  return id;
}

void KDTree2D::radius_rec(int node, double qx, double qy, double r2,
                          std::vector<uword>& out) const {
  if (node < 0) return;
  const Node& nd = nodes_[node];
  double px = pts_(nd.idx, 0), py = pts_(nd.idx, 1);
  double dx = qx - px, dy = qy - py;
  if (dx * dx + dy * dy <= r2) out.push_back(nd.idx);
  double diff = (nd.axis == 0) ? (qx - px) : (qy - py);
  int near = (diff <= 0) ? nd.left : nd.right;
  int far  = (diff <= 0) ? nd.right : nd.left;
  radius_rec(near, qx, qy, r2, out);
  if (diff * diff <= r2) radius_rec(far, qx, qy, r2, out);
}

std::vector<uword> KDTree2D::radius(double qx, double qy, double radius) const {
  std::vector<uword> out;
  radius_rec(root_, qx, qy, radius * radius, out);
  return out;
}

std::vector<uword> KDTree2D::knn(double qx, double qy, std::size_t k) const {
  k = std::min(k, n_);
  // max-heap of (dist2, idx); keep k smallest.
  typedef std::pair<double, uword> DI;
  std::priority_queue<DI> heap;
  // simple traversal with pruning via a recursive lambda over the node pool
  std::vector<int> stack;
  stack.push_back(root_);
  // We do a best-bin-first-ish DFS with pruning using current worst distance.
  std::function<void(int)> rec = [&](int node) {
    if (node < 0) return;
    const Node& nd = nodes_[node];
    double px = pts_(nd.idx, 0), py = pts_(nd.idx, 1);
    double dx = qx - px, dy = qy - py;
    double d2 = dx * dx + dy * dy;
    if (heap.size() < k) heap.push(DI(d2, nd.idx));
    else if (d2 < heap.top().first) { heap.pop(); heap.push(DI(d2, nd.idx)); }
    double diff = (nd.axis == 0) ? (qx - px) : (qy - py);
    int near = (diff <= 0) ? nd.left : nd.right;
    int far  = (diff <= 0) ? nd.right : nd.left;
    rec(near);
    double worst = heap.size() < k ? std::numeric_limits<double>::infinity()
                                   : heap.top().first;
    if (diff * diff <= worst) rec(far);
  };
  rec(root_);
  std::vector<uword> out;
  out.reserve(heap.size());
  while (!heap.empty()) { out.push_back(heap.top().second); heap.pop(); }
  std::reverse(out.begin(), out.end());
  return out;
}

} // namespace sga
