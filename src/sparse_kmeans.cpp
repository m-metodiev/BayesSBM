#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace {
// Each CSC column is one node. Only the G center sums are dense.
struct Profiles {
    Rcpp::IntegerVector rows, offsets;
    Rcpp::NumericVector values;
    std::vector<double> norm2;
    int features, nodes;

    // Each sparse column is one node's feature vector. Cache its squared norm once.
    explicit Profiles(Rcpp::S4 x) : rows(x.slot("i")), offsets(x.slot("p")), values(x.slot("x")) {
        Rcpp::IntegerVector dim = x.slot("Dim");
        features = dim[0];
        nodes = dim[1];
        norm2.resize(nodes);
        for (int i = 0; i < nodes; ++i)
            for (int j = offsets[i]; j < offsets[i+1]; ++j)
                norm2[i] += values[j]*values[j];
    }
};

struct Centers {
    const Profiles& x;
    Rcpp::NumericMatrix sums;
    std::vector<double> count, squared_sum, inv_count, norm2;

    // Keep cluster sums and counts so a mini-batch update need only touch observed features.
    Centers(const Profiles& x, int G) : x(x), sums(x.features,G), count(G),
        squared_sum(G), inv_count(G), norm2(G) {}

    // Incorporate a sampled node and update the squared norm of its new centroid.
    void add(int node, int group) {
        double* sum = sums.begin() + size_t(group)*x.features;
        for (int j = x.offsets[node]; j < x.offsets[node+1]; ++j) {
            double& coordinate = sum[x.rows[j]];
            const double value = x.values[j];
            squared_sum[group] += value*(2*coordinate + value);
            coordinate += value;
        }
        ++count[group];
        inv_count[group] = 1/count[group];
        norm2[group] = squared_sum[group]*inv_count[group]*inv_count[group];
    }

    // Evaluate squared Euclidean distance using a dot product over the node's stored entries.
    double distance(int node, int group) const {
        const double* sum = sums.begin() + size_t(group)*x.features;
        double dot = 0;
        for (int j = x.offsets[node]; j < x.offsets[node+1]; ++j)
            dot += x.values[j]*sum[x.rows[j]];
        return std::max(0.0, x.norm2[node] + norm2[group] - 2*dot*inv_count[group]);
    }

    // Return the nearest centroid and its squared distance, resolving ties in cluster order.
    int nearest(int node, double& loss) const {
        int best = 0;
        loss = distance(node,0);
        for (int g = 1; g < sums.ncol(); ++g) {
            double d = distance(node,g);
            if (d < loss) { best = g; loss = d; }
        }
        return best;
    }

    // Choose successive seeds using squared distance to the nearest existing seed.
    void seed() {
        int node = static_cast<int>(R::runif(0,1)*x.nodes);
        std::vector<double> weights(x.nodes,std::numeric_limits<double>::infinity());
        for (int g = 0; g < sums.ncol(); ++g) {
            add(node,g);
            if (g+1 == sums.ncol()) break;
            Rcpp::checkUserInterrupt();
            double total = 0;
            for (int i = 0; i < x.nodes; ++i) {
                weights[i] = std::min(weights[i],distance(i,g));
                total += weights[i];
            }
            if (total == 0) Rcpp::stop("Fewer distinct profiles than requested centers");
            const double target = R::runif(0,1)*total;
            double cumulative = 0;
            for (int i = 0; i < x.nodes; ++i) {
                if (weights[i] == 0) continue;
                node = i;
                cumulative += weights[i];
                if (cumulative > target) break;
            }
        }
    }
};
}

//' Fit mini-batch K-means to sparse node profiles
//'
//' Internal initialization kernel. The input is a validated dgCMatrix with
//' one column per node and outgoing (optionally also incoming) features.
//'
//' @param profiles Sparse dgCMatrix with feature rows and one column per node.
//' @param G Number of fitted clusters.
//' @param starts Number of independent K-means starts.
//' @param batch_size Maximum number of nodes assigned before a center update.
//' @param max_batches Upper limit on mini-batch updates per start.
//' @return Zero-based nearest-center labels from the lowest observed full-data squared error.
//' @noRd
// [[Rcpp::export]]
Rcpp::IntegerVector sparse_minibatch_cpp(Rcpp::S4 profiles, int G, int starts,
                                         int batch_size, int max_batches) {
    Profiles x(profiles);
    if (G < 1 || G > x.nodes || starts < 1 || batch_size < 1 || max_batches < 1)
        Rcpp::stop("Invalid mini-batch K-means dimensions or iteration counts");
    batch_size = std::min(batch_size,x.nodes);
    double best = std::numeric_limits<double>::infinity();
    std::vector<int> order(x.nodes), assigned(batch_size), labels(x.nodes), best_labels;
    for (int start = 0; start < starts; ++start) {
        Centers centers(x,G);
        centers.seed();
        int batches = 0;
        std::vector<int> previous;
        while (batches < max_batches) {
            std::iota(order.begin(),order.end(),0);
            for (int i = x.nodes-1; i > 0; --i) {
                int j = static_cast<int>(R::runif(0,1)*(i+1.0));
                std::swap(order[i],order[j]);
            }
            for (int first = 0; first < x.nodes && batches < max_batches; ++batches) {
                Rcpp::checkUserInterrupt();
                const int size = std::min(batch_size,x.nodes-first);
                // Assign the whole batch against the same set of centers.
                double loss;
                for (int j = 0; j < size; ++j)
                    assigned[j] = centers.nearest(order[first+j],loss);
                for (int j = 0; j < size; ++j)
                    centers.add(order[first+j],assigned[j]);
                first += size;
            }
            double objective = 0;
            for (int i = 0; i < x.nodes; ++i) {
                double loss;
                labels[i] = centers.nearest(i,loss);
                objective += loss;
            }
            if (objective < best) {
                best = objective;
                best_labels = labels;
            }
            if (best == 0) return Rcpp::wrap(best_labels);
            if (labels == previous) break;
            previous = labels;
        }
    }
    return Rcpp::wrap(best_labels);
}
