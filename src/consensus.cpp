#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <unordered_map>
#include <vector>

namespace {
struct Partition {
    int index;                    // First eligible draw, one-based in the original chain.
    int frequency;
    std::vector<int> labels;      // Labels numbered in order of first appearance.
};

// Collapse repeated partitions, including arbitrary permutations of their labels.
// Comparing the entire canonical allocation makes hash collisions harmless.
std::vector<Partition> distinct_draws(const Rcpp::List& draws,
                                      const Rcpp::IntegerVector& eligible, int groups) {
    std::unordered_multimap<std::size_t,int> seen;
    std::vector<Partition> parts;
    std::vector<int> mapping(groups), labels;
    SEXP previous = R_NilValue;
    int match = 0;
    const int nodes = Rf_length(draws[eligible[0]-1]);
    for (int index : eligible) {
        Rcpp::checkUserInterrupt();
        if (index<1 || index>draws.size()) Rcpp::stop("Invalid retained draw index");
        SEXP draw = draws[index-1];
        if (draw != previous) {
            Rcpp::IntegerVector z(draw);
            if (z.size()!=nodes || nodes==0) Rcpp::stop("Invalid allocation size");
            labels.resize(z.size());
            std::fill(mapping.begin(),mapping.end(),-1);
            int next = 0;
            std::size_t hash = 0;
            for (R_xlen_t i=0; i<z.size(); ++i) {
                if (static_cast<unsigned>(z[i])>=static_cast<unsigned>(groups))
                    Rcpp::stop("Invalid cluster label");
                int& label = mapping[z[i]];
                if (label<0) label = next++;
                labels[i] = label;
                hash = (hash ^ static_cast<std::size_t>(label+1))*16777619u;
            }
            auto range = seen.equal_range(hash);
            auto it = range.first;
            while (it!=range.second && parts[it->second].labels!=labels) ++it;
            if (it==range.second) {
                match = parts.size();
                parts.push_back({index,0,labels});
                seen.emplace(hash,match);
            } else match = it->second;
            previous = draw;
        }
        ++parts[match].frequency;
    }
    return parts;
}

// Nodes always assigned together contribute identical terms to both losses.
// Refine their classes one draw at a time, then retain one weighted node per class.
std::vector<int> compress_nodes(std::vector<Partition>& parts) {
    const int n = parts.front().labels.size();
    std::vector<int> type(n,0), representative, weight;
    for (const Partition& p : parts) {
        Rcpp::checkUserInterrupt();
        std::unordered_map<std::uint64_t,int> classes;
        representative.clear();
        weight.clear();
        for (int i=0; i<n; ++i) {
            const auto key = (static_cast<std::uint64_t>(type[i])<<32) |
                             static_cast<unsigned>(p.labels[i]);
            auto inserted = classes.emplace(key,static_cast<int>(classes.size()));
            if (inserted.second) {
                representative.push_back(i);
                weight.push_back(0);
            }
            type[i] = inserted.first->second;
            ++weight[type[i]];
        }
        if (static_cast<int>(classes.size())==n) return weight;
    }
    for (Partition& p : parts) {
        std::vector<int> reduced;
        reduced.reserve(representative.size());
        for (int i : representative) reduced.push_back(p.labels[i]);
        reduced.swap(p.labels);
    }
    return weight;
}

// For node i in candidate cluster C, inside = sum_{j in C} P(i ~ j)
// times the number of eligible draws. Candidate-independent terms and positive
// factors cancel from Binder's loss and the Jensen VI objective, respectively.
double node_loss(bool vi, int size, double inside, int draws) {
    if (vi) return std::log(static_cast<double>(size)) - 2*std::log(inside/draws);
    return static_cast<double>(draws)*size - 2*inside;
}

// When node types are fewer than distinct draws, stream one similarity row at a time.
std::vector<double> similarity_scores(const std::vector<Partition>& parts,
                                      const std::vector<int>& weight, int draws, bool vi) {
    const int m = weight.size();
    std::vector<double> row(m), score(parts.size());
    for (int i=0; i<m; ++i) {
        Rcpp::checkUserInterrupt();
        std::fill(row.begin(),row.end(),0);
        for (const Partition& p : parts)
            for (int j=0; j<m; ++j)
                if (p.labels[j]==p.labels[i]) row[j] += p.frequency;
        for (std::size_t c=0; c<parts.size(); ++c) {
            const auto& z = parts[c].labels;
            int size = 0;
            double inside = 0;
            for (int j=0; j<m; ++j) if (z[j]==z[i]) {
                size += weight[j];
                inside += row[j]*weight[j];
            }
            score[c] += weight[i]*node_loss(vi,size,inside,draws);
        }
    }
    return score;
}

// When draws are fewer, obtain the same within-cluster sums from intersections:
// each reference draw contributes the size of C intersected with i's reference cluster.
std::vector<double> intersection_scores(const std::vector<Partition>& parts,
                                        const std::vector<int>& weight, int draws, bool vi) {
    const int m = weight.size();
    std::vector<double> score(parts.size()), inside(m);
    std::vector<int> counts(m);
    for (std::size_t c=0; c<parts.size(); ++c) {
        Rcpp::checkUserInterrupt();
        const auto& z = parts[c].labels;
        std::vector<std::vector<int>> clusters(*std::max_element(z.begin(),z.end())+1);
        for (int i=0; i<m; ++i) clusters[z[i]].push_back(i);
        std::fill(inside.begin(),inside.end(),0);
        for (const auto& cluster : clusters) {
            int size = 0;
            for (int i : cluster) size += weight[i];
            for (const Partition& p : parts) {
                for (int i : cluster) counts[p.labels[i]] += weight[i];
                for (int i : cluster) inside[i] += static_cast<double>(p.frequency)*counts[p.labels[i]];
                for (int i : cluster) counts[p.labels[i]] = 0;
            }
            for (int i : cluster) score[c] += weight[i]*node_loss(vi,size,inside[i],draws);
        }
    }
    return score;
}
} // namespace

//' Select a sampled partition by the VI lower bound or equal-cost Binder loss
//'
//' @param draws List of retained allocation rows.
//' @param eligible One-based indices of maximum-occupancy draws in chronological order.
//' @param groups Number of available labels.
//' @param vi Use the Jensen VI objective if true, or Binder loss otherwise.
//' @return Original one-based draw index of the minimum-loss candidate.
//' @noRd
// [[Rcpp::export(rng = false)]]
int consensus_draw_cpp(Rcpp::List draws, Rcpp::IntegerVector eligible, int groups, bool vi) {
    if (groups<1 || eligible.size()==0 || eligible[0]<1 || eligible[0]>draws.size())
        Rcpp::stop("Expected an eligible allocation");
    auto parts = distinct_draws(draws,eligible,groups);
    if (parts.size()==1) return parts.front().index;
    const auto weight = compress_nodes(parts);
    const int draws_used = eligible.size();
    auto scores = weight.size()<=parts.size() ? similarity_scores(parts,weight,draws_used,vi)
                                              : intersection_scores(parts,weight,draws_used,vi);
    // Keep the earliest draw when roundoff separates mathematically tied VI scores.
    const double best = *std::min_element(scores.begin(),scores.end());
    const double tolerance = vi ? 64*std::numeric_limits<double>::epsilon()*
        std::max(static_cast<double>(std::accumulate(weight.begin(),weight.end(),0)),std::abs(best)) : 0;
    for (std::size_t c=0; c<scores.size(); ++c)
        if (scores[c]<=best+tolerance) return parts[c].index;
    Rcpp::stop("Unable to select a consensus partition");
}
