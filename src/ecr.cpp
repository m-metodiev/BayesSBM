#include <Rcpp.h>
#include <algorithm>
#include <cstring>
#include <Rversion.h>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

namespace {
// The input list keeps every key alive. A collision replaces an entry and
// can only cause more work, since a hit requires the very same R object.
struct AlignedDraw {
    SEXP draw = nullptr;
    R_xlen_t index = 0;
};
struct DrawVisits {
    SEXP draw = nullptr;
    R_xlen_t visits = 0;
};

// Bound the pointer table at 256 KiB on a 64-bit build. Prime sizes
// distribute aligned R objects across slots without discarding address bits.
size_t recent_capacity(R_xlen_t draws) {
    return draws>=16384 ? 16381 : draws>=2048 ? 4093 : 257;
}

// Hash the R object address to look up repeated draw objects without comparing every label.
size_t draw_slot(SEXP draw, size_t capacity) {
    const auto address = reinterpret_cast<std::uintptr_t>(draw);
    if (capacity==257) return address%257;
    if (capacity==4093) return address%4093;
    return address%16381;
}

// Only plain one-row matrices can be reconstructed without losing user attributes.
bool plain_row(const Rcpp::IntegerVector& draw) {
    if (Rf_isObject(draw) || Rf_isS4(draw) || !Rf_isMatrix(draw) || Rf_nrows(draw)!=1) return false;
#if R_VERSION >= R_Version(4,6,0)
    return R_getAttribCount(draw)==1;
#else
    return draw.attributeNames().size()==1;
#endif
}

// The identity uniquely maximizes the two ECR criteria when a strict
// majority of each occupied pivot cluster retains its label. Other pivot
// columns are empty and the identity fixes every label. Fewer than half the
// smallest occupied pivot cluster in total mismatches suffices for this test.
bool stays_aligned(const int* labels, const int* target, R_xlen_t n, int groups,
                   R_xlen_t smallest) {
    if (n<64 || std::memcmp(labels,target,8*sizeof(int))!=0 ||
        labels[n/2]!=target[n/2] || labels[n-1]!=target[n-1]) return false;
    R_xlen_t mismatches=0;
    bool invalid=false;
    for (R_xlen_t i=0; i<n; ++i) {
        mismatches += labels[i]!=target[i];
        invalid |= static_cast<unsigned>(labels[i])>=static_cast<unsigned>(groups);
    }
    if (invalid) Rcpp::stop("invalid draw label");
    return mismatches < smallest-mismatches;
}

// Two exchangeable labels have just two permutations. A tie favors the
// identity, which fixes both labels under the secondary ECR criterion.
bool swap_binary(const int* draw, const int* pivot, R_xlen_t n) {
    R_xlen_t different = 0;
    unsigned labels = 0;
    for (R_xlen_t i=0; i<n; ++i) {
        different += draw[i]!=pivot[i];
        labels |= static_cast<unsigned>(draw[i]);
    }
    if (labels>1) Rcpp::stop("invalid draw label");
    return different>n-different;
}

// Allocate the matching workspace once for all draws.
struct MatchingWorkspace {
    std::vector<double> row_potential, col_potential, slack;
    std::vector<int> owner, predecessor;
    std::vector<unsigned char> used;
    // Reuse the assignment algorithm's work arrays for all draws of a given cluster count.
    explicit MatchingWorkspace(int groups)
        : row_potential(groups+1), col_potential(groups+1), slack(groups+1),
          owner(groups+1), predecessor(groups+1), used(groups+1) {}
};

// Try the row maxima first. A collision or tied maximum requires a full assignment.
bool align_unique_winners(const std::vector<int>& group, const Rcpp::IntegerMatrix& overlap,
                          std::vector<int>& mapping, std::vector<unsigned char>& used) {
    const int k = group.size();
    // Distinct, unique row winners form the unique optimal assignment.
    // Agreement counts take precedence; among equal counts a fixed label wins.
    std::fill_n(used.begin(),k,0);
    for (int i=0; i<k; ++i) {
        const int a = group[i];
        int best = overlap(a,a), winner = i;
        bool tied = false;
        for (int j=0; j<k; ++j) {
            const int count = overlap(group[j],a);
            if (count > best) {
                best = count;
                winner = j;
                tied = false;
            } else if (count == best && winner != i) {
                tied = true;
            }
        }
        if (tied || used[winner]) return false;
        used[winner] = 1;
        mapping[a] = group[winner];
    }
    return true;
}

// Minimum-cost perfect matching by shortest augmenting paths. One-based
// indices reserve column zero for the row being inserted.
void align_group(const std::vector<int>& group, const Rcpp::IntegerMatrix& overlap,
                 std::vector<int>& mapping, MatchingWorkspace& work) {
    int k = group.size();
    bool identity = true;
    for (int a : group) {
        for (int b : group) {
            if (overlap(b,a) > overlap(a,a)) {
                identity = false;
                break;
            }
        }
        if (!identity) break;
    }
    if (identity) return;

    auto& row_potential = work.row_potential;
    auto& col_potential = work.col_potential;
    auto& owner = work.owner;
    auto& predecessor = work.predecessor;
    auto& slack = work.slack;
    auto& used = work.used;
    if (align_unique_winners(group,overlap,mapping,used)) return;

    std::fill_n(row_potential.begin(),k+1,0.0);
    std::fill_n(col_potential.begin(),k+1,0.0);
    std::fill_n(owner.begin(),k+1,0);
    for (int row = 1; row <= k; ++row) {
        owner[0] = row;
        // The new row starts with no matched column. Initialize its slacks
        // directly, and finish immediately when its cheapest column is free.
        const int* first = overlap.begin()+size_t(group[row-1])*overlap.nrow();
        double minimum = std::numeric_limits<double>::infinity();
        int col = 0;
        for (int j=1; j<=k; ++j) {
            const double cost = -(k+1.0)*first[group[j-1]] - (row==j);
            const double reduced = cost - row_potential[row] - col_potential[j];
            slack[j] = reduced;
            predecessor[j] = 0;
            if (reduced < minimum) { minimum = reduced; col = j; }
        }
        row_potential[row] += minimum;
        col_potential[0] -= minimum;
        if (!owner[col]) {
            owner[col] = row;
            continue;
        }
        for (int j=1; j<=k; ++j) slack[j] -= minimum;
        std::fill_n(used.begin(),k+1,0);
        used[0] = 1;
        do {
            used[col] = true;
            int i = owner[col], next = 0;
            const int* counts = overlap.begin()+size_t(group[i-1])*overlap.nrow();
            double delta = std::numeric_limits<double>::infinity();
            for (int j = 1; j <= k; ++j) {
                if (used[j]) continue;
                // Maximize agreements first and fixed labels second.
                double cost = -(k+1.0)*counts[group[j-1]] - (i==j);
                double reduced = cost - row_potential[i] - col_potential[j];
                if (reduced < slack[j]) {
                    slack[j] = reduced;
                    predecessor[j] = col;
                }
                if (slack[j] < delta) {
                    delta = slack[j];
                    next = j;
                }
            }
            for (int j = 0; j <= k; ++j) {
                if (used[j]) {
                    row_potential[owner[j]] += delta;
                    col_potential[j] -= delta;
                } else slack[j] -= delta;
            }
            col = next;
        } while (owner[col]);
        while (col) {
            int previous = predecessor[col];
            owner[col] = owner[previous];
            col = previous;
        }
    }
    for (int j = 1; j <= k; ++j)
        mapping[group[owner[j]-1]] = group[j-1];
}
}

//' Index shared allocation objects for socket serialization
//'
//' R's socket serializer writes every integer matrix in the list. Index only
//' rows already shared by the sampler. A hash collision can cost bytes, but a
//' hit requires pointer identity and every input row stays alive in draws.
//'
//' @param draws List of retained zero-based allocations in sweep order.
//' @return One-based reconstruction index, or NULL when indexing would not save space.
//' @noRd
// [[Rcpp::export(rng = false)]]
SEXP shared_draw_index_cpp(const Rcpp::List& draws) {
    const R_xlen_t count = draws.size();
    if (count<2 || count>std::numeric_limits<int>::max()) return R_NilValue;
    const double nodes = Rf_xlength(VECTOR_ELT(draws,0));
    if (nodes*count<16384) return R_NilValue;

    const size_t capacity = recent_capacity(count);
    std::vector<AlignedDraw> recent(capacity);
    Rcpp::IntegerVector index;
    int kept = 0;
    for (R_xlen_t i=0; i<count; ++i) {
        if (i%65536==0) Rcpp::checkUserInterrupt();
        SEXP row = VECTOR_ELT(draws,i);
        AlignedDraw& slot = recent[draw_slot(row,capacity)];
        if (slot.draw!=row) {
            slot = {row,++kept};
        } else if (index.size()==0) {
            index = Rcpp::IntegerVector(Rcpp::no_init(count));
            std::iota(index.begin(),index.begin()+i,1);
        }
        if (index.size()) index[i]=slot.index;
    }
    // The full index costs one integer per sweep.
    if (nodes*(count-kept)<=count) return R_NilValue;
    return index;
}

namespace {
// Store consecutive labels low bits first and report whether every label fits.
template<unsigned Bits>
bool pack_labels(const int* labels, int n, Rbyte* out) {
    constexpr int per_byte = 8/Bits;
    const int full = n/per_byte;
    unsigned seen = 0;
    for (int k=0; k<full; ++k) {
        unsigned byte = 0;
        for (int j=0; j<per_byte; ++j) {
            const unsigned label = static_cast<unsigned>(labels[k*per_byte+j]);
            seen |= label;
            byte |= label << (Bits*j);
        }
        out[k] = static_cast<Rbyte>(byte);
    }
    if (n%per_byte) {
        unsigned byte = 0;
        for (int j=0; j<n%per_byte; ++j) {
            const unsigned label = static_cast<unsigned>(labels[full*per_byte+j]);
            seen |= label;
            byte |= label << (Bits*j);
        }
        out[full] = static_cast<Rbyte>(byte);
    }
    return seen < (1u<<Bits);
}

// Restore the original node order, including a partially filled final byte.
template<unsigned Bits>
void unpack_labels(const Rbyte* from, int n, int* labels) {
    constexpr int per_byte = 8/Bits;
    constexpr unsigned mask = (1u<<Bits)-1;
    const int full = n/per_byte;
    for (int k=0; k<full; ++k) {
        const unsigned byte = from[k];
        for (int j=0; j<per_byte; ++j) labels[k*per_byte+j] = (byte>>(Bits*j)) & mask;
    }
    if (n%per_byte) {
        const unsigned byte = from[full];
        for (int j=0; j<n%per_byte; ++j) labels[full*per_byte+j] = (byte>>(Bits*j)) & mask;
    }
}
}

//' Bit-pack allocation rows for transmission to the main process
//'
//' The sampler emits plain one-row integer matrices. Each column of the wire
//' matrix holds one of these rows, with the first node in the low bits.
//'
//' @param draws List of retained zero-based allocations in sweep order.
//' @param groups Number of clusters.
//' @return Raw matrix with one column per draw, or NULL when packing is unsuitable.
//' @noRd
// [[Rcpp::export(rng = false)]]
SEXP pack_worker_labels_cpp(const Rcpp::List& draws, int groups) {
    if (groups<1 || groups>256 || draws.size()<2 ||
        draws.size()>std::numeric_limits<int>::max()) return R_NilValue;
    const R_xlen_t length = Rf_xlength(VECTOR_ELT(draws,0));
    if (length==0 || length>std::numeric_limits<int>::max() ||
        double(length)*draws.size()<65536 || !draws.attributeNames().empty())
        return R_NilValue;
    const int n = static_cast<int>(length), samples = static_cast<int>(draws.size());
    const int bits = groups<=2 ? 1 : groups<=4 ? 2 : groups<=16 ? 4 : 8;
    const int width = 1+(n-1)/(8/bits);
    if (static_cast<double>(width)*samples>R_XLEN_T_MAX) return R_NilValue;
    Rcpp::RawMatrix data = Rcpp::no_init_matrix(width,samples);
    const auto write = bits==1 ? pack_labels<1> : bits==2 ? pack_labels<2> :
                       bits==4 ? pack_labels<4> : pack_labels<8>;
    for (int s=0; s<samples; ++s) {
        if (s%256==0) Rcpp::checkUserInterrupt();
        SEXP raw = VECTOR_ELT(draws,s);
        if (TYPEOF(raw)!=INTSXP || Rf_xlength(raw)!=n || !plain_row(Rcpp::IntegerVector(raw)))
            return R_NilValue;
        if (!write(INTEGER(raw),n,data.begin()+size_t(s)*width)) return R_NilValue;
    }
    data.attr("nodes") = n;
    data.attr("bits") = bits;
    return data;
}

//' Decode labels from a worker's bit-packed allocation matrix
//'
//' @param data Raw matrix with nodes and bits attributes from the worker encoder.
//' @return List of one-row integer matrices in draw order.
//' @noRd
// [[Rcpp::export(rng = false)]]
Rcpp::List unpack_worker_labels_cpp(const Rcpp::RawMatrix& data) {
    const int n = Rcpp::as<int>(data.attr("nodes")), bits = Rcpp::as<int>(data.attr("bits"));
    if (n<1 || (bits!=1 && bits!=2 && bits!=4 && bits!=8) || data.nrow()!=1+(n-1)/(8/bits))
        Rcpp::stop("Invalid packed allocation dimensions");
    const auto read = bits==1 ? unpack_labels<1> : bits==2 ? unpack_labels<2> :
                      bits==4 ? unpack_labels<4> : unpack_labels<8>;
    Rcpp::List draws(Rcpp::no_init(data.ncol()));
    for (int s=0; s<data.ncol(); ++s) {
        if (s%256==0) Rcpp::checkUserInterrupt();
        Rcpp::IntegerMatrix row = Rcpp::no_init_matrix(1,n);
        read(data.begin()+size_t(s)*data.nrow(),n,row.begin());
        draws[s] = row;
    }
    return draws;
}

//' Match sampled labels to a reference allocation within prior classes
//'
//' @param samples List of retained zero-based allocations in sweep order.
//' @param pivot Zero-based reference allocation in fitted node order.
//' @param groups Number of clusters.
//' @param exchangeable List of disjoint vectors of zero-based labels that may be permuted
//'   together.
//' @param return_permutations Whether to attach the draw-specific label maps when labels are
//'   exchangeable.
//' @return Aligned allocation rows, optionally with a cluster-by-draw permutation attribute.
//' @noRd
// [[Rcpp::export]]
Rcpp::List align_ecr_cpp(Rcpp::List samples, Rcpp::IntegerVector pivot,
                         int groups, Rcpp::List exchangeable, bool return_permutations=false) {
    if (groups < 1) Rcpp::stop("expected at least one cluster");
    std::vector<std::vector<int>> blocks = Rcpp::as<std::vector<std::vector<int>>>(exchangeable);
    std::vector<bool> used(groups);
    for (const auto& block : blocks) {
        for (int label : block) {
            if (label < 0 || label >= groups || used[label])
                Rcpp::stop("exchangeable clusters must form disjoint subsets of labels");
            used[label] = true;
        }
    }
    const bool binary = groups==2 && blocks.size()==1 && blocks.front().size()==2;
    Rcpp::List result(samples.size());
    Rcpp::IntegerMatrix permutation(return_permutations ? groups : 0, return_permutations ? samples.size() : 0);
    Rcpp::IntegerMatrix overlap;
    std::vector<int> partial;
    std::vector<int> mapping(groups);
    MatchingWorkspace work(groups);
    const size_t capacity = recent_capacity(samples.size());
    std::vector<AlignedDraw> recent(capacity);
    std::vector<R_xlen_t> pivot_sizes(groups);
    for (int z : pivot) {
        if (z < 0 || z >= groups) Rcpp::stop("invalid pivot label");
        ++pivot_sizes[z];
    }
    R_xlen_t smallest=pivot.size();
    for (R_xlen_t size : pivot_sizes) if (size>0) smallest=std::min(smallest,size);
    for (R_xlen_t s = 0; s < samples.size(); ++s) {
        if (s % 256 == 0) Rcpp::checkUserInterrupt();
        SEXP raw = VECTOR_ELT(samples,s);
        R_xlen_t previous = s;
        if (s > 0 && raw == VECTOR_ELT(samples,s-1)) {
            previous = s-1;
        } else {
            AlignedDraw& slot = recent[draw_slot(raw,capacity)];
            if (slot.draw == raw) previous = slot.index;
            else slot = {raw,s};
        }
        if (previous != s) {
            result[s] = VECTOR_ELT(result,previous);
            if (return_permutations)
                std::copy_n(permutation.begin()+previous*groups,groups,permutation.begin()+s*groups);
            continue;
        }
        Rcpp::IntegerVector draw = samples[s];
        if (draw.size() != pivot.size()) Rcpp::stop("draw and pivot lengths differ");
        std::iota(mapping.begin(), mapping.end(), 0);
        if (binary) {
            if (swap_binary(draw.begin(),pivot.begin(),draw.size())) std::swap(mapping[0],mapping[1]);
        } else if (!stays_aligned(draw.begin(),pivot.begin(),draw.size(),groups,smallest)) {
            if (overlap.size()==0) overlap = Rcpp::IntegerMatrix(groups,groups);
            else std::fill(overlap.begin(),overlap.end(),0);
            const int* labels = draw.begin();
            const int* target = pivot.begin();
            // Each source label has contiguous counts for all candidate pivot labels.
            int* table = overlap.begin();
            const R_xlen_t n = draw.size();
            auto record = [&](int* cells, R_xlen_t i) {
                const unsigned g = static_cast<unsigned>(labels[i]);
                if (g>=static_cast<unsigned>(groups)) Rcpp::stop("invalid draw label");
                ++cells[size_t(g)*groups+target[i]];
            };
            R_xlen_t i = 0;
            if (groups<=32 && n>=128 && n>=4*groups*groups) {
                // Independent partial counts avoid a dependency on the last
                // increment when many nodes occupy the same overlap cell.
                constexpr int parts = 8;
                const size_t cells = size_t(groups)*groups;
                partial.assign((parts-1)*cells,0);
                for (; i<=n-parts; i+=parts) {
                    record(table,i);
                    for (int j=1; j<parts; ++j) record(partial.data()+(j-1)*cells,i+j);
                }
                for (int j=1; j<parts; ++j)
                    for (size_t h=0; h<cells; ++h) table[h] += partial[(j-1)*cells+h];
            }
            for (; i<n; ++i) record(table,i);
            for (const auto& block : blocks) align_group(block,overlap,mapping,work);
        }
        if (return_permutations)
            std::copy(mapping.begin(),mapping.end(),permutation.begin()+s*groups);
        // The usual draw is a plain one-row integer matrix. R can share it
        // when ECR leaves every label fixed. Other inputs still get a fresh,
        // attribute-free row apart from the two matrix dimensions.
        if (std::is_sorted(mapping.begin(),mapping.end()) && plain_row(draw)) {
            result[s] = draw;
            continue;
        }
        Rcpp::IntegerMatrix aligned(1,draw.size());
        if (binary && mapping[0]==1) {
            std::transform(draw.begin(),draw.end(),aligned.begin(),[](int g){ return 1-g; });
        } else {
            for (R_xlen_t i=0; i<draw.size(); ++i) aligned[i] = mapping[draw[i]];
        }
        result[s] = aligned;
    }
    if (return_permutations) result.attr("permutation") = permutation;
    return result;
}

//' Apply each ECR permutation to proportions and both block axes
//'
//' @param parameters List of draw-by-cluster proportions and cluster-by-cluster-by-draw edge
//'   probabilities.
//' @param permutation Cluster-by-draw integer matrix mapping old labels to zero-based new
//'   labels.
//' @return List of posterior parameter draws in the aligned label order.
//' @noRd
// [[Rcpp::export(rng = false)]]
Rcpp::List align_parameters_cpp(Rcpp::List parameters, Rcpp::IntegerMatrix permutation) {
    const int groups = permutation.nrow(), draws = permutation.ncol();
    Rcpp::NumericMatrix proportions = parameters["proportions"];
    Rcpp::NumericVector edges = parameters["edge_probabilities"];
    Rcpp::IntegerVector dims = edges.attr("dim");
    if (proportions.nrow() != draws || proportions.ncol() != groups ||
        dims.size() != 3 || dims[0] != groups || dims[1] != groups || dims[2] != draws)
        Rcpp::stop("parameter and permutation dimensions differ");

    Rcpp::List result;
    Rcpp::NumericMatrix aligned_proportions;
    Rcpp::NumericVector aligned_edges;
    std::vector<int> seen(groups,-1), moved(groups);
    size_t copied = 0;
    for (int s=0; s<draws; ++s) {
        if (s % 256 == 0) Rcpp::checkUserInterrupt();
        const int* map = permutation.begin()+size_t(s)*groups;
        int count = 0;
        if (groups==2) {
            if (map[0]==0 && map[1]==1) continue;
            if (map[0]!=1 || map[1]!=0) Rcpp::stop("invalid label permutation");
        } else {
            for (int g=0; g<groups; ++g) {
                if (map[g] < 0 || map[g] >= groups || seen[map[g]] == s)
                    Rcpp::stop("invalid label permutation");
                seen[map[g]] = s;
                if (map[g] != g) moved[count++] = g;
            }
            if (!count) continue;
        }
        if (!result.size()) {
            result = Rf_shallow_duplicate(parameters);
            aligned_proportions = Rcpp::clone(proportions);
            aligned_edges = Rcpp::NumericVector(Rf_allocVector(REALSXP,edges.size()));
            DUPLICATE_ATTRIB(aligned_edges,edges);
            result["proportions"] = aligned_proportions;
            result["edge_probabilities"] = aligned_edges;
        }
        const size_t base = size_t(s)*groups*groups;
        // Copy runs of identity draws together. Write each permuted slice
        // directly from the input, without cloning the full array first.
        if (base > copied)
            std::copy(edges.begin()+copied,edges.begin()+base,aligned_edges.begin()+copied);
        copied = base+size_t(groups)*groups;
        // Move columns and rows independently, including asymmetric directed blocks.
        const double* from = edges.begin()+base;
        double* to = aligned_edges.begin()+base;
        if (groups==2) {
            // Swapping both axes reverses a column-major 2-by-2 matrix,
            // including the two different off-diagonal directed entries.
            aligned_proportions(s,0) = proportions(s,1);
            aligned_proportions(s,1) = proportions(s,0);
            std::reverse_copy(from,from+4,to);
            continue;
        }
        for (int j=0; j<count; ++j) {
            const int g = moved[j];
            aligned_proportions(s,map[g]) = proportions(s,g);
        }
        for (int h=0; h<groups; ++h) {
            const double* src = from+size_t(h)*groups;
            double* dst = to+size_t(map[h])*groups;
            if (count <= groups/4) {
                std::copy_n(src,groups,dst);
                for (int j=0; j<count; ++j) {
                    const int g = moved[j];
                    dst[map[g]] = src[g];
                }
            } else {
                for (int g=0; g<groups; ++g) dst[map[g]] = src[g];
            }
        }
    }
    if (result.size() && copied < static_cast<size_t>(edges.size()))
        std::copy(edges.begin()+copied,edges.end(),aligned_edges.begin()+copied);
    return result.size() ? result : parameters;
}

//' Average node assignments over selected posterior draws
//'
//' @param samples List of retained zero-based allocations in sweep order.
//' @param eligible One-based indices of the draws included in the summary.
//' @param groups Number of clusters.
//' @return Node-by-cluster matrix of membership probabilities.
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericMatrix membership_frequencies_cpp(Rcpp::List samples,
                                               Rcpp::IntegerVector eligible,
                                               int groups) {
    if (eligible.size()==0 || samples.size()==0 || groups < 1)
        Rcpp::stop("expected draws and clusters");
    Rcpp::IntegerVector first = samples[0];
    Rcpp::NumericMatrix probabilities(first.size(), groups);
    const size_t capacity = recent_capacity(eligible.size());
    std::vector<DrawVisits> recent(capacity);
    // A matching run contributes the same visit count to all its nodes at
    // their reference labels. Defer those integer increments until the end.
    constexpr int width = 16;
    Rcpp::IntegerVector anchor;
    std::vector<R_xlen_t> matches;
    auto accumulate = [&](SEXP raw, R_xlen_t count) {
        Rcpp::IntegerVector draw(raw);
        if (draw.size()!=first.size()) Rcpp::stop("inconsistent draw lengths");
        if (groups==2) {
            double* ones = probabilities.begin()+draw.size();
            const double visits = static_cast<double>(count);
            unsigned labels = 0;
            const int* z = draw.begin();
            for (R_xlen_t i=0; i<draw.size(); ++i) {
                labels |= static_cast<unsigned>(z[i]);
                ones[i] += z[i] ? visits : 0.;
            }
            if (labels>1) Rcpp::stop("invalid cluster label");
            return;
        }
        const int* labels = draw.begin();
        double* histogram = probabilities.begin();
        const R_xlen_t n = draw.size();
        const double visits = static_cast<double>(count);
        auto record = [&](R_xlen_t i) {
            const unsigned g = static_cast<unsigned>(labels[i]);
            if (g>=static_cast<unsigned>(groups)) Rcpp::stop("invalid cluster label");
            histogram[size_t(g)*n+i] += visits;
        };
        R_xlen_t i = 0;
        if (n>=128 && groups>=3 && eligible.size()>=4) {
            if (anchor.size()==0) {
                anchor = draw;
                for (int g : anchor)
                    if (static_cast<unsigned>(g)>=static_cast<unsigned>(groups))
                        Rcpp::stop("invalid cluster label");
                matches.resize(n/width);
            }
            const int* base = anchor.begin();
            // The probes only select how to count. Each skipped block has
            // its own full equality check, and the final short tail is direct.
            if (std::memcmp(labels+n/2,base+n/2,width*sizeof(int))==0 ||
                std::memcmp(labels+n/4,base+n/4,width*sizeof(int))==0) {
                for (; i<=n-width; i+=width) {
                    if (std::memcmp(labels+i,base+i,width*sizeof(int))==0) matches[i/width]+=count;
                    else for (int j=0; j<width; ++j) record(i+j);
                }
            }
        }
        for (; i<n; ++i) record(i);
    };
    auto count_run = [&](SEXP raw, R_xlen_t visits) {
        DrawVisits& slot = recent[draw_slot(raw,capacity)];
        if (slot.draw != raw) {
            if (slot.draw) accumulate(slot.draw,slot.visits);
            slot = {raw,0};
        }
        slot.visits += visits;
    };
    SEXP previous = nullptr;
    R_xlen_t start = 0;
    for (R_xlen_t s=0; s<eligible.size(); ++s) {
        if (s%1024==0) Rcpp::checkUserInterrupt();
        const int index = eligible[s];
        if (index < 1 || index > samples.size()) Rcpp::stop("invalid draw index");
        SEXP raw = VECTOR_ELT(samples,index-1);
        if (raw!=previous) {
            if (s) count_run(previous,s-start);
            previous = raw;
            start = s;
        }
    }
    count_run(previous,eligible.size()-start);
    for (const DrawVisits& slot : recent)
        if (slot.draw) accumulate(slot.draw,slot.visits);
    if (groups==2) {
        // Both integer counts are exactly representable throughout R's vector range.
        const R_xlen_t n = first.size();
        for (R_xlen_t i=0; i<n; ++i) probabilities[i] = eligible.size()-probabilities[n+i];
    }
    // The total for any node fits exactly in double throughout R's vector
    // length range, regardless of the order of these additions.
    for (size_t block=0; block<matches.size(); ++block) {
        if (!matches[block]) continue;
        for (int j=0; j<width; ++j) {
            const R_xlen_t i = block*width+j;
            probabilities(i,anchor[i]) += matches[block];
        }
    }
    for (double& p : probabilities) p /= eligible.size();
    return probabilities;
}

//' Copy plain allocation rows into a matrix for evidence estimation
//'
//' Convert the sampler's plain one-row matrices to the draws-by-nodes matrix
//' expected by THAMES. Let rbind handle named, attributed or legacy inputs.
//'
//' @param draws List of retained zero-based allocations in sweep order.
//' @return Draw-by-node integer matrix, or NULL for inputs requiring R's rbind semantics.
//' @noRd
// [[Rcpp::export(rng = false)]]
SEXP allocation_matrix_cpp(const Rcpp::List& draws) {
    if (!draws.size() || draws.size()>INT_MAX || !draws.attributeNames().empty())
        return R_NilValue;
    const int count = draws.size();
    std::vector<const int*> rows(count);
    SEXP previous = nullptr;
    int nodes = 0;
    for (int s=0; s<count; ++s) {
        if (s%1024==0) Rcpp::checkUserInterrupt();
        SEXP row = VECTOR_ELT(draws,s);
        if (row!=previous) {
            if (TYPEOF(row)!=INTSXP || !plain_row(Rcpp::IntegerVector(row))) return R_NilValue;
            if (!s) {
                nodes = Rf_ncols(row);
                if (!nodes) return R_NilValue;
            } else if (Rf_ncols(row)!=nodes) return R_NilValue;
        }
        rows[s] = INTEGER(row);
        previous = row;
    }
    Rcpp::IntegerMatrix matrix = Rcpp::no_init_matrix(count,nodes);
    // Write a contiguous stretch of each output column while the matching
    // input rows are still in cache. Preserve draw order and multiplicity.
    constexpr int width = 16;
    for (int start=0; start<count;) {
        if (start%256==0) Rcpp::checkUserInterrupt();
        const int length = std::min(width,count-start);
        for (int j=0; j<nodes; ++j) {
            int* dest = matrix.begin()+size_t(j)*count+start;
            for (int i=0; i<length; ++i) dest[i] = rows[start+i][j];
        }
        start += length;
    }
    return matrix;
}
