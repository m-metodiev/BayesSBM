#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <map>
#include <cmath>
#include <cfenv>
#include <cstring>
#include <vector>
#include <numeric>
#include <memory>
#include <climits>
#include <bitset>
#include <cstdint>
#include <limits>
#include <type_traits>

using namespace Rcpp;

namespace {
// Validate the matrix and visit observed edges, or missing off-diagonal
// dyads when storing a nearly complete graph. Skip uniform runs in either case.
template<bool Missing=false, typename T, typename Visit>
void visit_edges(const T* data, int n, int columns, Visit visit) {
    if (n == 0 || columns != n) stop("A must be a nonempty square matrix");
    static constexpr T skip = Missing ? 1 : 0;
    static constexpr T uniform[8] = {skip,skip,skip,skip,skip,skip,skip,skip};
    for (int j=0; j<n; ++j) {
        const T* column = data + size_t(j)*n;
        if (column[j] != 0) stop("A must have a zero diagonal");
        for (int i=0; i<n;) {
            if (n-i >= 8 && std::memcmp(column+i,uniform,sizeof(uniform)) == 0) {
                i += 8;
                continue;
            }
            const int end = i+std::min(n-i,8);
            for (; i<end; ++i) {
                if (column[i] == skip || (Missing && i==j)) continue;
                if (column[i] != (Missing ? 0 : 1)) stop("A must be binary");
                visit(i,j);
            }
        }
    }
}

// A few evenly spaced columns distinguish dense scans from inputs where
// skipping runs of zeros is cheaper. This only selects the traversal.
template<int Type>
bool use_dense_pairs(const Matrix<Type>& A) {
    const int n = A.nrow();
    if (n<256 || A.ncol()!=n) return false;
    size_t nonzero = 0;
    for (int k=0; k<4; ++k) {
        const auto* column = A.begin()+size_t(k)*(n/4)*n;
        nonzero += n-std::count(column,column+n,0);
    }
    return nonzero*16>=size_t(n)*4;
}

// Check the diagonal and visit opposite entries of each unordered vertex pair together.
template<int Type, typename Visit>
void visit_pairs(const Matrix<Type>& A, Visit visit) {
    const int n = A.nrow();
    const auto* data = A.begin();
    for (int j=0; j<n; ++j) if (data[size_t(j)*n+j]!=0) stop("A must have a zero diagonal");
    // Process the two orientations together in cache-sized tiles. For each
    // vertex the other endpoint still arrives in ascending order.
    constexpr int width = 64;
    for (int col=0; col<n;) {
        const int end_col = col+std::min(width,n-col);
        for (int row=0; row<end_col;) {
            const int end_row = row+std::min(width,n-row);
            for (int j=col; j<end_col; ++j) {
                const auto* column = data+size_t(j)*n;
                for (int i=row; i<std::min(j,end_row); ++i) {
                    const auto forward = column[i], reverse = data[size_t(i)*n+j];
                    if ((forward!=0 && forward!=1) || (reverse!=0 && reverse!=1)) stop("A must be binary");
                    visit(i,j,forward,reverse);
                }
            }
            row=end_row;
        }
        col=end_col;
    }
}

// Treat the adjacency as directed when at least one pair has unequal entries.
template<int Type>
bool infer_direction(const Matrix<Type>& A) {
    bool directed = false;
    if (use_dense_pairs(A)) {
        visit_pairs(A,[&](int,int,auto a,auto b){ directed |= a!=b; });
        return directed;
    }
    visit_edges(A.begin(),A.nrow(),A.ncol(),[&](int i, int j) {
        if (!directed && A(j,i) != 1) directed = true;
    });
    return directed;
}

struct BetaRows {
    const double* before = nullptr;
    const double* after = nullptr;
};

struct DirectConditionals {
    // Keep the prior with the weight table so a different prior cannot reuse its conditionals.
    DirectConditionals(const NumericVector& shapes, size_t length)
        : alpha(shapes.begin(),shapes.end()), weights(length,std::numeric_limits<double>::quiet_NaN()) {}
    const std::vector<double> alpha;
    std::vector<double> weights;
};

struct BinaryRatio {
    std::uint64_t key = UINT64_MAX;
    double value = 0.;
};

// These two tables depend on the beta shape and floating-point rounding.
// They contain special-function values, independent of graph or chain state.
struct GammaTerms {
    // Bind cached gamma evaluations to their prior, rounding mode and graph-size regime.
    GammaTerms(double prior, int rounding, bool large) : prior(prior), rounding(rounding), large(large) {}
    const double prior;
    const int rounding;
    const bool large;
    std::vector<double> grid, ties;

    // The last compatible table can be reused by sequential fits on this thread.
    static std::shared_ptr<GammaTerms>& recent() {
        static thread_local std::shared_ptr<GammaTerms> last;
        return last;
    }

    // Share evaluations only when the prior and floating-point settings match.
    static std::shared_ptr<GammaTerms> acquire(double prior, bool reuse, bool large) {
        const int rounding = std::fegetround();
        const auto& last = recent();
        if (reuse && rounding>=0 && last && last->prior==prior && last->rounding==rounding && last->large==large)
            return last;
        return std::make_shared<GammaTerms>(prior,rounding,large);
    }
};

struct PriorTables {
    // Keep block-specific tables together and acquire compatible gamma evaluations.
    PriorTables(double prior, bool reuse, bool large)
        : prior(prior), gamma(GammaTerms::acquire(prior,reuse,large)) {}
    PriorTables(const PriorTables&) = delete;
    const double prior;
    std::vector<double> values;
    std::vector<BetaRows> rows;
    std::vector<std::vector<BinaryRatio>> binary_ratios;
    const std::shared_ptr<GammaTerms> gamma;
    bool prepared = false;
    std::shared_ptr<DirectConditionals> direct;
};

// A read-only range over one vertex's sorted neighbors.
struct NeighborRange {
    const int* ptr;
    size_t count;
    // Iterate over neighbors in the owning adjacency storage without copying their indices.
    const int* begin() const { return ptr; }
    const int* end() const { return ptr+count; }
    size_t size() const { return count; }
    bool empty() const { return !count; }
    int operator[](size_t i) const { return ptr[i]; }
    // Compare the contents of the neighbor lists, even when stored at different addresses.
    bool operator!=(const NeighborRange& other) const {
        return count!=other.count || (count && !std::equal(begin(),end(),other.begin()));
    }
    // Lexicographic order places vertices with identical neighborhoods together.
    bool operator<(const NeighborRange& other) const {
        return std::lexicographical_compare(begin(),end(),other.begin(),other.end());
    }
};

// Rows borrow ranges from entries after its final allocation. Moving the
// buffers preserves the ranges. Copying them would leave stale pointers.
struct NeighborRows {
    // Row views point into entries, so ownership can move but cannot be copied.
    NeighborRows() = default;
    NeighborRows(const NeighborRows&) = delete;
    NeighborRows& operator=(const NeighborRows&) = delete;
    NeighborRows(NeighborRows&&) = default;
    NeighborRows& operator=(NeighborRows&&) = default;
    std::vector<NeighborRange> rows;
    std::vector<int> entries;
    // Return the non-owning neighbor range for one zero-based vertex.
    const NeighborRange& operator[](int i) const { return rows[i]; }
    // Build row views after the final entry buffer has been allocated.
    template<typename Index>
    void set_rows(const std::vector<Index>& offsets) {
        static const int empty=0;
        const int* base=entries.empty() ? &empty : entries.data();
        rows.resize(offsets.size()-1);
        for (size_t i=0; i<rows.size(); ++i)
            rows[i]={base+offsets[i],size_t(offsets[i+1]-offsets[i])};
    }
    // Convert degrees to offsets and allocate all neighbor lists contiguously.
    template<typename Index>
    void allocate_by_degree(std::vector<Index>& index) {
        std::partial_sum(index.begin(),index.end(),index.begin());
        entries.resize(index.back());
        set_rows(index);
    }

};

struct Network {
    int n;
    bool directed;
    bool stores_missing = false;
    // If only a few vertices touch one-way arcs, retain all their indices.
    // Once the bound is exceeded, use the general directed calculations.
    std::vector<int> asymmetric_vertices;
    bool reciprocal = false; // Directed, with identical incoming and outgoing neighbor sets.
    std::uint64_t arcs = 0; // Stored entries, counting both orientations for an undirected edge.
    NeighborRows outgoing, incoming;

    // Up to 64 vertices fit in one word. The graph fixes these masks for
    // every chain, cluster count and prior. Cluster membership stays chain-local.
    struct MaskedVertex {
        std::uint64_t out = 0, in = 0;
        int sends = 0, receives = 0;
    };
    mutable std::vector<MaskedVertex> masks;
    // Build neighbor bit masks on first use for small-graph allocation updates.
    const std::vector<MaskedVertex>& neighbor_masks() const {
        if (masks.empty()) {
            std::vector<MaskedVertex> packed(n);
            for (int i=0; i<n; ++i) {
                auto& row = packed[i];
                row.sends = outgoing[i].size();
                for (int j : outgoing[i]) row.out |= UINT64_C(1)<<j;
                if (directed) {
                    row.receives = incoming[i].size();
                    for (int j : incoming[i]) row.in |= UINT64_C(1)<<j;
                }
            }
            masks.swap(packed);
        }
        return masks;
    }

    // Packed adjacency is immutable and shared across chains. The membership
    // masks below are built separately for each allocation.
    mutable std::vector<std::uint64_t> packed_adjacency;
    mutable size_t packed_groups = 0;
    // Pack outgoing rows and, for directed graphs, incoming rows in a separate plane.
    const std::uint64_t* packed_rows(size_t words) const {
        if (packed_adjacency.empty()) {
            const size_t plane = size_t(n)*words;
            std::vector<std::uint64_t> rows(plane*(directed ? 2 : 1));
            for (int i=0; i<n; ++i) {
                auto* out = rows.data()+size_t(i)*words;
                for (int j : outgoing[i]) out[j/64] |= UINT64_C(1)<<(j%64);
                if (directed) {
                    auto* in = out+plane;
                    for (int j : incoming[i]) in[j/64] |= UINT64_C(1)<<(j%64);
                }
            }
            packed_adjacency.swap(rows);
        }
        return packed_adjacency.data();
    }

    // A prepared graph keeps the most recent prior's tables between calls.
    // Each active chain owns a reference in case a progress callback starts
    // a nested fit on the same graph with a different prior.
    mutable std::shared_ptr<PriorTables> recent_tables;
    // Look up the current graph's tables by the symmetric beta shape.
    std::shared_ptr<PriorTables> tables_for(double prior, bool reuse) const {
        if (!recent_tables || recent_tables->prior!=prior)
            recent_tables = std::make_shared<PriorTables>(prior,reuse,n>=1024);
        return recent_tables;
    }

    // Read and validate a dense or sparse adjacency, honoring the specified direction.
    Network(SEXP input, bool directed, bool allow_missing=false) : n(0), directed(directed) {
        if (Rf_isS4(input)) {
            read_sparse(S4(input),allow_missing);
        } else if (TYPEOF(input)==INTSXP) {
            read_dense(IntegerMatrix(input),allow_missing);
        } else if (TYPEOF(input)==LGLSXP) {
            read_dense(LogicalMatrix(input),allow_missing);
        } else {
            read_dense(NumericMatrix(input),allow_missing);
        }
        arcs = outgoing.entries.size();
        reciprocal = directed;
        for (int i=0; directed && i<n; ++i) {
            if (i%256==0) checkUserInterrupt();
            if (outgoing[i]!=incoming[i]) {
                reciprocal = false;
                if (n<128 || asymmetric_vertices.size()>=16) {
                    asymmetric_vertices.clear();
                    break;
                }
                asymmetric_vertices.push_back(i);
            }
        }
    }

    // Count present arcs even when the network stores the complement.
    std::uint64_t observed_arcs() const {
        return stores_missing ? std::uint64_t(n)*(n-1)-arcs : arcs;
    }

    // Read a dense adjacency, optionally storing absent dyads for a nearly complete graph.
    template<int Type>
    void read_dense(const Matrix<Type>& A, bool allow_missing) {
        set_size(A.nrow(),A.ncol());
        if (allow_missing && can_store_missing()) {
            // A zero diagonal contributes n zeros before any missing dyads.
            const std::uint64_t limit = max_missing()+n;
            std::uint64_t zeros = 0;
            for (int j=0; j<n && zeros<=limit; ++j) {
                const auto* column = A.begin()+size_t(j)*n;
                zeros += std::count(column,column+n,0);
            }
            stores_missing = zeros<=limit;
        }
        if (!stores_missing && use_dense_pairs(A)) {
            read_pairs(A);
            return;
        }
        // For sparse columns, append entries once and build the reverse index.
        NeighborRows& cols=directed ? incoming : outgoing;
        std::vector<size_t> offsets(n+size_t(1)), next(directed ? n+size_t(1) : 0);
        auto record=[&](int i,int j) {
            cols.entries.push_back(i);
            ++offsets[j+1];
            if (directed) ++next[i+1];
        };
        if (stores_missing) visit_edges<true>(A.begin(),n,n,record);
        else visit_edges(A.begin(),n,n,record);
        std::partial_sum(offsets.begin(),offsets.end(),offsets.begin());
        finish_columns(offsets,next);
    }

    // A degree pass gives both orientations fixed storage. The tiled pass
    // validates every dyad and fills each vertex's row in neighbor order.
    template<int Type>
    void read_pairs(const Matrix<Type>& A) {
        std::vector<size_t> out(n+size_t(1)), in(directed ? n+size_t(1) : 0);
        std::vector<unsigned> sources(directed ? n : 0);
        for (int j=0; j<n; ++j) {
            if (j%256==0) checkUserInterrupt();
            const auto* col=A.begin()+size_t(j)*n;
            unsigned degree=0;
            if (directed) {
                for (int i=0; i<n; ++i) {
                    const unsigned present=col[i]==1;
                    sources[i]+=present;
                    degree+=present;
                }
                in[j+1]=degree;
            } else out[j+1]=std::count(col,col+n,1);
        }
        if (directed) std::copy(sources.begin(),sources.end(),out.begin()+1);
        outgoing.allocate_by_degree(out);
        if (directed) incoming.allocate_by_degree(in);
        auto add=[&](int i,int j) {
            outgoing.entries[out[i]++]=j;
            if (directed) incoming.entries[in[j]++]=i;
        };
        visit_pairs(A,[&](int i,int j,auto forward,auto reverse){
            if (!directed && forward!=reverse) stop("Undirected A must be symmetric");
            if (forward) add(i,j);
            if (reverse) add(j,i);
        });
    }

    // Within this range every possible integer block count is exact in a double.
    bool can_store_missing() const { return n>=128 && n<=(1<<26); }
    // Count gaps directly only when their average number is small and the
    // extra scan needed to select the representation pays for itself.
    std::uint64_t max_missing() const {
        return std::min(UINT64_C(16)*n,std::uint64_t(n)*(n-1)/64);
    }

    // Require a positive square adjacency before allocating per-vertex storage.
    void set_size(int rows, int columns) {
        if (rows <= 0 || columns != rows) stop("A must be a nonempty square matrix");
        n = rows;
    }

    // Read compressed sparse columns directly and validate their stored edge values.
    void read_sparse(const S4& A, bool allow_missing) {
        if (!A.is("dgCMatrix")) stop("Expected a dgCMatrix sparse adjacency matrix");
        const IntegerVector dims = A.slot("Dim"), offsets = A.slot("p"), rows = A.slot("i");
        const NumericVector values = A.slot("x");
        if (dims.size() != 2) stop("Invalid sparse matrix dimensions");
        set_size(dims[0],dims[1]);
        if (offsets.size() != R_xlen_t(n)+1 || offsets[0] != 0 ||
            offsets[n] != rows.size() || values.size() != rows.size())
            stop("Invalid sparse column storage");
        // A sparse matrix may explicitly store zeros. Reserve only the
        // entries we will keep, including in the complementary representation.
        const std::uint64_t possible = std::uint64_t(n)*(n-1);
        const auto observed = static_cast<std::uint64_t>(std::count(values.begin(),values.end(),1.));
        stores_missing = allow_missing && can_store_missing() && observed<=possible &&
                         possible-observed<=max_missing();
        // Column order and sorted row indices give exactly the same neighbor
        // order as the dense scan, including for reciprocal directed edges.
        NeighborRows& columns = directed ? incoming : outgoing;
        std::vector<int> starts(n+size_t(1)), next(directed ? n+size_t(1) : 0);
        columns.entries.reserve(static_cast<size_t>(stores_missing ? possible-observed : observed));
        auto record = [&](int i) {
            columns.entries.push_back(i);
            if (directed) ++next[i+1];
        };
        for (int j=0; j<n; ++j) {
            if (j%256==0) checkUserInterrupt();
            int begin = offsets[j], end = offsets[j+1];
            if (end < begin || end > rows.size()) stop("Invalid sparse column offsets");
            int previous = -1, next_row = 0;
            auto add_gaps_before = [&](int end_row) {
                for (; next_row<end_row; ++next_row) if (next_row!=j) record(next_row);
            };
            for (int k=begin; k<end; ++k) {
                int i = rows[k];
                if (i <= previous || i >= n) stop("Invalid sparse row index");
                previous = i;
                if (values[k] == 0) continue;
                if (values[k] != 1) stop("A must be binary");
                if (i == j) stop("A must have a zero diagonal");
                if (stores_missing) {
                    add_gaps_before(i);
                    next_row = i+1;
                } else record(i);
            }
            if (stores_missing) add_gaps_before(n);
            starts[j+1]=columns.entries.size();
        }
        finish_columns(starts,next);
    }

    // Finish the column views and construct outgoing rows when direction matters.
    template<typename Index>
    void finish_columns(const std::vector<Index>& starts, std::vector<Index>& next) {
        NeighborRows& columns=directed ? incoming : outgoing;
        columns.set_rows(starts);
        if (directed) {
            outgoing.allocate_by_degree(next);
            for (int j=0; j<n; ++j)
                for (int i : incoming[j]) outgoing.entries[next[i]++]=j;
        } else {
            // Sources arrive in ascending order, so each reverse list can
            // be checked in one forward scan, including when storing gaps.
            std::vector<size_t> cursor(n,0);
            for (int i=0; i<n; ++i) for (int j : outgoing[i]) {
                const auto& reverse = outgoing[j];
                if (cursor[j]>=reverse.size() || reverse[cursor[j]++]!=i)
                    stop("Undirected A must be symmetric");
            }
        }
    }
};

// Mark external pointers so R objects of an unrelated native type can be rejected.
SEXP network_tag() {
    return Rf_install("BayesSBM_prepared_network");
}

// Validate the pointer tag before treating its address as a Network.
XPtr<Network> checked_network(SEXP pointer) {
    if (TYPEOF(pointer)!=EXTPTRSXP || R_ExternalPtrTag(pointer)!=network_tag())
        stop("Invalid prepared network");
    return XPtr<Network>(pointer);
}

// Standalone native callers can still pass a matrix. A fit owns one immutable
// adjacency structure per R process and borrows it for sampling and scoring.
struct NetworkInput {
    std::unique_ptr<Network> owned;
    const Network* graph;
    // Borrow a compatible prepared graph or own the graph constructed from an adjacency.
    NetworkInput(SEXP input, bool directed, bool allow_missing=false) {
        if (TYPEOF(input)==EXTPTRSXP) {
            graph = checked_network(input).get();
            if (!graph || graph->directed!=directed) stop("Unavailable or incompatible prepared network");
        } else {
            owned.reset(new Network(input,directed,allow_missing));
            graph = owned.get();
        }
    }
};

// Encode each cluster's members as a bit set indexed by vertex.
void pack_members(const int* labels, int n, size_t groups, size_t words,
                  std::vector<std::uint64_t>& members) {
    members.assign(groups*words,0);
    for (int i=0; i<n; ++i)
        members[size_t(labels[i])*words+i/64] |= UINT64_C(1)<<(i%64);
}

// Count ties to each cluster by intersecting the adjacency row with membership masks.
void intersection_counts(const std::uint64_t* row, int degree, const std::uint64_t* members,
                         size_t words, size_t groups, int* counts) {
    // All vertices belong to one cluster, so the final count is the degree
    // less the ties already counted.
    for (size_t h=0; h+1<groups; ++h) {
        int count = 0;
        for (size_t j=0; j<words; ++j) count += std::bitset<64>(row[j]&members[j]).count();
        counts[h] = count;
        degree -= count;
        members += words;
    }
    counts[groups-1] = degree;
}

// Sufficient statistics for p(A,z | K), integrating out both parameter sets.
struct Counts {
    std::vector<int> size;
    NumericMatrix observed;
    const size_t groups;
    bool directed;

    // Allocate the cluster sizes and block edge counts used by both Gibbs kernels.
    Counts(int K, bool directed) : size(K), observed(K,K), groups(K), directed(directed) {}

    // R matrices store columns contiguously. The cluster count is fixed for this chain.
    double& edges(int g, int h) { return observed.begin()[size_t(h)*groups+g]; }
    // Read a block count using the same column-major offset as the mutable accessor.
    double edges(int g, int h) const { return observed.begin()[size_t(h)*groups+g]; }

    std::vector<int> minority;

    // Count each stored edge touching a minority vertex once. All remaining
    // stored edges lie inside the largest block, including when storing gaps.
    bool count_minority(const Network& net,const IntegerVector& z) {
        if (net.n<64 || net.arcs<std::uint64_t(net.n)*2) return false;
        const int main = z[0]==z[net.n/2] ? z[0] : z[net.n-1];
        int different = 0;
        for (int j=0; j<8; ++j)
            if (z[size_t(j)*(net.n/8)]!=main && ++different>1) return false;

        // Only commit counts after checking the actual cost. A few hubs can
        // account for most of a sparse graph's edges.
        minority.clear();
        std::uint64_t work = 0;
        for (int i=0; i<net.n; ++i) if (z[i]!=main) {
            work += 1+net.outgoing[i].size()+(directed ? net.incoming[i].size() : 0);
            if (work>net.arcs/4 || minority.size()>=size_t(net.n)/8) return false;
            minority.push_back(i);
        }
        std::uint64_t remaining = net.arcs/(directed ? 1 : 2);
        size[main] = net.n-minority.size();
        for (int i : minority) {
            const int g = z[i];
            ++size[g];
            for (int j : net.outgoing[i]) {
                const int h = z[j];
                if (directed) ++edges(g,h);
                else if (h==main || j<i) ++edges(std::min(g,h),std::max(g,h));
                else continue;
                --remaining;
            }
            if (directed) for (int j : net.incoming[i]) if (z[j]==main) {
                ++edges(main,g);
                --remaining;
            }
        }
        edges(main,main) = remaining;
        return true;
    }

    // Rebuild sizes and observed block counts for the supplied allocation.
    void count(const Network& net, const IntegerVector& z,
               const std::uint64_t* initial_members=nullptr) {
        // Every nonzero edge count belongs to a previously occupied column.
        if (groups>=16 && size_t(std::count(size.begin(),size.end(),0))*2>=groups) {
            for (size_t h=0;h<groups;++h)
                if (size[h]) std::fill_n(observed.begin()+h*groups,groups,0.);
        } else std::fill(observed.begin(),observed.end(),0.);
        std::fill(size.begin(),size.end(),0);
        if (groups==1) {
            size[0] = net.n;
            edges(0,0) = net.arcs/(directed ? 1 : 2);
        } else if (initial_members || (!net.packed_adjacency.empty() && groups<=net.packed_groups)) {
            const size_t words = (size_t(net.n)+63)/64;
            std::vector<std::uint64_t> local;
            if (!initial_members) {
                pack_members(z.begin(),net.n,groups,words,local);
                initial_members = local.data();
            }
            std::vector<int> ties(groups);
            for (int i=0; i<net.n; ++i) {
                const int g = z[i];
                ++size[g];
                const auto* row = net.packed_adjacency.data()+size_t(i)*words;
                intersection_counts(row,net.outgoing[i].size(),initial_members,words,groups,ties.data());
                for (size_t h=directed ? 0 : g; h<groups; ++h) edges(g,h) += ties[h];
            }
            // Between-cluster counts used one orientation. A within-cluster
            // undirected edge appeared in both endpoint rows.
            if (!directed) for (size_t g=0; g<groups; ++g) edges(g,g) *= .5;
        } else if (!count_minority(net,z)) {
            for (int i = 0; i < net.n; ++i) {
                int g = z[i];
                ++size[g];
                for (int j : net.outgoing[i]) {
                    if (!directed && j >= i) break;  // neighbor lists are in ascending order
                    int h = z[j];
                    if (directed) ++edges(g,h);
                    else ++edges(std::min(g,h), std::max(g,h));
                }
            }
        }
        if (net.stores_missing) {
            for (int h=0; h<static_cast<int>(groups); ++h) {
                if (!size[h]) continue;
                for (int g=0; g<(directed ? static_cast<int>(groups) : h+1); ++g)
                    edges(g,h) = dyads(g,h)-edges(g,h);
            }
        }
    }

    // Count possible loopless dyads, counting undirected within-cluster pairs once.
    double dyads(int g, int h) const {
        if (g == h) return static_cast<double>(size[g]) * (size[g]-1) / (directed ? 1 : 2);
        return static_cast<double>(size[g]) * size[h];
    }

    static constexpr int short_sum_limit = 8;

    // Log rising factorial. Use direct increments when subtraction loses precision.
    template<typename GammaDifference>
    static double rising(double x, std::int64_t m, GammaDifference gamma_difference) {
        if (m == 0) return 0.;
        if (m > short_sum_limit && x < 1e5 * m) return gamma_difference(x + m, x);
        double ans = 0.;
        for (std::int64_t j=0; j<m; ++j) ans += std::log(x+j);
        return ans;
    }

    // Compute the log rising factorial using log gamma differences for the long-product case.
    static double rising(double x, std::int64_t m) {
        return rising(x, m, [](double upper, double lower) {
            return std::lgamma(upper) - std::lgamma(lower);
        });
    }
};

// Save partial sums at fixed lengths. Extending a checkpoint adds exactly
// the same log terms, in the same order, as starting the sum from zero.
struct RisingPrefix {
    int stride = 1;
    std::vector<double> sums;

    // Choose the prefix spacing to keep the table within its entry budget.
    void bound(double maximum, size_t entries) {
        stride = std::max(1,static_cast<int>(std::ceil(maximum/double(entries))));
    }

    // Extend prefix sums on demand and evaluate the remaining factors explicitly.
    double sum(double base, int length) {
        if (sums.empty()) sums.push_back(0.);
        const int index = length/stride;
        while (static_cast<int>(sums.size())<=index) {
            const int start = (static_cast<int>(sums.size())-1)*stride;
            double value = sums.back();
            for (int j=start; j<start+stride; ++j) value += std::log(base+j);
            sums.push_back(value);
        }
        double value = sums[index];
        for (int j=index*stride; j<length; ++j) value += std::log(base+j);
        return value;
    }
};

// For a concentrated beta prior, small differences of lgamma values can
// lose precision. Keep the existing direct sum and reuse its individual logs.
struct PriorLogs {
    double base = 0.;
    int limit = 0;
    RisingPrefix prefix;
    std::vector<double> values;

    // Size the log-factor tables for this prior shape and possible number of dyads.
    void setup(double shape, double possible) {
        base = shape;
        const double max_prefix = std::min({possible, double(INT_MAX), shape/1e5});
        prefix.bound(max_prefix,131072);
        const int extent = static_cast<int>(std::min(possible+1,262144.));
        const double end = shape+extent;
        // Every integer offset in this range must preserve the fractional
        // part of the shape, even across a power-of-two boundary.
        if (end<=9007199254740992. && end-std::floor(end)==shape-std::floor(shape) &&
            end-shape==extent) limit = extent;
    }

    // Sum consecutive log factors, using a cached prefix when starting at the prior.
    double sum(double start, std::int64_t length) {
        if (!length) return 0.;
        if (start==base && length<=INT_MAX) return prefix.sum(base,static_cast<int>(length));
        double value = 0.;
        if (start+static_cast<double>(length-1)==start) {
            // All additions to the argument round to precisely the same double.
            const double term = std::log(start);
            for (std::int64_t j=0; j<length; ++j) value += term;
            return value;
        }
        const double offset = start-base;
        if (offset>=0 && offset+length<=limit) {
            const int first = static_cast<int>(offset);
            const int last = first+static_cast<int>(length);
            if (last>static_cast<int>(values.size())) {
                const int previous = values.size();
                values.resize(last);
                for (int i=previous; i<last; ++i) values[i] = std::log(base+i);
            }
            for (int i=first; i<last; ++i) value += values[i];
        } else {
            for (std::int64_t j=0; j<length; ++j) value += std::log(start+j);
        }
        return value;
    }
};

// Preserve the relative order of occupied labels. For a common Dirichlet shape,
// their ranks identify every nonzero block contribution in its summation order.
struct RankedConditionals {
    struct Entry {
        std::uint64_t key=UINT64_MAX;
        double empty, at_vertex[8];
    };
    struct ScoreEntry {
        std::uint64_t key=UINT64_MAX;
        double value=0.;
    };
    int nodes=0;
    unsigned bits=0;
    std::vector<Entry> entries;
    std::vector<ScoreEntry> scores;
    std::uint64_t order=0, key=0;
    Entry* entry=nullptr;

    // Bit (i,j) records z[i] < z[j]. Clearing a vertex's row and column
    // preserves all order and equality relations among the remaining labels.
    static std::uint64_t incident(int i) {
        return (UINT64_C(255)<<(8*i)) | (UINT64_C(0x0101010101010101)<<i);
    }
    // Mix the order key before choosing a conditional-cache slot.
    static std::uint64_t hash(std::uint64_t key) {
        return (key^(key>>29))*UINT64_C(0x9e3779b97f4a7c15);
    }
    // Update only the pairwise ordering relations incident to the moved node.
    void moved(int i,const int* labels) {
        order &= ~incident(i);
        const int group=labels[i];
        unsigned row=0;
        for (int j=0;j<nodes;++j) {
            row |= unsigned(group<labels[j])<<j;
            order |= std::uint64_t(labels[j]<group)<<(8*j+i);
        }
        order |= std::uint64_t(row)<<(8*i);
    }
    // Build the initial ordering and allocate its conditional and score caches.
    void enable(const IntegerVector& z) {
        nodes=z.size();
        bits = nodes<=4 ? 7 : (nodes==5 ? 9 : 11);
        entries.resize(size_t(nodes)<<bits);
        scores.resize(size_t(2)<<bits);
        for (int i=0;i<nodes;++i) moved(i,z.begin());
    }
    // Recover candidate weights from the relative ordering of the other labels.
    bool lookup(int i,const int* labels,std::vector<double>& weights) {
        key=order & ~incident(i);
        entry=&entries[(size_t(i)<<bits)+(hash(key)>>(64-bits))];
        if (entry->key!=key) return false;
        std::fill(weights.begin(),weights.end(),entry->empty);
        for (int j=0;j<nodes;++j) if (j!=i) weights[labels[j]]=entry->at_vertex[j];
        return true;
    }
    // Store the shared empty-cluster weight and the weights for occupied labels.
    void store(int i,const int* labels,const Counts& c,const std::vector<double>& weights) {
        const auto first=std::find(c.size.begin(),c.size.end(),0);
        // If every cluster is occupied, lookup overwrites every weight.
        entry->empty=first==c.size.end() ? 0. : weights[first-c.size.begin()];
        for (int j=0;j<nodes;++j) if (j!=i) entry->at_vertex[j]=weights[labels[j]];
        entry->key=key;
    }
    // Reuse the collapsed log joint score for a matching full ordering.
    template<typename Evaluate>
    double retained_score(Evaluate evaluate) {
        // With identical Dirichlet shapes, empty labels add only zero.
        // The full order preserves the sequence of all occupied size and
        // block terms, including both directions of directed blocks.
        auto& saved=scores[hash(order)>>(63-bits)];
        if (saved.key!=order) saved={order,evaluate()};
        return saved.value;
    }
};

// Block counts repeat across sweeps and allocations. Evaluate a given beta
// integral once for small counts, using the same formula for larger blocks.
struct JointScore {
    const NumericVector& alpha;
    // With at most 2^53 observed arcs, mirrored integer counts remain
    // exactly equal under the single-vertex edge updates.
    const bool reciprocal;
    double a0, log_beta_prior, normalizer;
    static constexpr int max_cached_dyads = 512;
    RankedConditionals ranked;
    int cache_limit;
    bool direct_small_blocks = false;
    std::shared_ptr<PriorTables> table;
    std::vector<double>& beta_cache;
    std::vector<BetaRows>& beta_rows;
    // Repeated vertex updates often have identical block counts. A collision
    // replaces one entry. The two cluster sizes and diagonal flag determine the
    // possible dyads and the number added. Edge and incident tie counts are separate.
    using PredictionKey = std::array<std::uint64_t,3>;
    struct Prediction {
        PredictionKey counts;
        double value;
    };
    // Separate the two parities of each cluster size: removing the current
    // vertex commonly alternates a size between m and m-1.
    static constexpr size_t hit_slots = 8;
    static constexpr size_t direction_slots = 2 * 2 * hit_slots;
    // Large blocks revisit a wider range of integer-spaced gamma arguments.
    static constexpr size_t large_gamma_capacity = 65536;
    const size_t gamma_capacity;
    static constexpr size_t prediction_capacity = 16384;
    const size_t pair_slots;
    std::vector<Prediction> predictions;
    struct Denominator { std::uint64_t sizes; double value; };
    std::vector<Denominator> denominators;
    bool complete_blocks = false;
    int uniform_bound = 0;
    std::vector<double> uniform_ratios;
    int size_limit;
    std::vector<double> size_terms;

    // For small graphs, cache a predictive log ratio by the two cluster sizes,
    // the block edge count and the incident ties. Labels and prior weights do
    // not enter this ratio. Diagonal blocks have a separate row because they
    // have a different number of possible dyads.
    static constexpr int size_bound = 22, edge_bound = 24, tie_bound = 4;
    static_assert(size_bound*(size_bound-1) <= max_cached_dyads,
                  "Small-block ratios must use the beta-integral calculation");
    std::vector<double> small_ratios, log_masses;
    std::vector<int> occupied_labels;

    // Locate the workspace for a bounded pair of cluster sizes, or request the general path.
    double* small_row(bool diagonal, int candidate_size, int neighbor_size) {
        if (candidate_size >= size_bound || neighbor_size >= size_bound) return nullptr;
        int pair = (diagonal ? size_bound : candidate_size)*size_bound + neighbor_size;
        return small_ratios.data() + pair*edge_bound*tie_bound;
    }

    bool compact_sites = false, same_alpha = true;
    std::vector<int> active_neighbors, prior_class;
    std::vector<double> empty_log_mass, empty_scores;

    // Group empty labels by Dirichlet shape so only exchangeable candidates share weights.
    void prepare_empty_classes(int groups) {
        if (!prior_class.empty()) return;
        prior_class.resize(groups);
        std::map<double,int> classes;
        for (int g=0; g<groups; ++g) {
            const auto entry = classes.emplace(alpha[g],static_cast<int>(classes.size()));
            prior_class[g] = entry.first->second;
            if (entry.second) empty_log_mass.push_back(std::log(alpha[g]));
        }
        empty_scores.resize(classes.size());
    }

    // Use a gamma grid when the graph or number of sweeps can amortize its setup.
    static bool uses_gamma_grid(int n, int sweeps) {
        return sweeps && (n>=1024 || (n>=64 && sweeps>=32));
    }

    // Prepare the normalizer, prior terms and lookup tables for collapsed joint scoring.
    JointScore(const NumericVector& alpha, double a0, const Network& net, int collapsed_sweeps=0)
        : alpha(alpha), reciprocal(net.reciprocal && net.observed_arcs()<=(UINT64_C(1)<<53)),
          a0(a0), log_beta_prior(R::lbeta(a0,a0)),
          normalizer(-Counts::rising(sum(alpha),net.n)),
          table(net.tables_for(a0,uses_gamma_grid(net.n,collapsed_sweeps))),
          beta_cache(table->values), beta_rows(table->rows),
          gamma_capacity(net.n >= 1024 ? large_gamma_capacity : 8192),
          pair_slots(direction_slots * (net.directed ? 2 : 1)),
          gamma_grid(table->gamma->grid), tie_terms(table->gamma->ties), nodes(net.n) {
        if (collapsed_sweeps) {
            size_t K = alpha.size();
            direct_small_blocks = K>=8 && size_t(net.n)<=32*K;
            if (K>=12) same_alpha = std::all_of(alpha.begin()+1,alpha.end(),
                                                [&](double value){ return value==alpha[0]; });
            // Mid-sized networks also revisit the same log-gamma arguments.
            // Delay their table until enough lookups justify building it.
            // A short chain can inherit a grid built by a longer chain.
            // Its indexing always follows the prior's fractional part.
            prior_fraction = a0 - std::floor(a0);
            double_prior_fraction = 2*a0 - std::floor(2*a0);
            grid_stride = prior_fraction == 0. ? 1 : 2;
            if (uses_gamma_grid(net.n,collapsed_sweeps)) {
                const double largest = double(net.n)*(net.n-1) + 2*a0;
                // Cap the medium-network table at 8 MiB per chain.
                const size_t capacity = net.n >= 1024 ? grid_capacity : 1024u*1024;
                grid_limit = static_cast<size_t>(std::min(double(capacity), (largest+1)*grid_stride));
                if (a0*grid_stride < grid_limit) {
                    // Start with on-demand lookups. Only build a dense table for
                    // a chain that repeatedly asks for values within its range.
                    lookups_until_grid = (grid_limit+7)/8;
                    if (net.n < 1024) lookups_until_grid = std::min<size_t>(1024,lookups_until_grid);
                }
            }
            if (net.n>=64 && K>=4 && K<=64) {
                const size_t limit = K*(net.directed ? 1 : 2);
                if (net.arcs<=limit) {
                    complete_blocks = net.stores_missing;
                    uniform_bound = std::min(net.n,256);
                    uniform_ratios.assign((uniform_bound+1)*uniform_bound,NA_REAL);
                }
            }
            size_t pairs = std::min(K*K, prediction_capacity / pair_slots);
            // Amortize table construction over the chain.
            // Beyond 320 vertices keep a bounded grid for fits with many small
            // clusters. Preserve the column cache for larger blocks where it fits.
            const size_t vertices_per_group = net.n<=320 || K>64 ? 24 : 8;
            const bool use_rows = collapsed_sweeps >= 64 &&
                K >= 3 && K <= 128 && !net.stores_missing && uniform_ratios.empty() &&
                (net.n < 64 || (net.n <= 2048 && K >= 6 && size_t(net.n) <= vertices_per_group*K));
            if (use_rows) {
                // The final size index is reserved for out-of-range sizes.
                row_stride = net.n<=320 ? net.n+1 : 65;
                occupied_labels.resize(K);
            } else if (net.n < 64 && K >= 3) {
                small_ratios.assign((size_bound+1)*size_bound*edge_bound*tie_bound, NA_REAL);
                occupied_labels.resize(K);
            }
            update_grid_bound();
            predictions.resize(pairs * pair_slots);
            denominators.resize(pairs * pair_slots / hit_slots);
        }
        size_limit = std::min(net.n,64);
        size_terms.resize(size_t(alpha.size())*(size_limit+1));
        const int mass_stride = row_stride ? row_stride : size_limit+1;
        if (!occupied_labels.empty()) log_masses.resize(size_t(alpha.size())*mass_stride);
        for (int g=0; g<alpha.size(); ++g) {
            const size_t row = size_t(g)*(size_limit+1);
            if (g && alpha[g]==alpha[g-1]) {
                std::copy_n(size_terms.data()+row-(size_limit+1),size_limit+1,size_terms.data()+row);
                if (!log_masses.empty())
                    std::copy_n(log_masses.data()+size_t(g-1)*mass_stride,mass_stride,
                                log_masses.data()+size_t(g)*mass_stride);
                continue;
            }
            int m = 1;
            for (; m<=size_limit && (m<=Counts::short_sum_limit || alpha[g]>=1e5*m); ++m)
                size_terms[row+m] = size_terms[row+m-1]+std::log(alpha[g]+(m-1));
            if (m<=size_limit) {
                const double base = std::lgamma(alpha[g]);
                for (; m<=size_limit; ++m) size_terms[row+m] = std::lgamma(alpha[g]+m)-base;
            }
            if (!log_masses.empty()) {
                for (int m=0; m<mass_stride; ++m)
                    log_masses[size_t(g)*mass_stride+m] = std::log(m + alpha[g]);
            }
        }
        double possible = double(net.n)*(net.n-1)/(net.directed ? 1 : 2);
        if (a0>=1e5) {
            beta_logs.setup(a0,possible);
            double_beta_logs.setup(2*a0,possible);
        }
        cache_limit = static_cast<int>(std::min(possible, double(max_cached_dyads)));
        if (beta_cache.empty()) beta_cache.assign((cache_limit+1)*(cache_limit+2)/2, NA_REAL);
        beta_cache[0] = 0.; // The log integral for a block with no dyads.
        if (row_stride && !table->prepared) {
            prepare_beta_rows(net);
            table->prepared = true;
        }
    }

    struct BetaEntry { double total = 0., edges = 0., value = 0.; };
    std::vector<BetaEntry> large_blocks;
    unsigned large_calls = 0;

    // Evaluate a block's log integrated likelihood under its symmetric beta prior.
    double evaluate_block(double total, double e) {
        double value;
        if (a0 > 1e5 * total && total <= INT_MAX)
            value = beta_logs.prefix.sum(a0,int(e)) + beta_logs.prefix.sum(a0,int(total-e)) -
                    double_beta_logs.prefix.sum(2*a0,int(total));
        else value = R::lbeta(a0+e,a0+(total-e)) - log_beta_prior;
        return value;
    }

    // Return the integrated block term, memoizing repeated small edge and dyad counts.
    double block(double total, double e) {
        if (total == 0.) return 0.;
        if (total <= cache_limit) {
            const int t = static_cast<int>(total);
            double& value = beta_cache[t*(t+1)/2+static_cast<int>(e)];
            if (std::isnan(value)) value = evaluate_block(total,e);
            return value;
        }
        // Large blocks often revisit the same dyad and edge counts. Delay
        // allocating the table on short scoring calls. Collisions only evict.
        constexpr unsigned bits = 12;
        constexpr size_t capacity = size_t(1) << bits;
        if (large_blocks.empty()) {
            if (++large_calls < 64) return evaluate_block(total,e);
            large_blocks.resize(capacity);
        }
        const auto key = static_cast<std::uint64_t>(total)*UINT64_C(0xb5ad4eceda1ce2a9) +
                         static_cast<std::uint64_t>(e)*UINT64_C(0x9e3779b97f4a7c15);
        BetaEntry& entry = large_blocks[key >> (64-bits)];
        if (entry.total!=total || entry.edges!=e)
            entry = {total,e,evaluate_block(total,e)};
        return entry.value;
    }

    struct GammaEntry {
        double argument = 0., value = 0.;
    };
    std::vector<GammaEntry> gamma_cache;
    static constexpr size_t grid_capacity = 4u*1024*1024; // 32 MiB of doubles
    size_t grid_limit = 0, lookups_until_grid = 0;
    int grid_stride = 1;
    double prior_fraction = 0., double_prior_fraction = 0., largest_seen = 0.;
    std::vector<double>& gamma_grid;
    // A block count plus a prior shape tends to revisit nearby arguments.
    // Allocate pages on demand, with at most 16 MiB of stored gamma values.
    static constexpr size_t page_size = 512, max_pages = 4096;
    static constexpr size_t cached_edge_counts = 16384;
    struct GammaPage {
        double fraction = 0.;
        std::unique_ptr<double[]> values;
    };
    std::vector<GammaPage> gamma_pages;
    std::vector<double>& tie_terms;

    // Evaluate a log rising factorial using cached gamma endpoints when available.
    double cached_rising(double x, std::int64_t m, bool denominator=false) {
        return Counts::rising(x, m, [this,denominator](double upper, double lower) {
            // With an integer beta shape both endpoints are positive integers.
            // If the upper endpoint fits, both exact lgamma values are in the table.
            if (prior_fraction == 0. && upper < gamma_grid.size())
                return gamma_grid[static_cast<size_t>(upper)] - gamma_grid[static_cast<size_t>(lower)];
            if (grid_stride==2 && double_prior_fraction==0. && 2.*upper<gamma_grid.size()) {
                // A half-integer beta shape puts both endpoints on the same half-step grid.
                return gamma_grid[static_cast<size_t>(2.*upper)] - gamma_grid[static_cast<size_t>(2.*lower)];
            }
            if (double_prior_fraction!=0. && upper<gamma_grid.size()/2) {
                // Adding the increment can round the fractional part differently
                // across a power of two. Use the paired entries only on exact agreement.
                const size_t high = static_cast<size_t>(upper), low = static_cast<size_t>(lower);
                const double fraction = denominator ? double_prior_fraction : prior_fraction;
                if (double(high)+fraction==upper && double(low)+fraction==lower)
                    return gamma_grid[2*high+denominator] - gamma_grid[2*low+denominator];
            }
            return cached_lgamma(upper) - cached_lgamma(lower);
        });
    }

    // Reuse the same rising-factorial term for edge and nonedge counts under a symmetric prior.
    double tie_term(double count, std::int64_t added) {
        if (added == 0) return 0.;
        // The symmetric beta prior gives present and absent edges the same
        // rising factorial for identical counts. Cache its ordered sum once.
        if (added <= Counts::short_sum_limit && count < tie_terms.size() / Counts::short_sum_limit) {
            double& value = tie_terms[static_cast<size_t>(count)*Counts::short_sum_limit + (added-1)];
            if (value == 0.) value = cached_rising(a0+count,added);
            return value;
        }
        return cached_rising(a0+count,added);
    }

    size_t out_of_range = 0, requested_slots = 0, growth_interval = 1024;

    // Integer and half-integer beta shapes put every endpoint on one grid.
    // Store its exclusive bound in argument units, including for a warm chain.
    double aligned_grid_bound = 0.;
    // Record the largest aligned argument currently represented by the gamma grid.
    void update_grid_bound() {
        if (double_prior_fraction==0. && a0<1e5 && !gamma_grid.empty())
            aligned_grid_bound = double(gamma_grid.size()-1)/grid_stride;
    }

    // Append missing log gamma values without reevaluating prior grid entries.
    void extend_gamma_grid(size_t stop) {
        const size_t start = gamma_grid.size();
        if (stop>gamma_grid.capacity())
            gamma_grid.reserve(std::min(grid_limit,std::max(stop,2*gamma_grid.capacity())));
        gamma_grid.resize(stop);
        update_grid_bound();
        if (double_prior_fraction == 0.) {
            for (size_t j=std::max<size_t>(1,start); j<stop; ++j)
                gamma_grid[j] = std::lgamma(double(j)/grid_stride);
        } else {
            // Complete the last pair first if the previous extent was odd.
            for (size_t j=start/2; j<stop/2; ++j) {
                gamma_grid[2*j]   = std::lgamma(double(j)+prior_fraction);
                gamma_grid[2*j+1] = std::lgamma(double(j)+double_prior_fraction);
            }
        }
        // Publish on growth. Calls that only score allocations cannot evict this grid.
        // Each live graph keeps its own reference across nested callbacks.
        GammaTerms::recent() = table->gamma;
    }

    // Size the initial contiguous gamma grid from the largest argument encountered.
    void fill_gamma_grid() {
        std::vector<GammaPage>().swap(gamma_pages);
        const double extent = (std::floor((nodes>=1024 ? 1.25 : 2.)*largest_seen)+2)*grid_stride;
        extend_gamma_grid(static_cast<size_t>(std::min(double(grid_limit),extent)));
    }

    // Track misses beyond the current grid to decide whether expansion is worthwhile.
    void observe_gamma_miss(std::uint64_t index) {
        if (gamma_grid.empty() || gamma_grid.size()>=grid_limit || index>=grid_limit) return;
        const size_t needed = (size_t(index)+1)*grid_stride;
        if (needed<=gamma_grid.size() || needed>grid_limit) return;
        // A chain can leave the range learned during initialization. Expand only
        // after repeated queries justify filling the gap, within the original cap.
        requested_slots = std::max(requested_slots,needed);
        if (++out_of_range<std::max(growth_interval,(requested_slots-gamma_grid.size())/8)) return;
        const size_t end = std::min(grid_limit,requested_slots+requested_slots/4+2);
        extend_gamma_grid(end);
        out_of_range = requested_slots = 0;
        growth_interval = std::max<size_t>(1024,end/8);
    }

    // Look up a log gamma value on the grid or evaluate it on demand.
    double cached_lgamma(double x) {
        // Called only for positive arguments below 100001 times the number
        // of added dyads, which is at most twice the number of vertices.
        const std::uint64_t index = static_cast<std::uint64_t>(x);
        if (!gamma_grid.empty()) {
            if (double_prior_fraction == 0.) {
                const auto slot = static_cast<std::uint64_t>(x*grid_stride);
                if (slot < gamma_grid.size()) return gamma_grid[slot];
            } else if (index < gamma_grid.size()/2) {
                // Addition can round differently across a power of two. Use
                // a tabulated value only for the exact double passed by rising().
                if (double(index)+prior_fraction == x) return gamma_grid[2*index];
                if (double(index)+double_prior_fraction == x) return gamma_grid[2*index+1];
            }
        } else if (lookups_until_grid && x*grid_stride < grid_limit) {
            largest_seen = std::max(largest_seen,x);
            if (--lookups_until_grid == 0) fill_gamma_grid();
        }
        observe_gamma_miss(index);
        const std::uint64_t page_index = index / page_size;
        if (page_index < gamma_pages.size()) {
            GammaPage& page = gamma_pages[page_index];
            const double fraction = x - double(index);
            if (!page.values) {
                page.values.reset(new double[page_size]());
                page.fraction = fraction;
            }
            // The slot identifies the integer part. Check the fractional
            // part as well: a0 and 2*a0 may lie on different grids.
            if (page.fraction == fraction) {
                double& value = page.values[index % page_size];
                if (value == 0.) value = std::lgamma(x);
                return value;
            }
        }
        GammaEntry& entry = gamma_cache[index & (gamma_capacity-1)];
        if (entry.argument != x) entry = {x, std::lgamma(x)};
        return entry.value;
    }

    // Choose the candidate row and size-parity bank for a block prediction.
    size_t prediction_row(int candidate, int groups, int size) const {
        return size_t(candidate)*groups*pair_slots + 2*hit_slots*(size%2);
    }

    // Locate the neighboring cluster's entries within the candidate row.
    size_t prediction_bucket(size_t row, int neighbor, int size) const {
        return row + size_t(neighbor)*pair_slots + hit_slots*(size%2);
    }

    // Compute a block's log predictive ratio from numerator and denominator rising factorials.
    template<bool Concentrated>
    double prediction_ratio(Denominator& denominator, std::uint64_t sizes, double total, double e,
                            double extra, std::int64_t hits) {
        auto rising = [&](PriorLogs& logs, double x, std::int64_t m, bool is_denominator=false) {
            if (Concentrated && (m<=Counts::short_sum_limit || x>=1e5*m)) return logs.sum(x,m);
            return cached_rising(x,m,is_denominator);
        };
        // The denominator depends on sizes alone and is shared by both directions.
        if (denominator.sizes!=sizes)
            denominator = {sizes,rising(double_beta_logs,2*a0+total,static_cast<std::int64_t>(extra),true)};
        const double observed = Concentrated ? rising(beta_logs,a0+e,hits) : tie_term(e,hits);
        const double failures = Concentrated ?
            rising(beta_logs,a0+(total-e),static_cast<std::int64_t>(extra-hits)) :
            tie_term(total-e,static_cast<std::int64_t>(extra-hits));
        return observed + failures - denominator.value;
    }

    // Select a stable evaluation of the change in block log mass when adding a vertex.
    double evaluate_prediction(Denominator& denominator,std::uint64_t sizes,double total,double e,
                               double extra,std::int64_t hits) {
        double value;
        if (total + extra <= cache_limit) {
            value = block(total + extra, e + hits) - block(total, e);
        } else {
            if (gamma_cache.empty()) {
                gamma_cache.resize(gamma_capacity);
                if (gamma_capacity == large_gamma_capacity && gamma_grid.empty()) gamma_pages.resize(max_pages);
                if (grid_limit && a0 < 1e5 && tie_terms.empty()) {
                    const size_t rows = nodes >= 1024 ? cached_edge_counts : 8192;
                    tie_terms.resize(rows * Counts::short_sum_limit);
                }
            }
            value = a0>=1e5 ? prediction_ratio<true>(denominator,sizes,total,e,extra,hits) :
                              prediction_ratio<false>(denominator,sizes,total,e,extra,hits);
        }
        return value;
    }

    // With many small blocks, two triangular-table reads cost less than
    // probing and populating a prediction cache keyed by cluster labels.
    double small_prediction(int before, int e, int after, int combined) {
        const double difference = beta_cache[after*(after+1)/2+combined] -
                                  beta_cache[before*(before+1)/2+e];
        if (!std::isnan(difference)) return difference;
        return block(after,combined) - block(before,e);
    }

    // Try the large-count gamma grid, returning false when it cannot supply the needed terms.
    template<bool ShortFailures>
    bool large_grid_prediction(double total, double edges, double extra, std::int64_t hits,
                               double failures, double& value) {
        const double base = 2*a0+total;
        const double upper = base+extra;
        // Use the ordinary rising-factorial stability test for the numerator
        // and denominator. base bounds either starting count and extra >= long_count.
        const double long_count = ShortFailures ? hits : failures;
        if (long_count<=Counts::short_sum_limit ||
            base>=1e5*long_count || a0>=1e5 || upper*grid_stride+1>=gamma_grid.size() ||
            gamma_cache.empty()) return false;
        const double start = a0+(ShortFailures ? edges : total-edges);
        double long_term, denominator;
        if (double_prior_fraction==0.) {
            // Integer and half-integer arguments lie exactly on this grid.
            const size_t d = static_cast<size_t>(base*grid_stride);
            const size_t low = static_cast<size_t>(start*grid_stride);
            denominator = gamma_grid[d+static_cast<size_t>(extra)*grid_stride] - gamma_grid[d];
            long_term = gamma_grid[low+static_cast<size_t>(long_count)*grid_stride] - gamma_grid[low];
            if (!ShortFailures && hits>Counts::short_sum_limit && a0+edges<1e5*hits) {
                // On an integer or half-integer grid the denominator index
                // is the sum of the present- and absent-edge indices.
                const size_t present = d-low;
                const size_t after = present+static_cast<size_t>(hits)*grid_stride;
                value = (gamma_grid[after]-gamma_grid[present])+long_term-denominator;
                return true;
            }
        } else {
            // A fractional part can round differently across a power of two.
            // Match the exact doubles at both ends before using either pair.
            const size_t d = static_cast<size_t>(base), high = static_cast<size_t>(upper);
            const size_t low = static_cast<size_t>(start), end = static_cast<size_t>(start+long_count);
            if (double(d)+double_prior_fraction!=base || double(high)+double_prior_fraction!=upper ||
                double(low)+prior_fraction!=start || double(end)+prior_fraction!=start+long_count)
                return false;
            denominator = gamma_grid[2*high+1] - gamma_grid[2*d+1];
            long_term = gamma_grid[2*end] - gamma_grid[2*low];
            // The denominator bounds both numerator endpoints. For a long
            // present-edge term, check its two rounded arguments as above.
            if (!ShortFailures && hits>Counts::short_sum_limit && a0+edges<1e5*hits) {
                const double observed = a0+edges;
                const size_t first = static_cast<size_t>(observed);
                const size_t last = static_cast<size_t>(observed+hits);
                if (double(first)+prior_fraction==observed && double(last)+prior_fraction==observed+hits) {
                    value = (gamma_grid[2*last]-gamma_grid[2*first])+long_term-denominator;
                    return true;
                }
            }
        }
        // Add the observed term first, even when it came from the grid.
        if (ShortFailures)
            value = long_term + tie_term(total-edges,static_cast<std::int64_t>(failures)) - denominator;
        else
            value = tie_term(edges,hits) + long_term - denominator;
        return true;
    }

    // Use the beta integrals directly for small blocks. For large blocks read
    // both gamma differences from the existing grid only when all endpoints
    // fit and both satisfy the same stability test as Counts::rising.
    bool grid_prediction(double total, double edges, double extra, std::int64_t hits, double& value) {
        if (total+extra<=cache_limit) {
            if (!direct_small_blocks) return false;
            value = small_prediction(static_cast<int>(total),static_cast<int>(edges),
                                     static_cast<int>(total+extra),static_cast<int>(edges+hits));
            return true;
        }
        const double failures = extra-hits;
        if (failures<=Counts::short_sum_limit)
            return large_grid_prediction<true>(total,edges,extra,hits,failures,value);
        return large_grid_prediction<false>(total,edges,extra,hits,failures,value);
    }

    // Ratio of beta integrals when the candidate vertex adds ties to a block.
    template<bool UseAligned=true>
    double predictive(size_t base, size_t direction, std::uint64_t sizes, double total,
                      double e, double extra, std::int64_t hits) {
        const double denominator_base = 2*a0+total;
        const double failures = extra-hits;
        if (UseAligned && denominator_base+extra < aligned_grid_bound && total+extra > cache_limit &&
            failures > Counts::short_sum_limit && denominator_base < 1e5*failures) {
            // The beta denominator is the sum of its two shape arguments.
            // Subtract the present-edge index to obtain the absent-edge index
            // exactly, both before and after the move. The grid bounds all
            // indices by grid_capacity. Keep the reference subtraction order.
            const unsigned before = static_cast<unsigned>(denominator_base*grid_stride);
            const unsigned after = before+static_cast<unsigned>(extra)*grid_stride;
            const unsigned present = static_cast<unsigned>((a0+e)*grid_stride);
            const unsigned present_after = present+static_cast<unsigned>(hits)*grid_stride;
            const double denominator = gamma_grid[after]-gamma_grid[before];
            const double absent = gamma_grid[after-present_after]-gamma_grid[before-present];
            const double observed = hits > Counts::short_sum_limit && a0+e < 1e5*hits ?
                gamma_grid[present_after]-gamma_grid[present] : tie_term(e,hits);
            return observed+absent-denominator;
        }
        double ratio;
        if (grid_prediction(total,e,extra,hits,ratio)) return ratio;
        const size_t bucket = base + direction*direction_slots;
        size_t key = bucket + static_cast<size_t>(hits) % hit_slots;
        Prediction& saved = predictions[key % prediction_capacity];
        // A loop-free graph with n <= INT_MAX has at most n*(n-1) arcs.
        // Every stored edge count and incident tie count fits in uint64_t.
        const PredictionKey counts{sizes, static_cast<std::uint64_t>(hits), static_cast<std::uint64_t>(e)};
        // Compare all three integer fields together on this frequently visited path.
        if (std::memcmp(saved.counts.data(),counts.data(),counts.size()*sizeof(counts[0])) == 0)
            return saved.value;
        auto& denominator = denominators[(base % prediction_capacity) / hit_slots];
        const double value = evaluate_prediction(denominator,sizes,total,e,extra,hits);
        saved = {counts, value};
        return value;
    }

    struct Geometry {
        size_t bucket;
        std::uint64_t sizes;
        double dyads, added;
    };

    // Describe the current dyads and the additional dyads induced by the candidate move.
    template<bool Directed, bool Diagonal=false>
    Geometry geometry(const Counts& c, int g, int h) const {
        const int m = c.size[g], n = c.size[h];
        const size_t bucket = prediction_bucket(prediction_row(g,c.groups,m),h,n);
        const std::uint64_t sizes = (std::uint64_t(m)<<32) | (std::uint64_t(Diagonal)<<31) | std::uint32_t(n);
        const double total = Diagonal ? double(n)*(n-1)/(Directed ? 1 : 2) : double(m)*n;
        return {bucket,sizes,total,Directed && Diagonal ? 2.*n : double(n)};
    }

    // Evaluate a directed or undirected block prediction from its precomputed geometry.
    template<bool UseAligned=true>
    double predictive(const Geometry& block, int direction, double edges, std::int64_t ties) {
        return predictive<UseAligned>(block.bucket,direction,block.sizes,block.dyads,edges,block.added,ties);
    }

    // Removing one vertex leaves n-1 labels split across the two clusters.
    // The neighbor cluster size therefore fixes both block geometry terms.
    struct BinaryShape {
        Denominator denominator{};
        double total = 0., extra = 0.;
    };
    std::vector<BinaryShape> shapes;
    std::vector<double> binary_masses;
    // Precompute the two-cluster block dimensions for each possible cluster size.
    void prepare_binary(bool directed) {
        shapes.resize(2*nodes);
        for (int h=0;h<nodes;++h) {
            shapes[2*h].total = double(nodes-1-h)*h;
            shapes[2*h].extra = h;
            shapes[2*h+1].total = double(h)*(h-1)/(directed ? 1 : 2);
            shapes[2*h+1].extra = directed ? 2.*h : h;
        }
        binary_masses.resize(2*nodes);
        for (int m=0;m<nodes;++m) for (int g=0;g<2;++g)
            binary_masses[2*m+g] = std::log(m+alpha[g]);
        // A bounded table is worthwhile only where exact edge counts recur.
        if (nodes<=256 && table->binary_ratios.empty())
            table->binary_ratios.resize(2*std::min(nodes,32));
    }

    // Reuse the binary block prediction for the same size, edge count and incident ties.
    double binary_ratio(int size, bool diagonal, int edges, int ties) {
        const int index = 2*size+diagonal;
        auto& shape = shapes[index];
        auto evaluate = [&]() {
            double ratio;
            if (grid_prediction(shape.total,edges,shape.extra,ties,ratio)) return ratio;
            return evaluate_prediction(shape.denominator,index+1,shape.total,edges,shape.extra,ties);
        };
        if (table->binary_ratios.empty()) return evaluate();
        auto& row = table->binary_ratios[2*(size%32)+diagonal];
        if (row.empty()) row.resize(1024);
        // Full integer counts distinguish collisions. The table belongs to
        // one network and beta prior and the row distinguishes diagonal blocks.
        const auto key = (std::uint64_t(edges)<<32) | (std::uint64_t(size)<<16) | unsigned(ties);
        auto& slot = row[((std::uint32_t(edges)<<5)+std::uint32_t(ties)) & 1023u];
        if (slot.key!=key) slot = {key,evaluate()};
        return slot.value;
    }

    // Evaluate the two candidate log weights from leave-one-out counts.
    template<bool Directed>
    void binary_weights(const Counts& c,int old,const int* hits,const int* received,std::vector<double>& prob) {
        const int in0 = Directed ? received[0] : 0, in1 = Directed ? received[1] : 0;
        // Form leave-one-out counts locally and preserve the original order of log terms.
        const int e00 = int(c.edges(0,0)) - (old==0 ? hits[0]+in0 : 0);
        const int e11 = int(c.edges(1,1)) - (old==1 ? hits[1]+in1 : 0);
        const int e01 = int(c.edges(0,1)) - (old==0 ? hits[1] : (Directed ? in0 : hits[0]));
        const int e10 = Directed ? int(c.edges(1,0))-(old==0 ? in1 : hits[0]) : e01;
        double a = binary_masses[2*c.size[0]], b = binary_masses[2*c.size[1]+1];
        if (c.size[0]) {
            a += binary_ratio(c.size[0],true,e00,hits[0]+in0);
            const double between = binary_ratio(c.size[0],false,e10,hits[0]);
            b += between;
            if (Directed) b += reciprocal ? between : binary_ratio(c.size[0],false,e01,in0);
        }
        if (c.size[1]) {
            const double between = binary_ratio(c.size[1],false,e01,hits[1]);
            a += between;
            if (Directed) a += reciprocal ? between : binary_ratio(c.size[1],false,e10,in1);
            b += binary_ratio(c.size[1],true,e11,hits[1]+in1);
        }
        prob[0] = a; prob[1] = b;
    }

    // Compute the predictive term for adding the first vertex to an empty cluster.
    template<bool Directed>
    double empty_prediction(const Counts& c,int g,int h,int direction,int ties) {
        // The before-block has no dyads. Its log beta-integral is exactly zero.
        if (c.size[h]<=cache_limit) return block(c.size[h],ties);
        return predictive(geometry<Directed>(c,g,h),direction,0.,ties);
    }

    // With no members, a candidate has zero existing dyads and edges
    // against every occupied cluster. Their likelihood increments are shared.
    // Start from each distinct prior and add those increments in scan order.
    template<bool Directed>
    void fill_empty_weights(const Counts& c,const int* labels,int occupied,
                            const int* hits,const int* received,std::vector<double>& prob) {
        const int first = std::find(c.size.begin(),c.size.end(),0)-c.size.begin();
        if (first==static_cast<int>(c.groups)) return;
        prepare_empty_classes(c.groups);
        std::copy(empty_log_mass.begin(),empty_log_mass.end(),empty_scores.begin());
        for (int j=0; j<occupied; ++j) {
            const int h = labels[j];
            const double outgoing = empty_prediction<Directed>(c,first,h,0,hits[h]);
            const double incoming = Directed ? (reciprocal ? outgoing : empty_prediction<true>(c,first,h,1,received[h])) : 0.;
            for (double& lp : empty_scores) {
                lp += outgoing;
                if (Directed) lp += incoming;
            }
        }
        for (int g=first; g<c.groups; ++g)
            if (!c.size[g]) prob[g] = empty_scores[prior_class[g]];
    }

    int row_stride = 0;

    // Each pair of sizes identifies the rows before and after adding one
    // vertex. Diagonal blocks occupy the final row of pairs.
    void prepare_beta_rows(const Network& net) {
        beta_rows.resize(size_t(row_stride)*(row_stride+1));
        std::vector<bool> filled(cache_limit+1);
        const int observed = net.arcs/(net.directed ? 1 : 2);
        const int possible = net.n*(net.n-1)/(net.directed ? 1 : 2);
        const int minority = std::min(observed,possible-observed);
        auto row = [&](int total) {
            if (!filled[total]) {
                // lbeta orders its arguments; the direct-sum branch adds the
                // same two numerator terms in either order. The smaller of the
                // two block counts cannot exceed the graph's minority count.
                const int offset = total*(total+1)/2;
                for (int e=0; e<=std::min(total/2,minority); ++e)
                    beta_cache[offset+total-e] = block(total,e);
                filled[total] = true;
            }
            return beta_cache.data() + total*(total+1)/2;
        };
        auto prepare = [&](int candidate, int neighbor, int total, int added) {
            if (total+added <= cache_limit)
                beta_rows[candidate*row_stride+neighbor] = {row(total),row(total+added)};
        };
        const int limit = row_stride-1;
        for (int n=1; n<limit; ++n) {
            prepare(row_stride,n,n*(n-1)/(net.directed ? 1 : 2),net.directed ? 2*n : n);
            for (int m=0; m<limit && m+n<net.n && (m+1)*n<=cache_limit; ++m) prepare(m,n,m*n,n);
        }
    }

    // Accumulate the beta predictive contributions across the neighboring clusters.
    template<bool Directed, bool AllCached, bool Oversize=false, bool Reciprocal=false>
    void sum_beta_rows(const Counts& c, const int* hits, const int* received,
                       std::vector<double>& prob, int occupied) {
        int empty = -1;
        const bool compact = !same_alpha && size_t(occupied)*3<=c.groups*2;
        if (compact) fill_empty_weights<Directed>(c,occupied_labels.data(),occupied,hits,received,prob);
        const BetaRows* diagonal = beta_rows.data()+row_stride*row_stride;
        for (int g=0; g<c.groups; ++g) {
            const int m = c.size[g];
            if (!m) {
                if (compact) continue;
                if (empty>=0 && alpha[g]==alpha[empty]) {
                    prob[g] = prob[empty];
                    continue;
                }
                empty = g;
            }
            const int candidate_index = Oversize ? std::min(m,row_stride-1) : m;
            double lp = (!Oversize || m==candidate_index) ? log_masses[size_t(g)*row_stride+m] : std::log(m+alpha[g]);
            const BetaRows* between = beta_rows.data()+candidate_index*row_stride;
            for (int j=0; j<occupied; ++j) {
                const int h = occupied_labels[j];
                const int neighbor_index = Oversize ? std::min(c.size[h],row_stride-1) : c.size[h];
                const BetaRows& rows = (g==h ? diagonal : between)[neighbor_index];
                const int edges = Directed ? int(c.edges(g,h)) : int(c.edges(std::min(g,h),std::max(g,h)));
                const int ties = hits[h] + (Directed && g==h ? received[h] : 0);
                if (AllCached || rows.before) {
                    const double term = rows.after[edges+ties] - rows.before[edges];
                    lp += term;
                    if (Reciprocal && g!=h) lp += term;
                    else if (Directed && g!=h) {
                        const int reverse = int(c.edges(h,g));
                        lp += rows.after[reverse+received[h]] - rows.before[reverse];
                    }
                } else if (g==h) {
                    lp += predictive(geometry<Directed,true>(c,g,h),0,edges,ties);
                } else {
                    const auto shape = geometry<Directed>(c,g,h);
                    const double term = predictive(shape,0,edges,ties);
                    lp += term;
                    if (Reciprocal) lp += term;
                    else if (Directed) lp += predictive(shape,1,c.edges(h,g),received[h]);
                }
            }
            prob[g] = lp;
        }
    }

    // Select a row-cache strategy using the sizes of the occupied clusters.
    template<bool Directed, bool Reciprocal=false>
    void beta_row_weights(const Counts& c, const int* hits, const int* received,
                          std::vector<double>& prob) {
        int occupied = 0, largest = 0;
        for (int h=0; h<c.groups; ++h) {
            if (c.size[h]) {
                occupied_labels[occupied++] = h;
                largest = std::max(largest,c.size[h]);
            }
        }
        // After adding a vertex, the two distinct cluster sizes sum to at
        // most N. Their product is also bounded by largest*(largest+1).
        const int product = largest*(largest+1);
        const int between = std::min(product,nodes*nodes/4);
        const int within = product/(Directed ? 1 : 2);
        if (std::max(between,within) <= cache_limit)
            sum_beta_rows<Directed,true,false,Reciprocal>(c,hits,received,prob,occupied);
        else if (largest>=row_stride)
            sum_beta_rows<Directed,false,true,Reciprocal>(c,hits,received,prob,occupied);
        else
            sum_beta_rows<Directed,false,false,Reciprocal>(c,hits,received,prob,occupied);
    }

    PriorLogs beta_logs, double_beta_logs;
    std::map<double,RisingPrefix> size_prefixes;
    const int nodes;

    // Evaluate the integrated Dirichlet size term for a large cluster or concentrated prior.
    double large_size_term(double shape, int size) {
        if (shape<1e5*size) return Counts::rising(shape,size);
        auto& prefix = size_prefixes[shape];
        if (prefix.sums.empty()) {
            const size_t budget = std::max<size_t>(1,131072/alpha.size());
            prefix.bound(std::min(double(nodes),shape/1e5),budget);
        }
        return prefix.sum(shape,size);
    }

    std::vector<int> scored_labels;
    // Return the collapsed log joint mass of the graph and labelled allocation.
    double operator()(const Counts& counts, int used=-1) {
        int K = counts.size.size();
        double lp = normalizer;
        for (int g=0; g<K; ++g) {
            int m = counts.size[g];
            lp += m <= size_limit ? size_terms[g*(size_limit+1)+m] : large_size_term(alpha[g],m);
        }
        auto add_block = [&](int g, int h) {
            const double total = counts.dyads(g,h);
            if (total>0.) lp += block(total,counts.edges(g,h));
        };
        // Empty labels have no dyads. Preserve the order of the remaining
        // terms; the sampler already counted the occupied labels for this draw.
        if (K>=12) {
            if (used<0) used = K-static_cast<int>(std::count(counts.size.begin(),counts.size.end(),0));
            if (size_t(used)*2<=size_t(K)) {
                scored_labels.clear();
                for (int g=0; g<K; ++g) if (counts.size[g]) scored_labels.push_back(g);
                for (int i=0; i<used; ++i)
                    for (int j=counts.directed ? 0 : i; j<used; ++j)
                        add_block(scored_labels[i],scored_labels[j]);
                return lp;
            }
        }
        for (int g=0; g<K; ++g) {
            if (!counts.size[g]) continue;
            for (int h=counts.directed ? 0 : g; h<K; ++h) add_block(g,h);
        }
        return lp;
    }
};

// With fixed parameters the site conditionals use the current sizes and
// neighbor labels. Block totals are next needed at the end of the sweep.
struct MissingDyads {
    bool enabled;
    std::vector<std::pair<int,int>> pairs;
    std::vector<unsigned char> incident;

    // Index absent dyads when tracking their endpoints is cheaper than scanning present edges.
    MissingDyads(const Network& net, int K, bool uncollapsed)
        : enabled(uncollapsed && net.stores_missing && net.arcs<=size_t(net.n)/2 &&
                  K>=2 && std::uint64_t(K)*K<=std::uint64_t(net.n)*4) {
        if (!enabled || !net.arcs) return;
        incident.resize(net.n);
        pairs.reserve(net.arcs/(net.directed ? 1 : 2));
        for (int i=0; i<net.n; ++i) {
            for (int j : net.outgoing[i]) {
                if (!net.directed && j>=i) break;
                pairs.emplace_back(i,j);
                incident[i] = incident[j] = 1;
            }
        }
    }

    // Recover block edge counts by subtracting absent dyads from possible dyads.
    void count(Counts& c, const IntegerVector& z) const {
        // Complement storage bounds n to 2^26, so all integer dyad counts
        // and subtractions below are exactly representable in a double.
        const int K = c.size.size();
        for (int h=0; h<K; ++h)
            for (int g=0; g<(c.directed ? K : h+1); ++g) c.edges(g,h) = c.dyads(g,h);
        for (const auto& pair : pairs) {
            const int g = z[pair.first], h = z[pair.second];
            if (c.directed) --c.edges(g,h);
            else --c.edges(std::min(g,h),std::max(g,h));
        }
    }
};

// Reject cluster counts that cannot index a nonempty parameter vector.
void check_K(int K) {
    if (K < 1) stop("K must be positive");
}

// Retry gamma draws that underflow to zero before taking logarithms.
double positive_gamma_draw(double shape) {
    double value;
    do {
        value = R::rgamma(shape,1.);
    } while (value == 0.);
    return value;
}

// Shape augmentation avoids underflow for Gamma shapes smaller than one.
double log_gamma_draw(double shape) {
    if (shape < 1.) return log_gamma_draw(shape+1.) - R::rexp(1.)/shape;
    return std::log(positive_gamma_draw(shape));
}

// Normalize two log gamma draws into stable log edge and nonedge probabilities.
void log_bernoulli_pair(double log_yes, double log_no,
                        double& log_present, double& log_absent) {
    double d = log_yes - log_no;
    double correction = std::log1p(std::exp(-std::abs(d)));
    log_present = std::min(d, 0.) - correction;
    log_absent = std::min(-d, 0.) - correction;
}


// Use the smaller-to-larger ratio so neither the ratio nor the sum of
// the gamma draws can overflow. Tiny shapes stay on the augmented log path.
void draw_log_beta(double a, double b, double& present, double& absent) {
    if (a >= 1.0 && b >= 1.0) {
        double yes = positive_gamma_draw(a);
        double no = positive_gamma_draw(b);
        double ratio = std::min(yes,no) / std::max(yes,no);
        if (ratio >= std::numeric_limits<double>::min()) {
            double larger = -std::log1p(ratio);
            double smaller = std::log(ratio) + larger;
            present = yes >= no ? larger : smaller;
            absent = yes >= no ? smaller : larger;
            return;
        }
        log_bernoulli_pair(std::log(yes),std::log(no),present,absent);
        return;
    }
    double yes = log_gamma_draw(a);
    double no = log_gamma_draw(b);
    log_bernoulli_pair(yes,no,present,absent);
}

// Shift log weights by their maximum, exponentiate in place and return their sum.
double relative_weights(std::vector<double>& prob) {
    if (prob.size()==2) {
        // Shifting a finite maximum by itself gives zero, whose exponential
        // is exactly one. Keep the general normalization for invalid scores.
        const double left = prob[0], right = prob[1];
        if (left>=right && std::isfinite(left)) {
            prob[0] = 1.;
            prob[1] = std::exp(right-left);
            return 1.+prob[1];
        }
        if (right>left && std::isfinite(right)) {
            prob[0] = std::exp(left-right);
            prob[1] = 1.;
            return prob[0]+1.;
        }
    }
    // Shift before exponentiating so the largest relative weight is one.
    double largest = *std::max_element(prob.begin(), prob.end());
    double total = 0;
    // Empty labels with the same prior often share a score. Probe two labels
    // before comparing the others, and add every weight in its original order.
    if (prob.size()>=8 && prob[prob.size()/2]==prob.back()) {
        const double repeated = prob.back();
        const double weight = std::exp(repeated-largest);
        for (double& p : prob) {
            p = p==repeated ? weight : std::exp(p-largest);
            total += p;
        }
    } else {
        for (double& p : prob) {
            p = std::exp(p-largest);
            total += p;
        }
    }
    if (!std::isfinite(total))
        stop("Cannot normalize Gibbs allocation weights at machine precision; check the prior shapes");
    return total;
}

// Allocation totals passed here are finite and positive. R's runif(0,total)
// rejects endpoints (possible with a user-supplied RNG) before scaling.
inline double allocation_uniform(double total=1.) {
    double u;
    do u = unif_rand(); while (u <= 0. || u >= 1.);
    return total*u;
}

// Invert the cumulative weights with a uniform draw already scaled by their total.
int select_label(const double* prob, int K, double u) {
    int g = 0;
    while (g < K-1 && u >= prob[g]) {
        u -= prob[g];
        ++g;
    }
    return g;
}

// Store the first K-1 weights and their full sum for exact replay of label selection.
void save_weights(const std::vector<double>& prob,double total,double* saved) {
    // select_label uses the first K-1 weights and the total.
    std::copy_n(prob.data(),prob.size()-1,saved);
    saved[prob.size()-1] = total;
}

// Draw one categorical label from log weights and optionally retain the selection weights.
int sample_label(std::vector<double>& prob, double* saved=nullptr) {
    const int K = prob.size();
    double total = relative_weights(prob);
    if (saved) save_weights(prob,total,saved);
    double u = allocation_uniform(total);
    return select_label(prob.data(),K,u);
}

// Tabulate the neighbors' current labels in a reusable integer buffer.
void count_neighbors(const NeighborRange& row,const int* labels,std::vector<int>& counts) {
    std::fill(counts.begin(),counts.end(),0);
    for (int j : row) ++counts[labels[j]];
}

// Subtract stored gaps from the number of eligible neighbors in each cluster.
void complement_ties(const std::vector<int>& sizes, int old, const int* missing_out,
                     const int* missing_in, int* out, int* in) {
    for (size_t h=0; h<sizes.size(); ++h) {
        const int others = sizes[h]-(old==static_cast<int>(h));
        out[h] = others-missing_out[h];
        if (in) in[h] = others-missing_in[h];
    }
}

// On dense graphs a sweep can repeatedly visit many neighbors whose labels
// stayed fixed. Maintain the same integer histograms between single-site
// updates while relatively few incident edges need adjustments.
struct NeighborTable {
    const Network& net;
    const int groups;
    // A reciprocal directed graph uses one histogram for both orientations.
    const bool separate;
    size_t entries = 0, changed = 0;
    size_t enable_table_below = 0, disable_table_above = 0;
    bool active = false, first_sweep = true;
    const Network::MaskedVertex* masks = nullptr;
    size_t words = 0;
    // Packed rows hold outgoing neighbors, then incoming neighbors if directed.
    // Each cluster has a membership row in the same vertex order.
    const std::uint64_t* adjacency = nullptr;
    std::vector<std::uint64_t> members;
    std::vector<int> outgoing, incoming, scratch_out, scratch_in;

    // Choose a tie-count representation based on degree, direction and expected update costs.
    NeighborTable(const Network& net, int K, const IntegerVector& labels, bool collapsed)
        : net(net), groups(K), separate(net.directed && !net.reciprocal), scratch_out(K), scratch_in(separate ? K : 0) {
        if (K==1) return; // A vertex's degree is its only neighbor count.
        const size_t directions = separate ? 2 : 1;
        const size_t max_counts = (16u * 1024 * 1024) / sizeof(int);
        if (net.n>=8 && net.n<=64 && K>=2 && K<=32 && (!collapsed || K>2)) {
            if (net.arcs*4 >= size_t(net.n)*K) {
                masks = net.neighbor_masks().data();
                words = 1;
                members.resize(K);
                for (int i=0; i<net.n; ++i) members[labels[i]] |= UINT64_C(1)<<i;
                return;
            }
        }
        if (net.n < 64 || size_t(net.n) > max_counts / directions / K) return;
        entries = net.arcs;
        if (entries * 2 < size_t(net.n)*K) entries = 0;
        const size_t width = (size_t(net.n)+63)/64;
        const size_t max_words = (16u * 1024 * 1024) / sizeof(std::uint64_t);
        // On longer rows, intersections pay off even at one list entry per
        // word examined. Shorter rows need denser neighborhoods to amortize setup.
        const size_t entries_per_word = net.n >= 512 ? 1 : 3;
        if (K > 1 && entries / net.n / width / (K-1) >= entries_per_word &&
            size_t(net.n)*(net.directed ? 2 : 1)+K <= max_words/width)
            words = width;
        entries *= directions;
        enable_table_below = entries/8;
        disable_table_above = entries/4;
        if (words) {
            // Moving a label updates one table entry per incident edge.
            // Compare that work with scanning the packed words for a sweep.
            const size_t scan = scan_cost(directions);
            enable_table_below = std::min(enable_table_below,scan/4);
            disable_table_above = std::min(disable_table_above,scan/2);
        }
        if (words) {
            // Amortize packing on the first dense scan or across later chains.
            // Retain the largest eligible K for subsequent block-count summaries.
            if (K<=8 || net.packed_groups || entries/scan_cost(directions)>=3)
                pack_neighbors(labels.begin());
            net.packed_groups = std::max(net.packed_groups,size_t(K));
        }
        if (K==2 && !words && net.n>=128) {
            // On sparse binary graphs the two counts per vertex are cheap to
            // maintain. Start with the table and reassess at each sweep.
            changed = 0;
            enable_table_below = entries/2;
            disable_table_above = entries-entries/4;
        } else changed = entries;
    }

    // Estimate the number of word intersections needed for a packed scan.
    size_t scan_cost(size_t directions) const {
        return size_t(net.n)*directions*words*(groups-1);
    }

    // Pack adjacency and cluster memberships into matching bit-set layouts.
    void pack_neighbors(const int* z) {
        adjacency = net.packed_rows(words);
        pack_members(z,net.n,groups,words,members);
    }

    // Count a vertex's ties by intersecting its neighbor masks with cluster membership.
    void packed_counts(int i, int* out, int* in) const {
        const auto* row = adjacency+size_t(i)*words;
        intersection_counts(row,net.outgoing[i].size(),members.data(),words,groups,out);
        if (separate)
            intersection_counts(row+size_t(net.n)*words,net.incoming[i].size(),members.data(),words,groups,in);
    }

    // Use recent moves to decide whether maintaining a table is cheaper than rescanning.
    void begin_sweep(const int* z) {
        if (!entries) return;
        if (active && changed > disable_table_above) active = false;
        else if (!active && changed <= enable_table_below) {
            outgoing.assign(size_t(net.n)*groups,0);
            if (separate) incoming.assign(outgoing.size(),0);
            for (int i=0; i<net.n; ++i) {
                size_t row = size_t(i)*groups;
                if (adjacency) {
                    packed_counts(i,outgoing.data()+row,separate ? incoming.data()+row : nullptr);
                    continue;
                }
                for (int j : net.outgoing[i]) ++outgoing[row+z[j]];
                if (separate)
                    for (int j : net.incoming[i]) ++incoming[row+z[j]];
            }
            active = true;
        }
        if (words && !active && !first_sweep && !adjacency) pack_neighbors(z);
        first_sweep = false;
        changed = 0;
    }

    struct Ties { const int* out; const int* in; };

    // Get incident counts for the dyads as stored, which may represent absent edges.
    Ties stored(const int* z, int i) {
        if (groups==1) {
            scratch_out[0] = net.outgoing[i].size();
            if (separate) scratch_in[0] = net.incoming[i].size();
            return {scratch_out.data(),scratch_in.data()};
        }
        if (masks) {
            const auto& row = masks[i];
            int out = row.sends, in = row.receives;
            for (int h=0; h<groups-1; ++h) {
                scratch_out[h] = std::bitset<64>(row.out & members[h]).count();
                out -= scratch_out[h];
                if (separate) {
                    scratch_in[h] = std::bitset<64>(row.in & members[h]).count();
                    in -= scratch_in[h];
                }
            }
            scratch_out[groups-1] = out;
            if (separate) scratch_in[groups-1] = in;
            return {scratch_out.data(),scratch_in.data()};
        }
        if (!active) {
            if (!adjacency) {
                count_neighbors(net.outgoing[i],z,scratch_out);
                if (separate) count_neighbors(net.incoming[i],z,scratch_in);
            } else {
                packed_counts(i,scratch_out.data(),scratch_in.data());
            }
            return {scratch_out.data(),scratch_in.data()};
        }
        const size_t row = size_t(i)*groups;
        return {outgoing.data()+row, separate ? incoming.data()+row : nullptr};
    }

    // Return present outgoing and incoming tie counts, converting complement storage if needed.
    Ties read(const int* z, int i, const std::vector<int>& sizes) {
        const auto ties = stored(z,i);
        if (!net.stores_missing) return net.reciprocal ? Ties{ties.out,ties.out} : ties;
        complement_ties(sizes,z[i],ties.out,ties.in,scratch_out.data(),
                        separate ? scratch_in.data() : nullptr);
        return {scratch_out.data(),net.reciprocal ? scratch_out.data() : scratch_in.data()};
    }

    // Update the membership masks and affected neighbor counts after a label change.
    void moved(int i, int old, int next) {
        if (!members.empty()) {
            const auto bit = std::uint64_t(1) << (i%64);
            members[size_t(old)*words+i/64] &= ~bit;
            members[size_t(next)*words+i/64] |= bit;
        }
        if (!entries) return;
        changed += net.outgoing[i].size();
        if (separate) changed += net.incoming[i].size();
        if (!active) return;
        auto update = [&](const NeighborRange& neighbors, std::vector<int>& counts) {
            for (int j : neighbors) {
                const size_t row = size_t(j)*groups;
                --counts[row+old];
                ++counts[row+next];
            }
        };
        // For i -> j, i is an incoming neighbor of j.
        update(net.outgoing[i],separate ? incoming : outgoing);
        if (separate) update(net.incoming[i],outgoing);
    }
};

// Add or remove all observed edges incident on one vertex. Each undirected
// edge occurs once; a pair of opposite arcs contributes two directed edges.
void move_edges(Counts& c, int g, int sign, const int* hits, const int* received) {
    for (int h=0; h<static_cast<int>(c.size.size()); ++h) {
        if (c.directed) {
            c.edges(g,h) += sign * hits[h];
            c.edges(h,g) += sign * received[h];
        } else {
            c.edges(std::min(g,h),std::max(g,h)) += sign * hits[h];
        }
    }
}

// On a small sparse graph the same integer edge counts can be updated by
// walking just the incident edges. No self-loop can read the moving label.
void move_incident_edges(const Network& net, const int* labels, int vertex,
                         Counts& c, int group, int sign) {
    for (int neighbor : net.outgoing[vertex]) {
        const int h = labels[neighbor];
        if (net.directed) c.edges(group,h) += sign;
        else c.edges(std::min(group,h),std::max(group,h)) += sign;
    }
    if (net.directed) for (int neighbor : net.incoming[vertex])
        c.edges(labels[neighbor],group) += sign;
}

// Each block caches full-allocation and leave-one-out predictions separately.
// A permanent move invalidates both rows and columns touching either cluster.
struct BlockPredictionCache {
    // Keep the frequent low tie counts in the per-block table.
    static constexpr size_t hits_kept = 8;
    const int groups;
    const size_t stride;
    std::vector<double> values;

    // Allocate predictive caches only when their workspace fits the configured budget.
    BlockPredictionCache(int K, bool directed, bool enable)
        : groups(K), stride(2 * hits_kept * (directed ? 2 : 1)) {
        // For small graphs the beta-integral cache already covers most dyads.
        // Bound the extra workspace even when a caller requests many clusters.
        if (enable && K >= 3 && K <= 64)
            values.assign(size_t(K)*K*stride, std::numeric_limits<double>::quiet_NaN());
    }

    // For each neighboring cluster, direction and incident tie count, store
    // the off-diagonal predictions contiguously in candidate-cluster order.
    // A slot collision replaces its tie key and invalidates every candidate.
    // The two column banks together hold at most 2 MiB of doubles per chain.
    static constexpr int column_slots = 16;
    std::vector<std::uint64_t> valid;
    std::vector<int> losses;
    std::vector<int> tie_keys;
    std::vector<double> columns;
    struct Diagonal { std::int64_t ties = -1; double value = 0.; };
    std::vector<Diagonal> diagonals;
    size_t columns_per_group = 0;
    std::vector<std::uint64_t> restore_valid;
    std::vector<double> full_mass, reduced_mass;

    // Keep log(n_g + alpha_g) for the full partition and for removing one
    // vertex. A move changes only two sizes. Empty clusters have no reduced mass.
    std::uint64_t occupied = 0;
    // Initialize occupied labels and the prior masses before and after removing one vertex.
    void start_mass(const Counts& c, const JointScore& score) {
        occupied = 0;
        full_mass.resize(groups);
        reduced_mass.resize(groups);
        for (int g=0; g<groups; ++g) {
            if (c.size[g]) occupied |= UINT64_C(1)<<g;
            full_mass[g] = std::log(c.size[g]+score.alpha[g]);
            if (c.size[g]) reduced_mass[g] = std::log(c.size[g]-1+score.alpha[g]);
        }
    }

    // Refresh the two affected prior masses and occupancy bits after a move.
    void moved_mass(const Counts& c, const JointScore& score, int old, int next) {
        if (!c.size[old]) occupied &= ~(UINT64_C(1)<<old);
        occupied |= UINT64_C(1)<<next;
        full_mass[old] = reduced_mass[old];
        if (c.size[old]) reduced_mass[old] = std::log(c.size[old]-1+score.alpha[old]);
        reduced_mass[next] = full_mass[next];
        full_mass[next] = std::log(c.size[next]+score.alpha[next]);
    }

    // z keeps its storage throughout the chain. Reading the current labels
    // also handles a move by either endpoint of a one-way arc immediately.
    std::vector<const int*> asymmetric_labels;
    // Identify occupied labels whose vertices all have reciprocal neighborhoods.
    std::uint64_t reciprocal_clusters() const {
        std::uint64_t asymmetric = 0;
        for (const int* label : asymmetric_labels) asymmetric |= UINT64_C(1)<<*label;
        return occupied & ~asymmetric;
    }

    // Allocate per-column predictions and validity masks for each edge direction.
    void enable_columns(bool directed) {
        restore_valid.resize(groups);
        columns_per_group = 2*(directed ? 2 : 1)*column_slots;
        valid.resize(size_t(groups)*columns_per_group);
        tie_keys.resize(valid.size());
        losses.resize(valid.size()*groups/2);
        columns.resize(valid.size()*groups);
        diagonals.resize(size_t(groups)*2*column_slots);
    }

    // Clear predictions depending on either cluster affected by a label change.
    void invalidate_columns(int old, int next) {
        const auto unaffected = ~((UINT64_C(1)<<old) | (UINT64_C(1)<<next));
        for (auto& mask : restore_valid) mask &= unaffected;
        restore_valid[old] = restore_valid[next] = 0;
        for (auto& mask : valid) mask &= unaffected;
        for (int h : {old,next}) {
            std::fill_n(valid.data()+size_t(h)*columns_per_group,columns_per_group,0);
            std::fill_n(diagonals.data()+size_t(h)*2*column_slots,2*column_slots,Diagonal{});
        }
    }

    // Return the index of the lowest set label in a nonempty mask.
    static int first_label(std::uint64_t mask) {
        return std::bitset<64>((mask & -mask)-1).count();
    }

    // Fill missing predictions for the requested candidate labels against one cluster.
    template<bool Directed, bool UseAligned, bool RemoveVertex=false>
    const double* column(const Counts& c, JointScore& score, int h, int direction, int ties,
                         std::uint64_t needed, const int* lost=nullptr) {
        const size_t bank_width = (Directed ? 2 : 1)*column_slots;
        const size_t offset = direction*column_slots+ties%column_slots;
        const size_t slot = (2*size_t(h)+RemoveVertex)*bank_width+offset;
        if (tie_keys[slot]!=ties) {
            tie_keys[slot] = ties;
            valid[slot] = 0;
        }
        if (RemoveVertex) {
            // Moving i out of h subtracts a candidate-specific number of
            // edges. In a directed graph these are the ties from g to i
            // for block (g,h), and the ties from i to g for block (h,g).
            int* previous = losses.data()+(size_t(h)*bank_width+offset)*groups;
            std::uint64_t changed = 0;
            for (int g=0; g<groups; ++g) {
                changed |= std::uint64_t(previous[g]!=lost[g])<<g;
                previous[g] = lost[g];
            }
            valid[slot] &= ~changed;
        }
        double* values = columns.data()+slot*groups;
        std::uint64_t missing = needed & ~valid[slot];
        // These candidates were empty in the full partition. Their off-diagonal
        // terms agree even under different Dirichlet shapes. The removed vertex
        // is excluded from needed and has its own leave-one-out correction.
        const auto empty_missing = missing & ~occupied;
        missing ^= empty_missing;
        if (empty_missing) {
            const double value = score.empty_prediction<Directed>(c,first_label(empty_missing),h,direction,ties);
            if (!valid[slot]) {
                std::fill_n(values,groups,value);
            } else {
                for (auto bits=empty_missing; bits; bits&=bits-1)
                    values[first_label(bits)] = value;
            }
        }
        while (missing) {
            const int g = first_label(missing);
            missing &= missing-1;
            const double edges = Directed ? (direction ? c.edges(h,g) : c.edges(g,h)) :
                                            c.edges(std::min(g,h),std::max(g,h));
            const double observed = RemoveVertex ? edges-lost[g] : edges;
            values[g] = score.predictive<UseAligned>(score.geometry<Directed>(c,g,h),direction,observed,ties);
        }
        valid[slot] |= needed;
        return values;
    }

    enum class Symmetry { none, full, by_cluster };
    // Assemble conditional weights by combining cached columns across clusters.
    template<bool Directed, bool UseAligned, Symmetry Mode=Symmetry::none>
    void column_weights(const Counts& c, JointScore& score, int old, const int* hits, const int* received,
                 std::vector<double>& prob) {
        const std::uint64_t all = UINT64_MAX >> (64-groups);
        std::copy(full_mass.begin(),full_mass.end(),prob.begin());
        prob[old] = reduced_mass[old];
        const auto mirrored = Mode==Symmetry::by_cluster ? reciprocal_clusters() : 0;
        const auto present = c.size[old] ? occupied : occupied & ~(UINT64_C(1)<<old);
        for (auto labels=present; labels; labels&=labels-1) {
            const int h = first_label(labels);
            // The within-cluster block uses a different dyad count. Its single
            // prediction replaces both directed column entries for candidate h.
            const bool mirror = Mode==Symmetry::full || ((mirrored>>h)&1);
            const double before_h = prob[h];
            const double before_old = prob[old];
            const auto needed = all & ~(UINT64_C(1)<<old) & ~(UINT64_C(1)<<h);
            const double* out = h==old ?
                column<Directed,UseAligned,true>(c,score,h,0,hits[h],needed,Directed ? received : hits) :
                column<Directed,UseAligned>(c,score,h,0,hits[h],needed);
            const double* in = nullptr;
            // Both directed blocks contribute, in their original addition order.
            if (mirror) in = out;
            else if (Directed) in = h==old ? column<true,UseAligned,true>(c,score,h,1,received[h],needed,hits) :
                                        column<true,UseAligned>(c,score,h,1,received[h],needed);
            for (int g=0; g<groups; ++g) {
                prob[g] += out[g];
                if (Directed) prob[g] += in[g];
            }
            if (h!=old) {
                // Restoring the vertex to its old cluster uses leave-one-out
                // edge counts. The two directions still enter separately.
                double* removed = block(old,h)+stride/2;
                const auto bit = UINT64_C(1)<<h;
                if (!(restore_valid[old]&bit)) {
                    restore_valid[old] |= bit;
                    std::fill_n(removed,stride/2,std::numeric_limits<double>::quiet_NaN());
                }
                auto restore = [&](int direction, int ties) {
                    double* entry = static_cast<size_t>(ties)<hits_kept ? removed+direction*hits_kept+ties : nullptr;
                    if (entry && !std::isnan(*entry)) return *entry;
                    const double edges = Directed ? (direction ? c.edges(h,old) : c.edges(old,h)) :
                                                    c.edges(std::min(old,h),std::max(old,h));
                    const double value = score.predictive<UseAligned>(score.geometry<Directed>(c,old,h),direction,edges-ties,ties);
                    if (entry) *entry = value;
                    return value;
                };
                if (mirror) {
                    const double term = restore(0,hits[h]);
                    prob[old] = (before_old+term)+term;
                } else if (Directed && hits[h]<int(hits_kept) && received[h]<int(hits_kept) &&
                    !std::isnan(removed[hits[h]]) && !std::isnan(removed[hits_kept+received[h]])) {
                    prob[old] = (before_old+removed[hits[h]])+removed[hits_kept+received[h]];
                } else {
                    prob[old] = before_old+restore(0,hits[h]);
                    if (Directed) prob[old] += restore(1,received[h]);
                }
            }
            const auto ties = std::int64_t(hits[h]) + (Directed ? received[h] : 0);
            auto& diagonal = diagonals[(size_t(h)*2+(h==old))*column_slots+ties%column_slots];
            if (diagonal.ties!=ties) {
                double edges = c.edges(h,h);
                if (h==old) {
                    edges -= hits[h];
                    if (Directed) edges -= received[h];
                }
                diagonal = {ties,score.predictive<UseAligned>(score.geometry<Directed,true>(c,h,h),0,edges,ties)};
            }
            prob[h] = before_h+diagonal.value;
        }
    }

    // Choose the gamma-grid implementation once per vertex before accumulating weights.
    template<bool Directed, Symmetry Mode=Symmetry::none>
    void weights(const Counts& c, JointScore& score, int old, const int* hits, const int* received,
                 std::vector<double>& prob) {
        // Choose the grid once per node, outside the block and candidate loops.
        if (score.double_prior_fraction==0.)
            column_weights<Directed,true,Mode>(c,score,old,hits,received,prob);
        else column_weights<Directed,false,Mode>(c,score,old,hits,received,prob);
    }

    // Locate the cache entries for one ordered pair of clusters.
    double* block(int g, int h) {
        return values.data() + (size_t(g)*groups+h)*stride;
    }

    // Invalidate every stored prediction involving the changed cluster.
    void invalidate(int k) {
        const double missing = std::numeric_limits<double>::quiet_NaN();
        std::fill_n(block(k,0),size_t(groups)*stride,missing);
        for (int g=0; g<groups; ++g) std::fill_n(block(g,k),stride,missing);
    }
};

// A small labelled partition space can be indexed in full. Retained
// allocations may share a row and its integrated score across visits, even
// when each visit has newly sampled edge probabilities and proportions.
unsigned retained_partition_count(int n, int groups, int draws) {
    if (groups<2 || draws<64 || n>16) return 0;
    const auto limit = std::min<std::uint64_t>(65536,4*std::uint64_t(draws));
    std::uint64_t states = 1;
    for (int i=0; i<n; ++i) {
        states *= groups;
        if (states>limit) return 0;
    }
    return static_cast<unsigned>(states);
}

// A one-site conditional is determined by the other labels. Small binary
// graphs index every such state directly. On graphs of at most 64 vertices,
// three bit planes encode up to eight labels. Each slot belongs to one vertex;
// its key excludes that vertex and is compared in full before reusing weights.
struct SiteConditionals {
    struct Key { std::uint64_t low = 0, middle = 0, high = 0; };
    Key state;
    unsigned states_per_site = 0, rotated_state = 0;

    // Count representable leave-one-out states subject to memory and sweep limits.
    static unsigned radix_states(int n, int K, int sweeps) {
        if (K < 3 || sweeps < 64) return 0;
        // Count K^(n-1) only while both the chain length and a 16 MiB
        // budget justify the conditional rows and full-allocation index.
        const size_t bytes = K*(sizeof(double)*n + sizeof(int));
        const size_t limit = std::min<std::uint64_t>(UINT64_C(4)*sweeps, (16u*1024*1024)/bytes);
        unsigned states = 1;
        for (int i=1; i<n; ++i) {
            states *= K;
            if (states > limit) return 0;
        }
        return states;
    }

    static constexpr unsigned hash_bits = 8;
    static constexpr size_t slots = size_t(1) << hash_bits;
    size_t per_vertex = 0;
    const int groups;
    size_t probes = 0, hits = 0;
    std::vector<Key> keys;
    std::vector<double> weights;

    std::shared_ptr<DirectConditionals> direct;
    // Report whether direct or hashed conditional weights are available.
    bool enabled() const { return direct || !weights.empty(); }

    // Extending direct indexing to 15 and 16 vertices costs at most 8 MiB
    // of weights. Try it only on chains long enough to revisit these states.
    static bool can_expand(int n, int K, int sweeps) {
        return K==2 && n>=15 && n<=16 && size_t(sweeps) >= (size_t(1)<<(n-1))/8;
    }

    // Check the Dirichlet shapes and dimensions before sharing a direct table.
    static bool matches(const PriorTables& table, const NumericVector& alpha, size_t length) {
        return table.direct && table.direct->weights.size()==length &&
               table.direct->alpha.size()==size_t(alpha.size()) &&
               std::equal(alpha.begin(),alpha.end(),table.direct->alpha.begin());
    }

    // Attach a compatible direct table, allocating it on the prior tables if needed.
    void use_direct(PriorTables& table, const NumericVector& alpha, size_t length) {
        if (!matches(table,alpha,length)) table.direct = std::make_shared<DirectConditionals>(alpha,length);
        direct = table.direct;
    }

    // Switch a binary state cache from hashing to direct leave-one-out indexing.
    void expand(const Network& net, PriorTables& table, const NumericVector& alpha) {
        per_vertex = size_t(1)<<(net.n-1);
        use_direct(table,alpha,2*net.n*per_vertex);
        std::vector<Key>().swap(keys);
        std::vector<double>().swap(weights);
        prepare_binary_edges(net);
    }

    // Select a site cache that fits the graph, cluster count and chain length.
    SiteConditionals(const IntegerVector& z, int K, int sweeps, bool beta_rows, bool ranked,
                     PriorTables& table, const NumericVector& alpha) : groups(K) {
        const int n = z.size();
        if (K < 2 || K > 128 || n > 64) return;
        const bool warm_binary = can_expand(n,K,sweeps) && matches(table,alpha,size_t(n)<<n);
        if (K == 2 && (n<=14 || warm_binary)) {
            per_vertex = size_t(1) << (n-1);
            if (n<=14 && size_t(sweeps) < (per_vertex+3)/4) return;
        } else if (beta_rows && (states_per_site = radix_states(n,K,sweeps)) != 0) {
            per_vertex = states_per_site;
            for (int i=n; i>0; --i) rotated_state = rotated_state*K + z[i-1];
        } else {
            // The hashed key has three bit planes. Direct base-K indexing
            // above uses the full integer label and its own memory bound.
            if (sweeps < 64 || K>8 || ranked) return;
            per_vertex = slots;
            keys.resize(n*slots);
        }
        const size_t length = K*n*per_vertex;
        if (keys.empty()) {
            // The slot specifies the vertex and all other labels. Its weights
            // also depend on this graph, the beta prior and the ordered alpha.
            use_direct(table,alpha,length);
        } else weights.assign(length,std::numeric_limits<double>::quiet_NaN());
        if (!states_per_site) for (int i=0; i<n; ++i) update(i,0,z[i]);
    }

    // Update the bit planes encoding a single vertex's allocation label.
    void update(int i, int old, int next) {
        const std::uint64_t bit = std::uint64_t(1) << i;
        if ((old^next) & 1) state.low ^= bit;
        if ((old^next) & 2) state.middle ^= bit;
        if ((old^next) & 4) state.high ^= bit;
    }

    const Network::MaskedVertex* binary_edges = nullptr;
    // Borrow the immutable per-vertex edge masks for two-cluster tie counts.
    void prepare_binary_edges(const Network& net) {
        binary_edges = net.neighbor_masks().data();
    }

    // Count ties to each binary label by intersecting adjacency and allocation masks.
    NeighborTable::Ties binary_ties(int i, int* hits, int* received, bool directed) const {
        const auto& e = binary_edges[i];
        hits[1] = std::bitset<64>(e.out & state.low).count();
        hits[0] = e.sends-hits[1];
        if (directed) {
            received[1] = std::bitset<64>(e.in & state.low).count();
            received[0] = e.receives-received[1];
        }
        return {hits,received};
    }

    // Transfer incident ties between the two clusters' blocks for a signed label move.
    static void transfer_binary_edges(Counts& c, int sign, const NeighborTable::Ties& ties) {
        // For a 0-to-1 move, ties to cluster 0 leave (0,0) and ties to
        // cluster 1 enter (1,1). A reverse move negates each change.
        const int out0 = ties.out[0], out1 = ties.out[1];
        if (c.directed) {
            c.edges(0,0) -= sign*(out0+ties.in[0]);
            c.edges(1,1) += sign*(out1+ties.in[1]);
            c.edges(0,1) += sign*(ties.in[0]-out1);
            c.edges(1,0) += sign*(out0-ties.in[1]);
        } else {
            c.edges(0,0) -= sign*out0;
            c.edges(1,1) += sign*out1;
            c.edges(0,1) += sign*(out0-out1);
        }
    }

    // Apply the binary edge transfer and update both cluster sizes.
    void move_binary(Counts& c, int i, int old, int next) const {
        int out[2], in[2];
        transfer_binary_edges(c,next-old,binary_ties(i,out,in,c.directed));
        --c.size[old];
        ++c.size[next];
    }

    // Remove the current vertex's bit to index its leave-one-out conditional.
    double* binary_at(int i) {
        const std::uint64_t bit = std::uint64_t(1) << i;
        const size_t other = (state.low & (bit-1)) | ((state.low >> (i+1)) << i);
        return direct->weights.data()+2*(i*per_vertex+other);
    }

    // Probe the hashed leave-one-out state and check its key before reusing a row.
    double* hashed_at(int i) {
        const std::uint64_t bit = std::uint64_t(1) << i;
        ++probes;
        const Key key{state.low & ~bit,state.middle & ~bit,state.high & ~bit};
        std::uint64_t h = key.low ^ (key.middle * UINT64_C(0xb5ad4eceda1ce2a9)) ^
                          (key.high * UINT64_C(0xd6e8feb86659fd93));
        h = (h ^ (h >> 31)) * UINT64_C(0x9e3779b97f4a7c15);
        const size_t slot = size_t(i)*slots + (h >> (64-hash_bits));
        double* row = weights.data()+groups*slot;
        if (keys[slot].low != key.low || keys[slot].middle != key.middle || keys[slot].high != key.high) {
            keys[slot] = key;
            row[0] = std::numeric_limits<double>::quiet_NaN();
        } else if (!std::isnan(row[0])) {
            ++hits;
        }
        return row;
    }

    // Drop a hashed table whose recent hit rate does not justify its overhead.
    void finish_sweep(int n) {
        // Diffuse posteriors can visit mostly new states. Retire the hashed
        // table if its hit rate falls below 1/32 over 512 probes per vertex.
        if (probes < size_t(n)*512) return;
        if (hits < probes/32) {
            std::vector<Key>().swap(keys);
            std::vector<double>().swap(weights);
        }
        probes = hits = 0;
    }
};

enum class ConditionalCache { binary_ratios, general, small_blocks, beta_rows, stable_blocks, sparse_blocks, columns };

// Form collapsed allocation log weights from the prior masses and incident block predictions.
template<ConditionalCache Cache, bool Directed, bool Compact=false>
void collapsed_weights(const Counts& c, int old, JointScore& score,
                       const int* hits, const int* received,
                       std::vector<double>& prob, BlockPredictionCache& block_cache) {
    if (Cache == ConditionalCache::binary_ratios) {
        score.binary_weights<Directed>(c,old,hits,received,prob);
        return;
    }
    if (Cache == ConditionalCache::beta_rows) {
        if (Directed && score.reciprocal) score.beta_row_weights<true,true>(c,hits,received,prob);
        else score.beta_row_weights<Directed>(c,hits,received,prob);
        return;
    }
    if (Cache == ConditionalCache::columns) {
        using Symmetry = BlockPredictionCache::Symmetry;
        if (Directed && score.reciprocal)
            block_cache.weights<true,Symmetry::full>(c,score,old,hits,received,prob);
        else if (Directed && !block_cache.asymmetric_labels.empty())
            block_cache.weights<true,Symmetry::by_cluster>(c,score,old,hits,received,prob);
        else block_cache.weights<Directed>(c,score,old,hits,received,prob);
        return;
    }
    const int K = c.size.size();
    constexpr bool small_blocks = Cache == ConditionalCache::small_blocks;
    constexpr bool sparse_blocks = Cache == ConditionalCache::sparse_blocks;
    constexpr bool reuse_blocks = Cache == ConditionalCache::stable_blocks;
    if (!Compact && score.compact_sites) {
        collapsed_weights<Cache,Directed,true>(c,old,score,hits,received,prob,block_cache);
        return;
    }
    int terms = K;
    if (Compact) {
        terms = 0;
        for (int h=0; h<K; ++h) if (c.size[h]) score.active_neighbors[terms++] = h;
        if (!score.same_alpha)
            score.fill_empty_weights<Directed>(c,score.active_neighbors.data(),terms,hits,received,prob);
    } else if (small_blocks) {
        terms = 0;
        for (int h=0; h<K; ++h) {
            if (c.size[h]) score.occupied_labels[terms++] = h;
        }
    }
    const double* prior = score.alpha.begin();
    // Whether the candidate is the vertex's old cluster holds for the entire row.
    // Specializing that case keeps the choice of cache entries out of the inner loop.
    auto weight = [&](int g, auto removed) {
        double lp = small_blocks ? score.log_masses[size_t(g)*(score.size_limit+1)+c.size[g]] :
                                   std::log(c.size[g] + prior[g]);
        const std::uint64_t candidate_size = std::uint64_t(c.size[g]) << 32;
        size_t row = score.prediction_row(g,K,c.size[g]);
        for (int j=0; j<terms; ++j) {
            int h = Compact ? score.active_neighbors[j] : (small_blocks ? score.occupied_labels[j] : j);
            if (!Compact && !small_blocks && !c.size[h]) continue;
            // Removing from the candidate's own cluster subtracts exactly
            // the observed ties that the prediction adds back. The tie
            // count therefore still uniquely identifies its prediction.
            const bool reuse = reuse_blocks && (removed || h != old);
            double* cell = reuse ? block_cache.block(g,h) : nullptr;
            if (cell && removed) cell += block_cache.stride/2;
            if (cell && Directed && !score.reciprocal && g != h &&
                hits[h] < int(BlockPredictionCache::hits_kept) &&
                received[h] < int(BlockPredictionCache::hits_kept)) {
                double out = cell[hits[h]];
                double in = cell[BlockPredictionCache::hits_kept + received[h]];
                if (!std::isnan(out) && !std::isnan(in)) {
                    lp += out;
                    lp += in;
                    continue;
                }
            }
            // Both sizes are nonnegative R integers. Bit 31 of the lower word
            // distinguishes a within-cluster block from a between-cluster block.
            const std::uint64_t sizes = candidate_size | (std::uint64_t(g==h) << 31) | std::uint32_t(c.size[h]);
            double n = c.size[h], total = c.dyads(g,h);
            size_t bucket = score.prediction_bucket(row,h,c.size[h]);
            double* small = small_blocks ? score.small_row(g == h,c.size[g],c.size[h]) : nullptr;
            auto predict = [&](size_t direction, double edges, double extra, std::int64_t ties) {
                if (sparse_blocks && (score.complete_blocks ? (edges==total && ties==extra) : (edges==0. && ties==0)) &&
                    c.size[g]<score.uniform_bound && c.size[h]<score.uniform_bound) {
                    // For a completely absent or present block, the two sizes
                    // and the diagonal flag identify the actual predictive ratio.
                    const int index = (g==h ? score.uniform_bound : c.size[g])*score.uniform_bound+c.size[h];
                    double& value = score.uniform_ratios[index];
                    if (std::isnan(value)) value = score.predictive(bucket,direction,sizes,total,edges,extra,ties);
                    return value;
                }
                if (small_blocks && small && edges < JointScore::edge_bound && ties < JointScore::tie_bound) {
                    double& value = small[static_cast<int>(edges)*JointScore::tie_bound+ties];
                    // Even the largest supported pair, after adding this
                    // vertex, lies in the existing beta-integral table.
                    if (std::isnan(value))
                        value = score.block(total+extra,edges+ties) - score.block(total,edges);
                    return value;
                }
                if (cell && static_cast<size_t>(ties) < BlockPredictionCache::hits_kept) {
                    double& value = cell[direction*BlockPredictionCache::hits_kept+ties];
                    if (!std::isnan(value)) return value;
                    value = score.predictive(bucket,direction,sizes,total,edges,extra,ties);
                    return value;
                }
                return score.predictive(bucket,direction,sizes,total,edges,extra,ties);
            };
            if (!Directed) {
                lp += predict(0,c.edges(std::min(g,h),std::max(g,h)),n,hits[h]);
            } else if (h == g) {
                lp += predict(0,c.edges(g,g),2*n,std::int64_t(hits[g])+received[g]);
            } else {
                const double term = predict(0,c.edges(g,h),n,hits[h]);
                lp += term;
                lp += score.reciprocal ? term : predict(1,c.edges(h,g),n,received[h]);
            }
        }
        return lp;
    };
    int empty = -1;
    for (int g=0; g<K; ++g) {
        // Empty labels with equal prior shape have identical conditional
        // weights. Keep each label in the categorical draw.
        if (Compact && !score.same_alpha && !c.size[g]) continue;
        if (c.size[g] == 0) {
            if (empty >= 0 && prior[g] == prior[empty]) {
                prob[g] = prob[empty];
                continue;
            }
            empty = g;
        }
        if (reuse_blocks && g == old) prob[g] = weight(g,std::true_type{});
        else prob[g] = weight(g,std::false_type{});
    }
}

// For a fixed graph and priors, a labelled partition and vertex determine
// the collapsed conditional. Remember those weights while few vertices move.
struct RecurringPartitions {
    static constexpr std::uint64_t unused = UINT64_MAX;
    // A set bit certifies that this vertex keeps its label for any uniform
    // in the central interval under this exact partition key.
    struct Block { std::uint64_t key = unused, mask = 0; };
    struct Slot {
        std::vector<Block> central;
        std::vector<std::uint64_t> keys;
        std::vector<double> weights;
        std::uint64_t draw_key = unused;
        int draw = -1;
    };
    struct Coordinate {
        int shift = -1;
        int label_difference = 0;
    };

    const int nodes, groups;
    int slot_bits = 0, label_bits = 0, next_bit = 0;
    int moves = INT_MAX, cooldown = 0;
    std::uint64_t key = 0;
    Slot* current = nullptr;
    std::vector<Coordinate> coordinates;
    std::vector<Slot> slots;

    // Budget saved per-vertex conditional rows for repeatedly visited allocations.
    RecurringPartitions(int n, int K, bool enable) : nodes(n), groups(K) {
        if (!enable || n<17 || (n<=64 && K<=8) || K<2 || K>128) return;
        // Bound all saved per-vertex weights and keys together to 16 MiB.
        const size_t row_bytes = K*sizeof(double) + sizeof(std::uint64_t);
        const size_t blocks = (size_t(n)+63)/64;
        const size_t budget = 16u*1024*1024;
        if (size_t(n)>budget/row_bytes) return;
        const size_t capacity = std::min<size_t>(128,budget/(n*row_bytes+blocks*sizeof(Block)));
        while ((size_t(2)<<slot_bits) <= capacity) ++slot_bits;
        for (int value = K-1; value; value >>= 1) ++label_bits;
    }

    // Map the current mobile-vertex state to its candidate cache slot.
    void select_slot() {
        // The first slot_bits mobile vertices have distinct slots as long as
        // each toggles between two labels. Fold higher bits into the index.
        const auto high = (key>>slot_bits)*UINT64_C(0x9e3779b97f4a7c15);
        current = &slots[(key^(high>>(64-slot_bits))) & (slots.size()-1)];
        if (current->keys.empty()) {
            current->central.resize((size_t(nodes)+63)/64);
            current->keys.assign(nodes, unused);
            current->weights.resize(size_t(nodes)*groups);
        }
    }

    // Release cached states and wait before trying to reuse partitions again.
    void retire() {
        current = nullptr;
        slots.clear();
        cooldown = nodes<=64 ? 64 : 16;
    }

    // Use recent partition changes to decide whether to track recurrences this sweep.
    void begin_sweep() {
        if (!slot_bits) return;
        const int move_limit = nodes<=64 ? 4 : 12;
        if (current) {
            if (moves > move_limit) retire();
        } else if (cooldown) {
            --cooldown;
        } else if (moves > 0 && moves <= move_limit) {
            coordinates.assign(nodes, Coordinate{});
            slots.resize(size_t(1)<<slot_bits);
            key = 0;
            next_bit = 0;
            select_slot();
        }
    }

    // Retrieve a vertex's row only when it belongs to the current allocation key.
    double* weights_for(int vertex) {
        if (!current) return nullptr;
        double* row = current->weights.data() + size_t(vertex)*groups;
        // A hash collision only evicts a row. Its entire key must match.
        if (current->keys[vertex] != key) {
            current->keys[vertex] = key;
            row[0] = NA_REAL;
        }
        return row;
    }

    // Mark uniform-draw intervals proven to leave this vertex in its current cluster.
    void record_interval(int i, int label, const double* row) {
        // select_label is monotone in the scaled uniform. Check both ends
        // with its actual floating-point arithmetic. A write under another
        // key invalidates every earlier bit in the same 64-vertex block.
        Block& block=current->central[i/64];
        if (block.key!=key) block={key,0};
        const double total=row[groups-1];
        if (select_label(row,groups,total/64.)==label &&
            select_label(row,groups,total*(63./64.))==label)
            block.mask |= std::uint64_t(1)<<(i%64);
    }

    // Replay eligible vertices in Gibbs order until one needs individual processing.
    int first_unresolved(int i, const int* labels, int& next) const {
        // Visit vertices in normal Gibbs order. A tail uses the same uniform
        // scaled by the cached total. On a move, hand that draw back to the
        // single-site loop before visiting any further vertex.
        while (i<nodes) {
            const Block& block=current->central[i/64];
            if (block.key!=key) break;
            auto bits=block.mask>>(i%64);
            const int end=i+std::min(nodes-i,64-(i%64));
            for (; (bits&1) && i<end; bits>>=1,++i) {
                const double u=allocation_uniform();
                if (u>=1./64 && u<=63./64) continue;
                const double* row=current->weights.data()+size_t(i)*groups;
                const int g=select_label(row,groups,u*row[groups-1]);
                if (g!=labels[i]) {
                    next=g;
                    return i;
                }
            }
            if (i<end) break;
        }
        return i;
    }

    // Update the recurring-partition key or retire it if the move cannot be represented.
    void moved(int vertex, int old, int next) {
        if (!current) return;
        Coordinate& position = coordinates[vertex];
        const int difference = old^next;
        const bool first = position.shift < 0;
        if (first || (position.label_difference && position.label_difference != difference)) {
            const int width = first ? 1 : label_bits;
            if (next_bit + width > 63) {
                retire();
                return;
            }
            // Relative to the labels at activation, each vertex's first bit
            // represents its first XOR difference. If a third label occurs,
            // freeze that bit and store subsequent differences in a new field.
            // New fields were zero in every old key. Equal keys therefore
            // imply identical full allocations throughout this table's life.
            position.shift = next_bit;
            position.label_difference = first ? difference : 0;
            next_bit += width;
        }
        key ^= std::uint64_t(position.label_difference ? 1 : difference) << position.shift;
        select_slot();
    }

    // Return a previously retained draw index for this key, or record the first occurrence.
    int retained_draw(int index) {
        if (!current) return -1;
        if (current->draw_key == key) return current->draw;
        current->draw_key = key;
        current->draw = index;
        return -1;
    }
};

// With fixed priors and graph, a fixed partition determines all collapsed
// conditionals. Record a table only after a move-free sweep. An actual move
// discards the table before the next vertex update.
struct PartitionWeights {
    RecurringPartitions recurring;
    size_t entries;
    bool previous_moved = true, ready = false;
    std::vector<double> values;

    bool central_stays = false;
    // Tail draws always go through the full categorical selection.
    static constexpr double tail = 1. / 64.;

    // Check whether every cached central uniform interval selects the current label.
    bool covers_current_labels(const IntegerVector& z, int K) const {
        const double* row = values.data();
        for (int label : z) {
            const double total = row[K-1];
            // select_label is monotone in its draw. Agreement at both endpoints
            // certifies every draw between them, using its original arithmetic.
            if (select_label(row,K,total*tail) != label ||
                select_label(row,K,total*(1.-tail)) != label) return false;
            row += K;
        }
        return true;
    }

    // Replay conditional draws until the first label change, returning its vertex and new label.
    int first_change(const IntegerVector& z, int K, double*& row, int& next) const {
        const int n = z.size();
        for (int i=0; i<n; ++i,row+=K) {
            const double total = row[K-1];
            const double u = allocation_uniform(total);
            if (u >= total*tail && u <= total*(1.-tail)) continue;
            next = select_label(row,K,u);
            if (next != z[i]) return i;
        }
        return n;
    }

    // Limit the size of the full partition-weight cache independently of the recurring-state cache.
    PartitionWeights(int n, int K, bool enable, int sweeps = 0)
        : recurring(n,K,enable && sweeps >= 32), entries(0) {
        const size_t stride = size_t(K);
        const size_t limit = (8u * 1024 * 1024) / sizeof(double);
        if (enable && K > 1 && size_t(n) <= limit/stride) entries = size_t(n)*stride;
    }

    // Expose the prior sweep's rows only if its allocation stayed fixed.
    double* begin_sweep() {
        if (previous_moved || !entries) return nullptr;
        if (values.empty()) values.resize(entries);
        return values.data();
    }
};

// Within one partition, the old label and the histogram of incident labels
// determine the leave-one-out counts. For vertices with at most two edges
// this histogram has a small exact index, including incoming vs outgoing arcs.
struct LowDegreeConditionals {
    struct Peers { int first = INT_MIN, second = 0; };
    const int groups, types;
    std::vector<Peers> peers;
    std::vector<std::uint64_t> stamps;
    std::vector<double> weights;
    // At most (INT_MAX + 1) advances per sweep and INT_MAX sweeps.
    std::uint64_t generation = 1;

    struct IsolateEntry {
        std::uint64_t sizes = 0, generation = 0;
        double weights[3] = {};
    };
    struct PeerEntry {
        std::uint64_t generation = 0, sizes = 0;
        int profile = -1;
        double weights[3] = {};
    };
    std::vector<PeerEntry> small_peers;
    std::vector<IsolateEntry> isolates;
    std::vector<std::uint64_t> isolate_stamps;
    std::vector<int> isolate_keys;
    std::vector<double> isolate_weights;
    std::uint64_t edge_generation = 1;
    // The fingerprint is linear in cluster sizes. Removing one vertex or
    // changing its label costs one subtraction or addition per affected label.
    std::vector<std::uint32_t> size_factor;
    std::uint32_t size_hash = 0;
    std::vector<size_t> recent_slot;
    std::vector<std::uint64_t> recent_generation;
    std::vector<int> slot_owner, zero_ties;

    // Identify low-degree vertices whose conditionals can share work across repeated patterns.
    LowDegreeConditionals(const Network& net, int K, const std::vector<int>& sizes, bool uncollapsed)
        : groups(K), types(K <= 64 ? K*(net.directed ? 2 : 1) : 0) {
        if (K<2 || K>64) return;
        const bool small = net.n<=64;
        if (small && (!uncollapsed || net.n<8 || K>3)) return;
        const size_t singles = size_t(1+types)*K;
        const size_t pairs = size_t(types)*(types+1)/2*K;
        const size_t limit = 512*1024; // Up to 4 MiB of weights per chain.
        if (singles*K > limit) return;
        int leaves = 0, degree_two = 0, isolated = 0;
        auto degree = [&](int i) {
            return net.outgoing[i].size() + (net.directed ? net.incoming[i].size() : 0);
        };
        for (int i=0; i<net.n; ++i) {
            const size_t d = degree(i);
            isolated += d == 0;
            leaves += d <= 1;
            degree_two += d == 2;
        }
        // On small uncollapsed networks a shared size lookup pays off when
        // at least half the vertices have no neighbors.
        if (small && 2*isolated<net.n) return;
        const int minimum = (net.n-1)/16+1;
        const bool include_pairs = degree_two >= minimum && degree_two >= leaves &&
                                   (singles+pairs)*K <= limit;
        if (!include_pairs && leaves < minimum) return;
        if (uncollapsed && K<=3 && (leaves-isolated >= minimum || include_pairs))
            small_peers.resize(small ? 128 : 2048);
        if (K<=3 && isolated>=minimum) {
            size_t slots = 1;
            const size_t max_slots = small && K==3 ? size_t(net.n)*(net.n+1)/2 : 8192;
            while (slots<max_slots && (K==3 || slots<size_t(net.n))) slots *= 2;
            isolates.resize(slots);
        }
        if (K>=4 && isolated>=(net.n+std::int64_t(1))/2) {
            // Reserve at most 4 MiB for exact leave-one-out size vectors and weights.
            // One owner plus K-1 stored sizes per slot.
            const size_t max_slots = (4u*1024*1024)/(sizeof(std::uint64_t)+K*(sizeof(int)+sizeof(double)));
            size_t slots = 1;
            while (slots<8192 && 2*slots<=max_slots) slots *= 2;
            isolate_stamps.resize(slots);
            isolate_keys.resize(slots*(K-1));
            isolate_weights.resize(slots*K);
            recent_slot.resize(K);
            recent_generation.resize(K);
            slot_owner.resize(slots,-1);
            size_factor.resize(K);
            std::uint32_t factor = 1;
            for (int g=K-2; g>=0; --g) {
                size_factor[g] = factor;
                size_hash += factor*sizes[g];
                factor *= 16777619u;
            }
        }
        const size_t slots = singles+(include_pairs ? pairs : 0);
        peers.resize(net.n);
        for (int i=0; i<net.n; ++i) {
            if (degree(i) > size_t(include_pairs ? 2 : 1)) continue;
            // A signed one-based vertex encodes the endpoint and direction.
            // Zero represents a missing edge, including both slots of an isolate.
            int ends[2] = {}, used = 0;
            for (int j : net.outgoing[i]) ends[used++] = j+1;
            if (net.directed) for (int j : net.incoming[i]) ends[used++] = -(j+1);
            peers[i] = {ends[0],ends[1]};
        }
        stamps.resize(slots);
        weights.resize(slots*K);
        // Zero stored neighbors in a complemented graph means all ties are present.
        if (!net.stores_missing && isolated>=minimum) zero_ties.resize(K);
    }

    // Identify a vertex with no stored incident ties in the low-degree table.
    bool isolated(int i) const {
        return !zero_ties.empty() && peers[i].first==0;
    }

    // Supply shared zero-count arrays for both tie directions.
    NeighborTable::Ties no_ties() const { return {zero_ties.data(),zero_ties.data()}; }

    // Invalidate uncollapsed weight entries after drawing new model parameters.
    void new_parameters() {
        // Uncollapsed conditionals with the same sizes are reusable only
        // until the next draw of the proportions and edge probabilities.
        ++generation;
        ++edge_generation;
    }

    // Update the cluster-size signature and invalidate affected low-degree conditionals.
    template<bool Collapsed>
    void moved(int i, int old, int next) {
        ++generation;
        if (!size_factor.empty()) size_hash += size_factor[next]-size_factor[old];
        // Collapsed predictions also depend on stored block counts. A move
        // by a vertex with no stored neighbors changes cluster sizes alone.
        if (Collapsed && (!isolates.empty() || !isolate_stamps.empty()) && peers[i].first!=0)
            ++edge_generation;
    }

    // Look up a reusable conditional row using the vertex's incident edges and current labels.
    double* lookup(int i, int old, const int* z, bool& known, int* counts) {
        if (peers.empty() || peers[i].first == INT_MIN) return nullptr;
        if (peers[i].first==0 && !isolate_stamps.empty()) {
            // The same old label in an unchanged partition has the same
            // key. Check ownership because another label may have evicted it.
            if (recent_generation[old]==generation && slot_owner[recent_slot[old]]==old) {
                known = true;
                return isolate_weights.data()+recent_slot[old]*groups;
            }
            // Compare all K-1 leave-one-out sizes on a hash hit. The final
            // size is implied by the fixed number of remaining vertices.
            const std::uint32_t key = size_hash-size_factor[old];
            const size_t slot = ((key^(key>>16))*2654435761u)&(isolate_stamps.size()-1);
            int* stored = isolate_keys.data()+slot*(groups-1);
            const size_t bytes = sizeof(int)*(groups-1);
            --counts[old];
            known = isolate_stamps[slot]==edge_generation && std::memcmp(stored,counts,bytes)==0;
            if (!known) std::memcpy(stored,counts,bytes);
            ++counts[old];
            isolate_stamps[slot] = edge_generation;
            recent_generation[old] = generation;
            recent_slot[old] = slot;
            slot_owner[slot] = old;
            return isolate_weights.data()+slot*groups;
        }
        if (peers[i].first==0 && !isolates.empty()) {
            // With two or three clusters, at most two counts specify all
            // remaining sizes after removing this vertex. The last is implied.
            const std::uint64_t first = counts[0]-(old==0);
            const std::uint64_t second = groups==3 ? counts[1]-(old==1) : 0;
            const std::uint64_t sizes = first | (second<<32);
            IsolateEntry& entry = isolates[(first+97*second) & (isolates.size()-1)];
            known = entry.generation==edge_generation && entry.sizes==sizes;
            entry.generation = edge_generation;
            entry.sizes = sizes;
            return entry.weights;
        }
        auto type = [&](int p) {
            if (p > 0) return 1+z[p-1];
            if (p < 0) return 1+groups+z[-p-1];
            return 0;
        };
        const int first = type(peers[i].first);
        int profile = first;
        if (peers[i].second) {
            const int second = type(peers[i].second);
            const int high = std::max(first,second), low = std::min(first,second);
            // After the zero- and one-edge slots, index unordered pairs with repetition.
            profile = types+high*(high-1)/2+low;
        }
        // With fixed parameters the conditional depends only on the remaining
        // sizes and incident edge counts by cluster and direction. In a
        // complemented graph the key determines the observed counts by subtraction.
        // Compare both fields, since different keys can hash to the same entry.
        if (!small_peers.empty()) {
            const std::uint64_t first = counts[0]-(old==0);
            const std::uint64_t second = groups==3 ? counts[1]-(old==1) : 0;
            const std::uint64_t sizes = first | (second<<32);
            auto& entry = small_peers[(first+97*second+439u*unsigned(profile))&(small_peers.size()-1)];
            known = entry.generation==edge_generation && entry.sizes==sizes && entry.profile==profile;
            entry.generation = edge_generation;
            entry.sizes = sizes;
            entry.profile = profile;
            return entry.weights;
        }
        const size_t slot = size_t(profile)*groups+old;
        known = stamps[slot] == generation;
        stamps[slot] = generation;
        return weights.data()+slot*groups;
    }
};

// Accumulate the uncollapsed conditional in cluster order. A fixed-width
// local array lets the compiler keep several candidates in registers across
// clusters. An overlapping four-candidate tail handles nonmultiples of four.
struct ConditionalLikelihood {
    int groups;
    const double *present, *absent, *out_present, *out_absent;

    // Add one neighbor cluster's Bernoulli log likelihood to candidate label scores.
    template<bool Directed>
    void add(double* weights, int count, int h, int base, int size, int out, int in) const {
        const size_t offset = size_t(h)*groups+base;
        const double edges = out, nonedges = size-out;
        if (Directed) {
            const double incoming = in, missing = size-in;
            for (int j=0; j<count; ++j) {
                weights[j] += edges*out_present[offset+j] + nonedges*out_absent[offset+j];
                weights[j] += incoming*present[offset+j] + missing*absent[offset+j];
            }
        } else {
            for (int j=0; j<count; ++j)
                weights[j] += edges*present[offset+j] + nonedges*absent[offset+j];
        }
    }

    // Accumulate candidate scores in cluster order using the supplied incident counts.
    template<int Width, bool Directed, bool Exact=false>
    void accumulate(int first, const int* sizes, NeighborTable::Ties ties,
                    const double* initial, double* result) const {
        double local[Width ? Width : 1], tail[4];
        double* weights = Width ? local : result;
        const int count = Width ? Width : groups;
        const bool extra = !Exact && Width && groups != Width;
        std::copy_n(initial,count,weights);
        if (extra) std::copy_n(initial+groups-4,4,tail);
        for (int h=first; h<groups; ++h) {
            if (!sizes[h]) continue;
            const int in = Directed ? ties.in[h] : 0;
            add<Directed>(weights,count,h,0,sizes[h],ties.out[h],in);
            if (extra) add<Directed>(tail,4,h,groups-4,sizes[h],ties.out[h],in);
        }
        if (Width) std::copy_n(weights,Width,result);
        if (extra) std::copy_n(tail,4,result+groups-4);
    }

    using Sum = decltype(&ConditionalLikelihood::accumulate<0,false>);
    // Choose the accumulation routine for the graph direction and number of labels.
    template<bool Directed>
    static Sum choose(int n, int K) {
        // These common cluster counts fit directly in local storage without
        // evaluating any overlapping tail. Each sum keeps its cluster order.
        static constexpr Sum fixed[] = {
            &ConditionalLikelihood::accumulate<2,Directed,true>,
            &ConditionalLikelihood::accumulate<3,Directed,true>,
            &ConditionalLikelihood::accumulate<4,Directed,true>,
            &ConditionalLikelihood::accumulate<5,Directed,true>,
            &ConditionalLikelihood::accumulate<6,Directed,true>,
            &ConditionalLikelihood::accumulate<7,Directed,true>,
            &ConditionalLikelihood::accumulate<8,Directed,true>
        };
        if (K>=2 && K<=8) return fixed[K-2];
        static constexpr Sum sums[] = {
            &ConditionalLikelihood::accumulate<0,Directed>, &ConditionalLikelihood::accumulate<4,Directed>,
            &ConditionalLikelihood::accumulate<8,Directed>, &ConditionalLikelihood::accumulate<12,Directed>,
            &ConditionalLikelihood::accumulate<16,Directed>, &ConditionalLikelihood::accumulate<20,Directed>,
            &ConditionalLikelihood::accumulate<24,Directed>
        };
        return sums[n >= 64 && K <= 27 ? K/4 : 0];
    }
};

// For K <= 128 and a gap of at least 10, all competing relative weights
// sum to at most 127*exp(-10) < 1/128. For a uniform in [1/64,63/64],
// scaling by the total and subtracting up to 127 smaller weights must
// select the largest one (the slack exceeds rounding error by over 1e-3).
bool central_uniform(double unit) {
    return unit >= 1./64 && unit <= 63./64;
}

// Verify that the current log score dominates every competing label by the required margin.
bool separated_scores(const std::vector<double>& scores, int current) {
    if (scores.size()<2 || scores.size()>128 || !std::isfinite(scores[current])) return false;
    const double peak = scores[current];
    for (size_t g=0; g<scores.size(); ++g)
        if (g!=static_cast<size_t>(current) && !(scores[g]-peak <= -10.)) return false;
    return true;
}

// Select an uncollapsed label using the supplied uniform or drawing one when needed.
int draw_uncollapsed_label(std::vector<double>& scores, double* saved, int current, double unit) {
    if (unit < 0.) {
        if (saved || !separated_scores(scores,current)) return sample_label(scores,saved);
        unit = allocation_uniform();
        if (central_uniform(unit)) return current;
    }
    // R's runif(0,total) scales the same unit uniform by total.
    const double total = relative_weights(scores);
    if (saved) save_weights(scores,total,saved);
    return select_label(scores.data(),scores.size(),unit*total);
}

// Bound the current label's log odds against every alternative, dividing
// observed and absent ties into those inside the current cluster and outside.
// The two orientations of a directed dyad may use different probabilities.
struct AllocationOdds {
    struct Coefficients { double prior, inside_yes, inside_no, outside_yes, outside_no; };
    const Network& net;
    const int groups;
    std::vector<Coefficients> rows;
    bool enabled = false;

    // Allocate odds-bound storage for graphs where a vertex-level bound can pay off.
    AllocationOdds(const Network& net, int K, bool uncollapsed) : net(net), groups(K) {
        if (uncollapsed && net.n>=128 && K>=2 && K<=128) rows.resize(K);
    }

    // Rebuild conservative log odds bounds after sampling new uncollapsed parameters.
    bool reset(const std::vector<double>& yes, const std::vector<double>& no,
               const std::vector<double>& prior) {
        if (rows.empty()) return false;
        enabled = false;
        // A score has at most 2*(n-1) dyad terms and 2*K accumulated block
        // terms. This bound keeps the combined forward error of both scores
        // and the four-category comparison below one log unit, including
        // rounding of the differences and any fused multiply-add operations.
        const double limit = 1./(128.*(groups+4.)*(2.*net.n+2.)*std::numeric_limits<double>::epsilon());
        for (double x : yes) if (!(x>=-limit && x<=0.)) return false;
        for (double x : no) if (!(x>=-limit && x<=0.)) return false;
        for (double x : prior) if (!(std::abs(x)<=limit)) return false;
        const double max_prior = *std::max_element(prior.begin(),prior.end());
        const double max_yes = *std::max_element(yes.begin(),yes.end());
        const double max_no = *std::max_element(no.begin(),no.end());
        for (int k=0; k<groups; ++k) {
            double min_cross_yes = 0., min_cross_no = 0.;
            double max_cross_yes = -limit, max_cross_no = -limit;
            for (int h=0; h<groups; ++h) if (h!=k) {
                const size_t out = size_t(k)*groups+h, in = size_t(h)*groups+k;
                min_cross_yes = std::min(min_cross_yes,std::min(yes[out],yes[in]));
                min_cross_no = std::min(min_cross_no,std::min(no[out],no[in]));
                max_cross_yes = std::max(max_cross_yes,std::max(yes[out],yes[in]));
                max_cross_no = std::max(max_cross_no,std::max(no[out],no[in]));
            }
            const size_t diagonal = size_t(k)*groups+k;
            rows[k] = {prior[k]-max_prior, yes[diagonal]-max_cross_yes, no[diagonal]-max_cross_no,
                       min_cross_yes-max_yes, min_cross_no-max_no};
            enabled |= std::max(rows[k].inside_yes,rows[k].inside_no)*(net.n-1.)>12.;
        }
        return true;
    }

    // Test whether the bounds certify separation for this vertex's current label.
    bool separates(int vertex, int current, int members, NeighborTable::Ties ties) const {
        if (!enabled) return false;
        const double directions = net.directed ? 2. : 1.;
        const double possible = directions*(net.n-1.);
        double degree = net.outgoing[vertex].size();
        if (net.directed) degree += net.incoming[vertex].size();
        if (net.stores_missing) degree = possible-degree;
        const double inside = double(ties.out[current]) + (net.directed ? double(ties.in[current]) : 0.);
        const double outside = degree-inside, inside_dyads = directions*members;
        const auto& b = rows[current];
        const double lower = b.prior + inside*b.inside_yes + (inside_dyads-inside)*b.inside_no +
                             outside*b.outside_yes + (possible-inside_dyads-outside)*b.outside_no;
        return lower>12.;
    }
};

// After a sweep without moves, bound the odds simultaneously for all vertices
// currently sharing a label. Reuse the neighbor-count ranges only while the
// partition stays fixed. The log parameters and bounds change on every sweep.
struct PartitionOdds {
    struct Range { int min_out, max_out, min_in, max_in; };
    int groups;
    bool directed, partition_changed = true, ranges_ready = false, certified = false;
    std::vector<Range> ranges;
    std::vector<double> tails;
    double common_tail = 1.;

    // Allocate partition-wide bound storage when graph and cluster sizes justify it.
    PartitionOdds(const Network& net, int K, bool uncollapsed) : groups(K), directed(net.directed) {
        if (uncollapsed && K>=2 && K<=32 && net.n>=std::max(128,K*K)) tails.resize(K);
    }

    // Invalidate partition certificates when any vertex changes label.
    void moved() {
        partition_changed = true;
        ranges_ready = certified = false;
    }

    // Bound a linear Bernoulli log term by evaluating its minimizing endpoint.
    static double term(int lo, int hi, int size, double yes, double no) {
        // For t observed edges, t*yes + (size-t)*no is linear in t.
        const int edges = yes>=no ? lo : hi;
        return edges*yes+(size-edges)*no;
    }

    // Refresh partition-wide bounds using the current parameters and cluster counts.
    void reset(bool bounded, const std::vector<double>& yes, const std::vector<double>& no,
               const std::vector<double>& prior, const Counts& c,
               const IntegerVector& z, NeighborTable& neighbors) {
        common_tail = 1.;
        if (tails.empty()) return;
        certified = false;
        if (partition_changed) {
            partition_changed = false;
            return;
        }
        if (!bounded) return;
        const int n = z.size();
        if (!ranges_ready) {
            ranges.assign(size_t(groups)*groups,Range{n,0,n,0});
            for (int i=0; i<n; ++i) {
                const auto ties=neighbors.read(z.begin(),i,c.size);
                Range* row=ranges.data()+size_t(z[i])*groups;
                for (int h=0; h<groups; ++h) {
                    row[h].min_out=std::min(row[h].min_out,ties.out[h]);
                    row[h].max_out=std::max(row[h].max_out,ties.out[h]);
                    if (directed) {
                        row[h].min_in=std::min(row[h].min_in,ties.in[h]);
                        row[h].max_in=std::max(row[h].max_in,ties.in[h]);
                    }
                }
            }
            ranges_ready=true;
        }
        common_tail = 0.;
        for (int k=0; k<groups; ++k) {
            tails[k]=1.;
            if (!c.size[k]) continue;
            const size_t base=size_t(k)*groups;
            double gap=R_PosInf;
            for (int j=0; j<groups && gap>12.; ++j) {
                if (k==j) continue;
                double lower=prior[k]-prior[j];
                for (int h=0; h<groups; ++h) {
                    const int m=c.size[h]-(h==k);
                    const auto& r=ranges[base+h];
                    const size_t a=base+h, b=size_t(j)*groups+h;
                    lower+=term(r.min_out,r.max_out,m,yes[a]-yes[b],no[a]-no[b]);
                    if (directed) {
                        const size_t src=size_t(h)*groups;
                        lower+=term(r.min_in,r.max_in,m,yes[src+k]-yes[src+j],no[src+k]-no[src+j]);
                    }
                }
                gap=std::min(gap,lower);
            }
            // The common parameter-magnitude guard in AllocationOdds bounds
            // the roundoff of both reference scores and this sum of <=2*K
            // block terms by less than two log units. Gaps above 12 or 38
            // therefore imply actual gaps above 10 or 36. With at most 31
            // competitors their combined relative mass is <=31*exp(-gap),
            // using the respective actual gap. Each central interval leaves
            // more slack than rounding in the categorical sum and subtraction.
            if (gap>12.) {
                tails[k] = gap>38. ? std::ldexp(1.,-30) : 1./64.;
                certified = true;
            }
            common_tail = std::max(common_tail,tails[k]);
        }
    }
};

enum class SiteCache { none, hashed, binary, radix };

// Update each allocation in Gibbs order, maintaining sufficient statistics after each move.
template<ConditionalCache Cache, SiteCache Sites=SiteCache::none>
void collapsed_sweep(const Network& net, IntegerVector& z, Counts& c, JointScore& score,
                     std::vector<double>& prob,
                     BlockPredictionCache& block_cache, SiteConditionals& sites,
                     NeighborTable& neighbors, PartitionWeights& partition, LowDegreeConditionals& low_degree) {
    if (Cache == ConditionalCache::columns && block_cache.valid.empty()) {
        block_cache.enable_columns(net.directed);
        block_cache.start_mass(c,score);
        if (net.observed_arcs()<=(UINT64_C(1)<<53)) {
            for (int vertex : net.asymmetric_vertices)
                block_cache.asymmetric_labels.push_back(z.begin()+vertex);
        }
    }
    if (Cache==ConditionalCache::general || Cache==ConditionalCache::stable_blocks ||
        Cache==ConditionalCache::sparse_blocks || Cache==ConditionalCache::small_blocks) {
        const int K = c.size.size();
        // Recheck at sweep boundaries; the actual labels are refreshed at every site.
        score.compact_sites = K>=16 && 3*std::count(c.size.begin(),c.size.end(),0)>=K;
        if (score.compact_sites) score.active_neighbors.resize(K);
    }
    constexpr bool direct_binary = Sites == SiteCache::binary;
    const bool ranked = Cache==ConditionalCache::beta_rows && Sites==SiteCache::none &&
                        !score.ranked.entries.empty();
    const bool tracking = Sites == SiteCache::none && partition.recurring.current;
    double* row = direct_binary || Sites == SiteCache::radix || tracking ? nullptr : partition.begin_sweep();
    const int K = direct_binary ? 2 : c.size.size();
    const bool use_incident = K>=16 && net.n<=256 && !net.stores_missing;
    int first_next = -1;
    const int first = row && partition.ready && partition.central_stays ?
                      partition.first_change(z,K,row,first_next) : 0;
    int moves = 0;
    for (int i=first; i<net.n; ++i) {
        if (tracking && partition.recurring.current) {
            i=partition.recurring.first_unresolved(i,z.begin(),first_next);
            if (i==net.n) break;
        }
        const int old = z[i];
        double* saved = tracking ? partition.recurring.weights_for(i) : row;
        // In systematic scan order, the current vertex is the low base-K
        // digit. Its quotient identifies all other labels in their cyclic
        // order. Append the new digit at the high end after each draw.
        unsigned rest = 0;
        if (Sites == SiteCache::radix) {
            rest = sites.rotated_state / static_cast<unsigned>(K);
            saved = sites.direct->weights.data() + (size_t(i)*sites.states_per_site+rest)*K;
        }
        if (direct_binary) saved = sites.binary_at(i);
        else if (Sites == SiteCache::hashed && !row) saved = sites.hashed_at(i);
        bool known = row ? partition.ready : (saved && !std::isnan(saved[0]));
        if (Sites == SiteCache::none && !saved) saved = low_degree.lookup(i,old,z.begin(),known,c.size.data());
        if (row) row += K;
        int next = old;
        if (known) {
            if (first_next >= 0) {
                next = first_next;
                first_next = -1;
            } else next = select_label(saved,K,allocation_uniform(saved[K-1]));
            if (next == old) {
                if (Sites == SiteCache::radix) sites.rotated_state = rest + next*sites.states_per_site;
                continue;
            }
        }
        if (direct_binary && known) {
            sites.move_binary(c,i,old,next);
            z[i] = next;
            sites.state.low ^= UINT64_C(1)<<i;
            ++moves;
            continue;
        }
        const bool isolated = Sites==SiteCache::none && low_degree.isolated(i);
        int local_out[2], local_in[2];
        const auto ties = Cache==ConditionalCache::binary_ratios && net.n<=64 ?
            sites.binary_ties(i,local_out,local_in,net.directed) : (isolated ? low_degree.no_ties() : neighbors.read(z.begin(),i,c.size));
        const bool few_edges = use_incident &&
            net.outgoing[i].size()+(net.directed ? net.incoming[i].size() : 0) <= size_t(K)/4;
        auto adjust_edges = [&](int group, int sign) {
            if (few_edges) move_incident_edges(net,z.begin(),i,c,group,sign);
            else move_edges(c,group,sign,ties.out,ties.in);
        };
        --c.size[old];
        // Column predictions apply the leave-one-out edge correction on read.
        // Commit edge counts only if this vertex actually changes its label.
        if (!isolated && Cache!=ConditionalCache::columns && Cache!=ConditionalCache::binary_ratios) adjust_edges(old,-1);
        if (!known) {
            if (ranked && score.ranked.lookup(i,z.begin(),prob)) {
                // Changing the actual label positions can change the rounded
                // total. Add the restored weights in their original label order.
                const double total = std::accumulate(prob.begin(),prob.end(),0.);
                if (saved) save_weights(prob,total,saved);
                next = select_label(prob.data(),K,allocation_uniform(total));
            } else {
                if (net.directed)
                    collapsed_weights<Cache,true>(c,old,score,ties.out,ties.in,prob,block_cache);
                else
                    collapsed_weights<Cache,false>(c,old,score,ties.out,ties.in,prob,block_cache);
                next = sample_label(prob,saved);
                if (ranked) score.ranked.store(i,z.begin(),c,prob);
            }
            if (tracking && saved && partition.recurring.current) partition.recurring.record_interval(i,old,saved);
        }
        z[i] = next;
        if (Sites == SiteCache::radix) sites.rotated_state = rest + next*sites.states_per_site;
        if (direct_binary) sites.state.low ^= std::uint64_t(old^next) << i;
        else if (Sites == SiteCache::hashed && old != next) sites.update(i,old,next);
        ++c.size[next];
        if (Cache==ConditionalCache::binary_ratios && old!=next) {
            sites.transfer_binary_edges(c,next-old,ties);
            if (Sites==SiteCache::none && net.n<=64) sites.state.low ^= UINT64_C(1)<<i;
        }
        if (Cache!=ConditionalCache::binary_ratios && !isolated && (Cache!=ConditionalCache::columns || old!=next)) {
            if (Cache==ConditionalCache::columns) adjust_edges(old,-1);
            adjust_edges(next,1);
        }
        if (old != next) {
            if (ranked) score.ranked.moved(i,z.begin());
            if (Sites == SiteCache::none) low_degree.moved<true>(i,old,next);
            ++moves;
            if (tracking) partition.recurring.moved(i,old,next);
            row = nullptr;
            neighbors.moved(i,old,next);
        }
        if (Cache == ConditionalCache::columns && old != next) {
            block_cache.invalidate_columns(old,next);
            block_cache.moved_mass(c,score,old,next);
        }
        if (Cache == ConditionalCache::stable_blocks && old != next) {
            block_cache.invalidate(old);
            block_cache.invalidate(next);
        }
    }
    if (row && !partition.ready) partition.central_stays = partition.covers_current_labels(z,K);
    partition.recurring.moves = moves;
    partition.previous_moved = moves > 0;
    partition.ready = row != nullptr;
}

// Validate the cluster count and gamma shapes before computing prior terms.
void check_model(int K, const NumericVector& alpha, double a0) {
    check_K(K);
    if (alpha.size()!=K || !R_finite(sum(alpha)) || !R_finite(2*a0) || !(a0>0))
        stop("invalid prior");
    for (double v : alpha) if (!(v>0)) stop("invalid Dirichlet shape");
}

}

//' Validate adjacency and allocate reusable native network storage
//'
//' @param A Validated binary adjacency matrix.
//' @param directed Whether source and target clusters are ordered.
//' @return Tagged external pointer owned by the current R process.
//' @noRd
// [[Rcpp::export(rng = false)]]
SEXP prepare_network_cpp(SEXP A, bool directed) {
    return XPtr<Network>(new Network(A,directed,true),true,network_tag());
}

//' Validate sparse adjacency and infer direction from reciprocity
//'
//' A matrix has no direction flag. Compare its validated, sorted incoming
//' and outgoing rows, including when those rows describe missing dyads.
//'
//' @param A Binary sparse adjacency in compressed-column dgCMatrix format.
//' @param prepare Whether to retain native adjacency storage for reuse.
//' @return List with directed, drop_zeros and optionally a prepared network pointer.
//' @noRd
// [[Rcpp::export(rng = false)]]
List sparse_network_cpp(const S4& A, bool prepare) {
    std::unique_ptr<Network> net(new Network(A,true,true));
    const bool directed=!net->reciprocal;
    const IntegerVector indices=A.slot("i");
    List result=List::create(_["directed"]=directed,
                             _["drop_zeros"]=std::uint64_t(indices.size())!=net->observed_arcs());
    if (prepare) {
        net->directed=directed;
        if (!directed) {
            net->incoming=NeighborRows();
            net->reciprocal=false;
        }
        result["prepared"]=XPtr<Network>(net.release(),true,network_tag());
    }
    return result;
}

//' Enumerate the edges stored in a prepared network
//'
//' Emit source-major endpoints in the dense igraph constructor's edge order.
//'
//' @param pointer External pointer returned by native network preparation in this R process.
//' @return Interleaved one-based endpoints in source-major order for igraph.
//' @noRd
// [[Rcpp::export(rng = false)]]
IntegerVector network_endpoints_cpp(SEXP pointer) {
    const auto graph=checked_network(pointer);
    if (!graph.get()) stop("Unavailable prepared network");
    const auto& net=*graph;
    const auto arcs=net.observed_arcs();
    if (arcs>std::uint64_t(R_XLEN_T_MAX)/(net.directed ? 2 : 1))
        stop("Edge list exceeds the vector length limit");
    IntegerVector edges=no_init(static_cast<R_xlen_t>(arcs)*(net.directed ? 2 : 1));
    int* next=edges.begin();
    for (int i=0; i<net.n; ++i) {
        if (i%256==0) checkUserInterrupt();
        const auto& row=net.outgoing[i];
        const int first=net.directed ? 0 : i+1;
        if (net.stores_missing) {
            auto gap=std::lower_bound(row.begin(),row.end(),first);
            for (int j=first; j<net.n; ++j) {
                if (gap!=row.end() && *gap==j) { ++gap; continue; }
                if (i!=j) { *next++=i+1; *next++=j+1; }
            }
        } else {
            auto neighbor=net.directed ? row.begin() : std::lower_bound(row.begin(),row.end(),first);
            for (; neighbor!=row.end(); ++neighbor) { *next++=i+1; *next++=*neighbor+1; }
        }
    }
    return edges;
}

//' Release the native storage owned by a prepared network
//'
//' @param pointer External pointer returned by native network preparation in this R process.
//' @return NULL, invisibly. The released pointer can no longer supply a network.
//' @noRd
// [[Rcpp::export(rng = false)]]
void release_network_cpp(SEXP pointer) {
    checked_network(pointer).release();
}

//' Compress marginal empty-label frequencies for Nobile's identity
//'
//' Nobile uses each label's presence frequency. Write its occurrences into
//' consecutive slots in column-major order. Each run is at most one column
//' long, so it visits distinct rows even when it wraps to the next column.
//'
//' @param empty Integer counts of retained sweeps in which each cluster was empty.
//' @param draws Number of retained sweeps.
//' @return Synthetic integer matrix preserving per-label occupancy proportions, not the
//'   chronological sequence.
//' @noRd
// [[Rcpp::export(rng = false)]]
IntegerMatrix nobile_presence_cpp(const IntegerVector& empty, int draws) {
    if (draws < 1 || !empty.size() || empty.size()>INT_MAX) stop("invalid draw or cluster count");
    int divisor = draws;
    std::int64_t entries = 0;
    for (int missing : empty) {
        if (missing < 0 || missing > draws) stop("invalid empty-cluster count");
        const int present = draws-missing;
        entries += present;
        // A common divisor reduces the rows without changing any frequency.
        for (int x = present; divisor > 1 && x > 0;) {
            const int remainder = divisor % x;
            divisor = x;
            x = remainder;
        }
    }
    if (entries < draws) stop("expected an occupied cluster in every draw");
    const int rows = draws/divisor;
    const int cols = static_cast<int>((entries+draws-1)/draws);
    if (std::int64_t(rows)*cols > R_XLEN_T_MAX) stop("occupancy table is too large");
    IntegerMatrix labels = no_init_matrix(rows,cols);
    int* next = labels.begin();
    for (R_xlen_t g=0; g<empty.size(); ++g)
        next = std::fill_n(next,(draws-empty[g])/divisor,static_cast<int>(g));
    // Pad the partial last column with a label already present in that row.
    const auto padding = labels.end()-next;
    std::copy_n(labels.begin()+rows-padding,padding,next);
    return labels;
}

//' Identify which labels occur in each saved allocation
//'
//' @param samples List of retained zero-based allocations in sweep order.
//' @param groups Number of clusters.
//' @return Draw-by-cluster matrix of labels, with unused slots filled by an occupied label
//'   from that draw.
//' @noRd
// [[Rcpp::export(rng = false)]]
IntegerMatrix occupied_labels_cpp(List samples, int groups) {
    if (groups < 1) stop("expected at least one cluster");
    IntegerMatrix labels(samples.size(),groups);
    std::vector<R_xlen_t> last_seen(groups,-1);
    for (R_xlen_t s = 0; s < samples.size(); ++s) {
        if (s % 256 == 0) checkUserInterrupt();
        if (s > 0 && VECTOR_ELT(samples,s) == VECTOR_ELT(samples,s-1)) {
            for (int h = 0; h < groups; ++h) labels(s,h) = labels(s-1,h);
            continue;
        }
        IntegerVector draw = samples[s];
        if (!draw.size()) stop("expected a nonempty allocation");
        int occupied = 0;
        for (int label : draw) {
            if (label < 0 || label >= groups) stop("invalid cluster label");
            if (last_seen[label] != s) {
                last_seen[label] = s;
                if (++occupied == groups) break;
            }
        }
        // Fill unused columns with a label already present in this draw.
        for (int h = 0; h < groups; ++h)
            labels(s,h) = last_seen[h] == s ? h : draw[0];
    }
    return labels;
}

//' Validate a dense loop-free adjacency and check symmetry
//'
//' @param A Validated binary adjacency matrix.
//' @return TRUE if at least one pair has unequal forward and reverse entries.
//' @noRd
// [[Rcpp::export(rng = false)]]
bool adjacency_directed_cpp(SEXP A) {
    switch (TYPEOF(A)) {
    case REALSXP: return infer_direction(NumericMatrix(A));
    case INTSXP:  return infer_direction(IntegerMatrix(A));
    case LGLSXP:  return infer_direction(LogicalMatrix(A));
    default: stop("Expected a numeric, integer or logical adjacency matrix");
    }
}

// A distinct row prefix already proves that K-means has enough centers.
// For an ordinary dense graph, inspecting a small binary submatrix usually
// proves this without constructing neighbor lists for the entire graph.
template<int Type>
bool many_profiles(const Matrix<Type>& A, int limit) {
    if (limit>32 || A.nrow()<=limit || A.nrow()!=A.ncol()) return false;
    const int width = std::min(A.ncol(),64);
    std::array<std::uint64_t,64> keys{};
    const int rows = std::min(A.nrow(),static_cast<int>(keys.size()));
    for (int j=0; j<width; ++j) {
        const auto* column = A.begin()+size_t(j)*A.nrow();
        for (int i=0; i<rows; ++i)
            keys[i] = (keys[i]<<1) | (column[i]!=0);
    }
    // A row difference proves distinctness for both choices of profile.
    // The full check below also distinguishes incoming edges when needed.
    std::sort(keys.begin(),keys.begin()+rows);
    return std::unique(keys.begin(),keys.begin()+rows)-keys.begin()>limit;
}

//' Identify identical adjacency profiles up to a distinct-count limit
//'
//' Labels index unique profiles in order of first appearance, as in unique(x).
//' Return NULL once there are more profiles than all requested cluster counts.
//'
//' @param A Validated binary adjacency matrix.
//' @param both Whether to use incoming features as well as outgoing features.
//' @param limit Largest number of distinct profiles to identify explicitly.
//' @return Zero-based class per vertex or NULL if the limit is exceeded.
//' @noRd
// [[Rcpp::export(rng = false)]]
SEXP profile_classes_cpp(SEXP A, bool both, int limit) {
    if (limit<1) return R_NilValue;
    if (!Rf_isS4(A)) {
        switch (TYPEOF(A)) {
        case REALSXP: if (many_profiles(NumericMatrix(A),limit)) return R_NilValue; break;
        case INTSXP:  if (many_profiles(IntegerMatrix(A),limit)) return R_NilValue; break;
        case LGLSXP:  if (many_profiles(LogicalMatrix(A),limit)) return R_NilValue; break;
        }
    }
    Network net(A,true);
    auto less = [&](int i, int j) {
        const auto& left = net.outgoing[i];
        const auto& right = net.outgoing[j];
        if (left != right) return left < right;
        return both && net.incoming[i] < net.incoming[j];
    };
    std::map<int,int,decltype(less)> profiles(less);
    IntegerVector classes(net.n);
    for (int i=0; i<net.n; ++i) {
        const auto entry = profiles.emplace(i,static_cast<int>(profiles.size()));
        if (static_cast<int>(profiles.size())>limit) return R_NilValue;
        classes[i] = entry.first->second;
    }
    return classes;
}

//' Compute Euclidean distances between binary node profiles
//'
//' Euclidean distances between binary adjacency profiles in R's dist ordering.
//'
//' @param A Validated binary adjacency matrix.
//' @param both Whether to use incoming features as well as outgoing features.
//' @return Numeric lower-triangle vector in R dist order.
//' @noRd
// [[Rcpp::export(rng = false)]]
NumericVector profile_distances_cpp(SEXP A, bool both) {
    Network net(A,true);
    const int n = net.n;
    if (n > 65536) stop("Ward initialization exceeds the hclust limit of 65536 vertices");
    const size_t pairs = size_t(n)*(n-1)/2;
    const size_t words = (size_t(n)+63)/64;
    NumericVector distances(static_cast<R_xlen_t>(pairs));
    double* out = distances.begin();
    std::vector<size_t> offset(n);
    std::vector<int> degree(n);
    double wedges = 0.;
    for (int i=0; i<n; ++i) {
        offset[i] = size_t(i)*(2*size_t(n)-i-1)/2;
        const double incoming = net.incoming[i].size(), outgoing = net.outgoing[i].size();
        degree[i] = int(outgoing) + (both ? int(incoming) : 0);
        wedges += incoming*(incoming-1)/2;
        if (both) wedges += outgoing*(outgoing-1)/2;
    }
    if (wedges < 0.25*double(pairs)*words*(both ? 2 : 1)) {
        // Count common ones two rows at a time for each nonzero column.
        auto add_shared = [&](const NeighborRange& rows) {
            for (size_t k=0; k<rows.size(); ++k) {
                const int i = rows[k];
                for (size_t h=k+1; h<rows.size(); ++h)
                    ++out[offset[i] + (rows[h]-i-1)];
            }
        };
        for (int i=0; i<n; ++i) {
            if (i%64 == 0) checkUserInterrupt();
            add_shared(net.incoming[i]);
            if (both) add_shared(net.outgoing[i]);
        }
        for (int i=0; i<n; ++i) {
            if (i%64 == 0) checkUserInterrupt();
            for (int j=i+1; j<n; ++j,++out)
                *out = std::sqrt(degree[i]+degree[j]-2.*(*out));
        }
    } else {
        const size_t stride = words*(both ? 2 : 1);
        std::vector<std::uint64_t> rows(size_t(n)*stride);
        for (int i=0; i<n; ++i) {
            auto* row = rows.data()+size_t(i)*stride;
            for (int j : net.outgoing[i]) row[j/64] |= UINT64_C(1) << (j%64);
            if (both) for (int j : net.incoming[i]) row[words+j/64] |= UINT64_C(1) << (j%64);
        }
        for (int i=0; i<n; ++i) {
            if (i%16 == 0) checkUserInterrupt();
            const auto* row = rows.data()+size_t(i)*stride;
            for (int j=i+1; j<n; ++j) {
                const auto* other = rows.data()+size_t(j)*stride;
                int different = 0;
                for (size_t k=0; k<stride; ++k)
                    different += std::bitset<64>(row[k]^other[k]).count();
                *out++ = std::sqrt(double(different));
            }
        }
    }
    return distances;
}

//' Count vertices, observed ties and possible dyads by cluster
//'
//' Summarize a single partition with the sampler's loop-free dyad convention.
//'
//' @param A Dense or sparse adjacency matrix, or a prepared network pointer with matching
//'   direction.
//' @param K Number of clusters.
//' @param z Zero-based cluster assignment per vertex.
//' @param directed Whether source and target clusters are ordered.
//' @return List of cluster sizes and source-by-target matrices of observed and possible ties.
//' @noRd
// [[Rcpp::export]]
List block_summary_cpp(SEXP A, int K, const IntegerVector& z, bool directed) {
    check_K(K);
    NetworkInput input(A,directed);
    const Network& net = *input.graph;
    if (z.size() != net.n) stop("Expected one group label per vertex");
    for (int g : z) if (g < 0 || g >= K) stop("Invalid group label");
    Counts counts(K, directed);
    counts.count(net, z);
    NumericMatrix possible(K, K);
    for (int g = 0; g < K; ++g) {
        for (int h = 0; h < K; ++h) {
            possible(g,h) = counts.dyads(g,h);
            if (!directed && g > h) counts.edges(g,h) = counts.edges(h,g);
        }
    }
    return List::create(_["size"]=counts.size, _["edges"]=counts.observed, _["possible"]=possible);
}

// Require a whole zero-based label within the configured cluster range.
template<typename T>
int allocation_label(T g, int K) {
    if (g < 0 || g >= K || (!std::is_integral<T>::value && !(g == std::floor(g))))
        stop("Labels must be integers between zero and G - 1");
    return static_cast<int>(g);
}

// If all but a few columns are constant, the changing labels form an
// exact base-K key. Each slot stores the row whose score was computed.
template<int Type>
std::vector<int> allocation_index(const Matrix<Type>& labels, int K, std::vector<int>& active) {
    const int S = labels.nrow();
    if (S < 128) return {};
    const int limit = static_cast<int>(std::min(INT64_C(4)*S,INT64_C(262144)));
    int states = 1;
    for (int i=0; i<labels.ncol(); ++i) {
        if (i%256==0) checkUserInterrupt();
        const auto* column = labels.begin()+size_t(i)*S;
        if (std::memcmp(column,column+1,(S-1)*sizeof(*column))==0) continue;
        if (states > limit/K) return {};
        states *= K;
        active.push_back(i);
    }
    return std::vector<int>(states,-1);
}

// Evaluate collapsed log joint masses for the rows of an allocation matrix.
template<int Type>
NumericVector score_allocations(const Network& net, int K, const Matrix<Type>& labels,
                                const NumericVector& alpha, double a0) {
    if (labels.ncol() != net.n) stop("Each allocation needs one label per vertex");
    const bool directed = net.directed;
    const int S = labels.nrow();
    NumericVector scores(S);
    if (!S) return scores;
    checkUserInterrupt();
    Counts counts(K,directed);
    JointScore score(alpha,a0,net);
    IntegerVector z(net.n);
    for (int i=0; i<net.n; ++i) z[i] = allocation_label(labels(0,i),K);
    counts.count(net,z);
    scores[0] = score(counts);
    if (S==1) return scores;
    std::vector<int> active;
    auto first = allocation_index(labels,K,active);
    if (!first.empty()) {
        int key = 0;
        for (int i : active) key = key*K+z[i];
        first[key] = 0;
        if (active.empty()) {
            std::fill(scores.begin()+1,scores.end(),scores[0]);
            return scores;
        }
    }
    IntegerVector next = clone(z);
    std::vector<int> changed, hits(K), received(directed ? K : 0);
    const std::uint64_t update_budget = (net.n + net.arcs/(directed ? 1 : 2))/4;
    int current = 0;
    for (int s=1; s<S; ++s) {
        if ((s-1)%128==0) {
            checkUserInterrupt();
            if (first.empty()) {
                // In column-major storage a single comparison proves every
                // draw in this batch has the current label at this vertex.
                active.clear();
                const int width = std::min(128,S-s);
                for (int i=0; i<net.n; ++i) {
                    const auto* column = labels.begin()+size_t(i)*S+s;
                    if (column[0]!=z[i] || std::memcmp(column,column+1,(width-1)*sizeof(*column))!=0)
                        active.push_back(i);
                    else next[i] = z[i];
                }
            }
        }
        bool recount = false;
        int key = 0;
        std::uint64_t work = 0;
        changed.clear();
        for (int i : active) {
            next[i] = allocation_label(labels.begin()[size_t(i)*S+s],K);
            if (!first.empty()) key = key*K+next[i];
            if (!recount && next[i] != z[i]) {
                changed.push_back(i);
                const size_t incident = net.outgoing[i].size() + (directed ? net.incoming[i].size() : 0);
                work += 1 + incident + (incident || net.stores_missing ? K : 0);
                recount = work > update_budget;
            }
        }
        if (!first.empty()) {
            if (first[key]>=0) {
                scores[s] = scores[first[key]];
                continue;
            }
            first[key] = s;
        }
        if (recount) {
            std::swap(z,next);
            counts.count(net,z);
        } else if (changed.empty()) {
            scores[s] = scores[current];
            continue;
        } else {
            // Apply adjacent relabellings sequentially so edges joining two
            // changed vertices end up in the same block as in a full recount.
            for (int i : changed) {
                const int old = z[i], target = next[i];
                if (net.stores_missing || !net.outgoing[i].empty() || (directed && !net.incoming[i].empty())) {
                    count_neighbors(net.outgoing[i],z.begin(),hits);
                    if (directed && !net.reciprocal) count_neighbors(net.incoming[i],z.begin(),received);
                    if (net.stores_missing)
                        complement_ties(counts.size,old,hits.data(),received.data(),hits.data(),
                                        directed && !net.reciprocal ? received.data() : nullptr);
                    const int* incoming = net.reciprocal ? hits.data() : received.data();
                    move_edges(counts,old,-1,hits.data(),incoming);
                    move_edges(counts,target,1,hits.data(),incoming);
                }
                --counts.size[old];
                ++counts.size[target];
                z[i] = target;
            }
        }
        scores[s] = score(counts);
        current = s;
    }
    return scores;
}


//' Score complete allocations under the collapsed block model
//'
//' Score arbitrary allocations using the same collapsed mass as the sampler.
//'
//' @param A Dense or sparse adjacency matrix, or a prepared network pointer with matching
//'   direction.
//' @param K Number of clusters.
//' @param labels Draw-by-node matrix of integer-valued zero-based labels.
//' @param alpha Vector of Dirichlet shapes in cluster-label order.
//' @param a0 Common positive shape of the symmetric beta prior for block probabilities.
//' @param directed Whether source and target clusters are ordered.
//' @return Natural log joint mass of graph and labels for each matrix row, including prior
//'   normalizers.
//' @noRd
// [[Rcpp::export]]
NumericVector log_posterior_cpp(SEXP A, int K, SEXP labels, const NumericVector& alpha,
                                double a0, bool directed) {
    check_model(K,alpha,a0);
    NetworkInput input(A,directed);
    if (TYPEOF(labels)==INTSXP)
        return score_allocations(*input.graph,K,IntegerMatrix(labels),alpha,a0);
    return score_allocations(*input.graph,K,NumericMatrix(labels),alpha,a0);
}

//' Run Bernoulli block-model Gibbs sweeps in vertex order
//'
//' Both kernels retain full post-sweep allocations.
//' Return post-sweep labels and their matching collapsed log posterior.
//'
//' @param A Dense or sparse adjacency matrix, or a prepared network pointer with matching
//'   direction.
//' @param K Number of clusters.
//' @param draws Number of retained sweeps.
//' @param start Zero-based initial label vector in fitted vertex order.
//' @param alpha Vector of Dirichlet shapes in cluster-label order.
//' @param a0 Common positive shape of the symmetric beta prior for block probabilities.
//' @param directed Whether source and target clusters are ordered.
//' @param burnin Number of initial sweeps to discard.
//' @param progress Optional callback for completed sweeps.
//' @param collapsed Whether to integrate out block probabilities and proportions during the
//'   updates.
//' @param keep_parameters Whether to retain proportions and block probabilities for
//'   uncollapsed draws.
//' @param capture_allocation_rng Whether to record the RNG state before the final parameter
//'   draw.
//' @return List of retained allocations, collapsed scores, occupied counts per draw and empty
//'   counts per label, with optional parameter draws and RNG checkpoint.
//' @noRd
// [[Rcpp::export]]
List gibbs_cpp(SEXP A, int K, int draws, const IntegerVector& start,
                      const NumericVector& alpha, double a0, bool directed=false, int burnin=0,
                      Nullable<Function> progress=R_NilValue, bool collapsed=true, bool keep_parameters=true,
                      bool capture_allocation_rng=false) {
    check_model(K,alpha,a0);
    NetworkInput input(A,directed,true);
    const Network& net = *input.graph;
    if (draws < 1 || burnin < 0 || burnin > INT_MAX-draws || start.size()!=net.n) stop("invalid chain dimensions");
    for (int g : start) if (g<0 || g>=K) stop("invalid initial label");
    Counts counts(K,directed);
    JointScore score(alpha,a0,net,collapsed ? burnin+draws : 0);
    IntegerVector z=clone(start);
    NumericVector lp(draws);
    IntegerVector occupied(draws), empty(K);
    std::vector<double> log_weight(K), prob(K);
    std::vector<double> log_absent(collapsed ? 0 : size_t(K)*K), log_present(log_absent.size());
    // Store both orientations for contiguous candidate weights in directed sweeps.
    std::vector<double> out_present(directed ? log_present.size() : 0), out_absent(out_present.size());
    const ConditionalLikelihood likelihood{K,log_present.data(),log_absent.data(),
                                          out_present.data(),out_absent.data()};
    const auto sum_likelihood = directed ? ConditionalLikelihood::choose<true>(net.n,K) :
                                           ConditionalLikelihood::choose<false>(net.n,K);
    const bool save = !collapsed && keep_parameters;
    NumericMatrix proportions(save ? draws : 0, save ? K : 0);
    NumericVector edges;
    if (save) edges = NumericVector(Dimension(K,K,draws));
    auto draw_parameters = [&]() {
        for (int g = 0; g < K; ++g) {
            // The common normalizer of the Dirichlet gamma draws cancels.
            log_weight[g] = log_gamma_draw(counts.size[g] + alpha[g]);
            for (int h = (directed ? 0 : g); h < K; ++h) {
                double e = counts.edges(g,h);
                // Independent gammas give a beta draw on normalization.
                // Compute both log probabilities without subtracting from one.
                draw_log_beta(e+a0,counts.dyads(g,h)-e+a0,
                              log_present[size_t(g)*K+h],log_absent[size_t(g)*K+h]);
                if (directed) {
                    out_present[size_t(h)*K+g] = log_present[size_t(g)*K+h];
                    out_absent[size_t(h)*K+g] = log_absent[size_t(g)*K+h];
                } else {
                    log_present[size_t(h)*K+g] = log_present[size_t(g)*K+h];
                    log_absent[size_t(h)*K+g] = log_absent[size_t(g)*K+h];
                }
            }
        }
    };
    auto store_parameters = [&](int s) {
        double largest = *std::max_element(log_weight.begin(),log_weight.end());
        double total = 0.;
        for (int g=0; g<K; ++g) {
            proportions(s,g) = std::exp(log_weight[g]-largest);
            total += proportions(s,g);
        }
        double* slice = edges.begin()+size_t(s)*K*K;
        for (int g=0; g<K; ++g) {
            proportions(s,g) /= total;
            // Each undirected pair shares one beta draw and one conversion
            // from its log probability. Earlier rows already hold the mirror.
            for (int h=directed ? 0 : g; h<K; ++h) {
                double p = std::exp(log_present[size_t(g)*K+h]);
                if (!std::isfinite(p))
                    stop("Cannot represent Gibbs allocation weights or parameter draws at machine precision; check the prior shapes");
                slice[size_t(h)*K+g] = p;
            }
            if (!directed)
                for (int h=0; h<g; ++h) slice[size_t(h)*K+g] = slice[size_t(g)*K+h];
        }
    };
    // Uniform-block ratios are keyed by sizes, and the general prediction
    // cache checks the edge counts for exceptions. Both survive label moves.
    const bool cache_blocks = collapsed && net.n>=64 && !score.row_stride && score.uniform_ratios.empty();
    BlockPredictionCache block_cache(K,directed,cache_blocks);
    // Prefer a complete base-K table when it fits. Otherwise symmetric
    // priors permit reuse across different label numbers in the same order.
    const bool ranked = score.row_stride && net.n<=8 && K>=3 &&
        (burnin+draws>=512 || (net.n<=7 && K>=12)) &&
        std::all_of(alpha.begin()+1,alpha.end(),[&](double value){ return value==alpha[0]; });
    SiteConditionals sites(z,collapsed ? K : 0,burnin+draws,score.row_stride!=0,ranked,*score.table,alpha);
    if (ranked && !sites.direct) score.ranked.enable(z);
    NeighborTable neighbors(net,K,z,collapsed);
    PartitionWeights partition(net.n,K,collapsed && !sites.direct, burnin+draws);
    auto regular_sweep = &collapsed_sweep<ConditionalCache::general>;
    auto memoized_sweep = &collapsed_sweep<ConditionalCache::general,SiteCache::hashed>;
    // Sparse graphs reuse the same small incident counts across candidate
    // labels even at four directed clusters or five undirected clusters.
    const bool sparse_columns = net.n>=512 && K>=(directed ? 4 : 5) &&
        !net.stores_missing && net.arcs<=std::uint64_t(net.n)*32;
    if (collapsed && K==2 && net.n>=17 && net.n<=32768 && burnin+draws>=128) {
        score.prepare_binary(directed);
        regular_sweep = &collapsed_sweep<ConditionalCache::binary_ratios>;
        memoized_sweep = &collapsed_sweep<ConditionalCache::binary_ratios,SiteCache::hashed>;
    } else if (score.row_stride) {
        regular_sweep = &collapsed_sweep<ConditionalCache::beta_rows>;
        memoized_sweep = &collapsed_sweep<ConditionalCache::beta_rows,SiteCache::hashed>;
    } else if (!score.small_ratios.empty()) {
        regular_sweep = &collapsed_sweep<ConditionalCache::small_blocks>;
        memoized_sweep = &collapsed_sweep<ConditionalCache::small_blocks,SiteCache::hashed>;
    } else if (!score.uniform_ratios.empty()) {
        regular_sweep = &collapsed_sweep<ConditionalCache::sparse_blocks>;
        memoized_sweep = &collapsed_sweep<ConditionalCache::sparse_blocks,SiteCache::hashed>;
    } else if (!block_cache.values.empty() && (K>=6 || sparse_columns) && net.n>=128 && net.n>=8*K) {
        regular_sweep = &collapsed_sweep<ConditionalCache::columns>;
    } else if (!block_cache.values.empty()) {
        regular_sweep = &collapsed_sweep<ConditionalCache::stable_blocks>;
        memoized_sweep = &collapsed_sweep<ConditionalCache::stable_blocks,SiteCache::hashed>;
    }
    // Bound the workspace and skip short or dense networks, where few
    // clusters precede the first incident tie.
    std::vector<double> prefix;
    if (!collapsed && !net.stores_missing && net.n >= 128 && K >= 4 && K <= 128) {
        if (net.arcs <= size_t(net.n)*K*2) prefix.resize((size_t(K)+1)*K);
    }
    // After a complete sweep both the binary mask and the rotated base-K
    // index encode the full allocation in original vertex order.
    bool direct_index = static_cast<bool>(sites.direct);
    // After 128 sweeps, expand only if at least a quarter of all site
    // updates missed the small hash table. Quiet sweeps can bypass it entirely.
    const int examine_hits = collapsed && !direct_index &&
        SiteConditionals::can_expand(net.n,K,burnin+draws) ? 127 : -1;
    const unsigned retained_states = direct_index || examine_hits>=0 ? 0 :
        retained_partition_count(net.n,K,draws);
    std::vector<int> draw_index(direct_index ? K*sites.per_vertex : retained_states,-1);
    if (!score.binary_masses.empty() && net.n<=64) sites.prepare_binary_edges(net);
    if (sites.states_per_site) {
        // The small graphs that fit the radix table use the beta rows.
        memoized_sweep = &collapsed_sweep<ConditionalCache::beta_rows,SiteCache::radix>;
    } else if (direct_index) {
        sites.prepare_binary_edges(net);
        memoized_sweep = &collapsed_sweep<ConditionalCache::general,SiteCache::binary>;
    }
    counts.count(net,z,neighbors.adjacency ? neighbors.members.data() : nullptr);
    LowDegreeConditionals low_degree(net,K,counts.size,!collapsed);
    AllocationOdds odds(net,K,!collapsed);
    PartitionOdds cluster_odds(net,K,!collapsed);
    const MissingDyads gaps(net,K,!collapsed);
    List samples(draws);
    const int interval = std::max(1, (burnin + draws) / 100);
    int next_update = progress.isNotNull() ? interval : INT_MAX;
    for (int s=0;s<burnin+draws;++s) {
        if (s == next_update) {
            Function report(progress.get());
            report(s);
            next_update += std::min(interval, INT_MAX - next_update);
        }
        if (s % 256 == 0) checkUserInterrupt();
        // A successful first sweep checks every conditional weight. With one
        // cluster the partition then stays fixed and each relative weight is one.
        const bool fixed_single_cluster = collapsed && K == 1 && s > 0;
        if (!fixed_single_cluster) neighbors.begin_sweep(z.begin());
        bool allocation_changed;
        if (fixed_single_cluster) {
            for (int i=0; i<net.n; ++i) allocation_uniform();
            allocation_changed = false;
        } else if (collapsed) {
            partition.recurring.begin_sweep();
            auto sweep = sites.enabled() ? memoized_sweep : regular_sweep;
            sweep(net,z,counts,score,prob,block_cache,sites,neighbors,partition,low_degree);
            allocation_changed = partition.previous_moved;
            if (s==examine_hits && sites.probes-sites.hits>=size_t(net.n)*32) {
                sites.expand(net,*score.table,alpha);
                draw_index.assign(2*sites.per_vertex,-1);
                direct_index = true;
                memoized_sweep = &collapsed_sweep<ConditionalCache::general,SiteCache::binary>;
            }
            if (!sites.keys.empty()) sites.finish_sweep(net.n);
        } else {
            allocation_changed = false;
            draw_parameters();
            low_degree.new_parameters();
            const bool bounded = odds.reset(log_present,log_absent,log_weight);
            cluster_odds.reset(bounded,log_present,log_absent,log_weight,counts,z,neighbors);
            int conditional_sites = net.n;
            if (K==1) {
                // All categorical weights normalize to one if the single log
                // score is finite. Preserve the full path for extreme shapes.
                const double limit = std::numeric_limits<double>::max()/(8.*net.n);
                if (std::abs(log_weight[0])<=limit && std::abs(log_present[0])<=limit &&
                    std::abs(log_absent[0])<=limit) conditional_sites = 0;
            }
            // This draw is conditional on the preceding post-sweep allocation.
            if (save && s > burnin) store_parameters(s-burnin-1);
            const bool use_prefix = !prefix.empty();
            int depth = 0;
            if (use_prefix) std::copy(log_weight.begin(),log_weight.end(),prefix.begin());
            if (conditional_sites==0) for (int i=0; i<net.n; ++i) allocation_uniform();
            // The intersection of the occupied clusters' certified intervals
            // applies at every vertex until a move. Stop at the first tail
            // and pass its uniform to that same vertex in the ordinary scan.
            int first_site = 0;
            double first_unit = -1.;
            if (cluster_odds.common_tail < 1.) {
                const double tail = cluster_odds.common_tail;
                for (; first_site < conditional_sites; ++first_site) {
                    const double u = allocation_uniform();
                    if (!(u>=tail && u<=1.-tail)) {
                        first_unit = u;
                        break;
                    }
                }
            }
            for (int i = first_site; i < conditional_sites; ++i) {
                const int old = z[i];
                double unit = i==first_site ? first_unit : -1.;
                if (cluster_odds.certified && cluster_odds.tails[old]<1.) {
                    if (unit<0.) unit = allocation_uniform();
                    const double tail = cluster_odds.tails[old];
                    // In the tails the same uniform goes to the ordinary draw.
                    if (unit>=tail && unit<=1.-tail) continue;
                }
                bool known = false;
                double* saved = low_degree.lookup(i,old,z.begin(),known,counts.size.data());
                int g = old;
                if (known) {
                    const double u = unit<0. ? allocation_uniform(saved[K-1]) : unit*saved[K-1];
                    g = select_label(saved,K,u);
                    if (g == old) continue;
                }
                const bool isolated = low_degree.isolated(i);
                // For a vertex incident to every other vertex, the tie counts
                // in either direction are exactly the leave-one-out sizes below.
                const bool all_present = gaps.enabled && (gaps.incident.empty() || !gaps.incident[i]);
                const auto sizes = counts.size.data();
                const auto ties = all_present ? NeighborTable::Ties{sizes,sizes} :
                    isolated ? low_degree.no_ties() : neighbors.read(z.begin(),i,counts.size);
                --counts.size[old];
                if (!known) {
                    if (unit<0. && !saved && odds.separates(i,old,counts.size[old],ties)) {
                        unit = allocation_uniform();
                        if (central_uniform(unit)) {
                            ++counts.size[old];
                            continue;
                        }
                    }
                    const double* initial = log_weight.data();
                    int first = 0;
                    if (use_prefix) {
                        // Earlier clusters have neither incident ties nor the removed vertex.
                        while (first < old && !ties.out[first] && (!directed || !ties.in[first])) ++first;
                        while (depth < first) {
                            const int h = depth++;
                            const size_t base = size_t(h)*K;
                            double* next = prefix.data()+base+K;
                            std::copy_n(prefix.data()+base,K,next);
                            if (counts.size[h]) {
                                if (directed) likelihood.add<true>(next,K,h,0,counts.size[h],0,0);
                                else likelihood.add<false>(next,K,h,0,counts.size[h],0,0);
                            }
                        }
                        initial = prefix.data()+size_t(first)*K;
                    }
                    (likelihood.*sum_likelihood)(first,counts.size.data(),ties,initial,prob.data());
                    g = net.n<64 ? sample_label(prob,saved) : draw_uncollapsed_label(prob,saved,old,unit);
                }
                z[i] = g;
                ++counts.size[g];
                if (old != g) {
                    low_degree.moved<false>(i,old,g);
                    allocation_changed = true;
                    cluster_odds.moved();
                    if (!isolated && !gaps.enabled) {
                        if (K==2 && net.n<=32768) {
                            SiteConditionals::transfer_binary_edges(counts,g-old,ties);
                        } else {
                            move_edges(counts,old,-1,ties.out,ties.in);
                            move_edges(counts,g,1,ties.out,ties.in);
                        }
                    }
                    // Row d sums clusters [0,d). A move first affects the
                    // term at min(old,g), so earlier rows remain valid.
                    depth = std::min(depth,std::min(old,g));
                    neighbors.moved(i,old,g);
                }
            }
            if (allocation_changed && gaps.enabled) gaps.count(counts,z);
        }
        if (s < burnin) continue;
        int absent=0;
        for (int h=0;h<K;++h) {
            const int missing = counts.size[h]==0;
            empty[h] += missing;
            absent += missing;
        }
        const int used=K-absent;
        occupied[s-burnin] = used;
        // R shares the stored matrix until a caller modifies it. Each sweep
        // still contributes its own list entry, occupancy and posterior score.
        if (!allocation_changed && s > burnin) {
            samples[s-burnin] = VECTOR_ELT(samples,s-burnin-1);
            lp[s-burnin] = lp[s-burnin-1];
            continue;
        }
        // The same labelled allocation also has the same joint log density.
        const int known_draw = partition.recurring.retained_draw(s-burnin);
        if (known_draw >= 0) {
            samples[s-burnin] = VECTOR_ELT(samples,known_draw);
            lp[s-burnin] = lp[known_draw];
            continue;
        }
        if (!draw_index.empty()) {
            size_t key;
            if (direct_index) key = sites.states_per_site ? sites.rotated_state : sites.state.low;
            else if (K==2 && neighbors.masks) key = neighbors.members[1];
            else {
                key = 0;
                for (int label : z) key = key*K + label;
            }
            int& previous = draw_index[key];
            if (previous >= 0) {
                samples[s-burnin] = VECTOR_ELT(samples,previous);
                lp[s-burnin] = lp[previous];
                continue;
            }
            previous = s-burnin;
        }
        IntegerMatrix row(1,net.n);
        std::copy(z.begin(),z.end(),row.begin());
        samples[s-burnin]=row;
        auto evaluate = [&](){ return score(counts,used); };
        lp[s-burnin]=score.ranked.scores.empty() ? evaluate() : score.ranked.retained_score(evaluate);
    }
    List out = List::create(_["clusterList"]=samples,_["lps"]=lp,
                        _["occupied"]=occupied,_["empty"]=empty);
    if (save) {
        if (capture_allocation_rng) {
            // A lower-model call ends here. A full fit draws one more set
            // of parameters. Publish and copy the first endpoint before
            // continuing from the same state to the second endpoint.
            PutRNGstate();
            GetRNGstate();
            IntegerVector state = Environment::global_env()[".Random.seed"];
            out["allocation_rng"] = clone(state);
        }
        draw_parameters();
        store_parameters(draws-1);
        out["parameters"] = List::create(_["proportions"]=proportions,_["edge_probabilities"]=edges);
    }
    return out;
}
