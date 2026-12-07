#include <Rcpp.h>
#include <algorithm>

using namespace Rcpp;

namespace {
// Count agreements on selected vertices for each draw after the training offset.
template<int Type>
IntegerVector matches(const Matrix<Type>& draws, const IntegerVector& pivot,
                      const IntegerVector& columns, int start) {
    const int S = draws.nrow();
    if (pivot.size()!=draws.ncol() || start<0 || start>S) stop("Invalid binary profile dimensions");
    IntegerVector result(S-start);
    for (R_xlen_t j=0; j<columns.size(); ++j) {
        if (j%256==0) checkUserInterrupt();
        if (columns[j]<1 || columns[j]>draws.ncol()) stop("Invalid binary profile column");
        const int col = columns[j]-1;
        const auto* values = draws.begin()+size_t(col)*S+start;
        const int label = pivot[col];
        for (int i=0; i<S-start; ++i) result[i] += values[i]==label;
    }
    return result;
}

// For each vertex, record the top draw's label, its frequency and the first dissenting rank.
template<int Type>
List training(const Matrix<Type>& draws, const IntegerVector& order) {
    const int S = draws.nrow(), n = draws.ncol();
    if (!order.size() || order.size()>S) stop("Invalid binary training sample size");
    const int train = order.size();
    for (int rank : order) if (rank<1 || rank>train) stop("Invalid binary training row");
    IntegerVector first(n), count(n);
    NumericVector change(n,R_PosInf);
    for (int j=0; j<n; ++j) {
        if (j%256==0) checkUserInterrupt();
        const auto* col = draws.begin()+size_t(j)*S;
        const int top = col[order[0]-1];
        first[j] = top;
        count[j] = std::count(col,col+train,top);
        if (count[j]<train) {
            for (int k=1; k<train; ++k) if (col[order[k]-1]!=top) {
                change[j] = k+1;
                break;
            }
        }
    }
    return List::create(_["first"]=first,_["count"]=count,_["change"]=change);
}
}

//' Count agreement with the binary pivot after a draw offset
//'
//' Count matches one column at a time without allocating an S by n comparison.
//'
//' @param draws Draw-by-node allocation matrix with zero-based labels.
//' @param pivot Zero-based reference allocation in fitted node order.
//' @param columns One-based indices of the vertex columns to compare.
//' @param start Number of leading draws to skip.
//' @return One integer match count per evaluated draw.
//' @noRd
// [[Rcpp::export(rng = false)]]
IntegerVector binary_matches_cpp(SEXP draws, const IntegerVector& pivot,
                                 const IntegerVector& columns, int start) {
    if (TYPEOF(draws)==INTSXP) return matches(IntegerMatrix(draws),pivot,columns,start);
    return matches(NumericMatrix(draws),pivot,columns,start);
}

//' Summarize label changes along the ranked training draws
//'
//' Only the first new label at each vertex changes the binary truncation set.
//'
//' @param draws Draw-by-node allocation matrix with zero-based labels.
//' @param order One-based permutation of the training rows, from highest to lowest score.
//' @return List of top labels, their frequencies as counts, and first differing ranks
//'   (infinity for fixed nodes).
//' @noRd
// [[Rcpp::export(rng = false)]]
List binary_training_cpp(SEXP draws, const IntegerVector& order) {
    if (TYPEOF(draws)==INTSXP) return training(IntegerMatrix(draws),order);
    return training(NumericMatrix(draws),order);
}

//' Detect a chain that shares a single allocation object
//'
//' Unmoved Gibbs sweeps share their stored allocation with the preceding draw.
//'
//' @param samples List of retained zero-based allocations in sweep order.
//' @return TRUE if the nonempty list references the same R object at every sweep.
//' @noRd
// [[Rcpp::export(rng = false)]]
bool repeated_allocation_cpp(List samples) {
    if (!samples.size()) return false;
    SEXP first = VECTOR_ELT(samples,0);
    for (R_xlen_t s=1; s<samples.size(); ++s)
        if (VECTOR_ELT(samples,s)!=first) return false;
    return true;
}
