#include <Rcpp.h>
#include <algorithm>
#include <climits>
#include <cstdint>
#include <vector>
using namespace Rcpp;

namespace {
// Extract only the requested columns of A and its transpose as k-means features.
template<int Type>
NumericMatrix dense_columns(const Matrix<Type>& input, const IntegerVector& out, const IntegerVector& in) {
    const int n=input.nrow();
    NumericMatrix matrix=no_init_matrix(n,out.size()+in.size());
    const auto* x=input.begin();
    double* dest=matrix.begin();
    for (R_xlen_t k=0; k<out.size(); ++k) {
        if (k%128==0) checkUserInterrupt();
        std::copy_n(x+size_t(out[k]-1)*n,n,dest+size_t(k)*n);
    }
    dest+=size_t(out.size())*n;
    // Transpose tiles so that both the source and destination fit in cache.
    constexpr int tile=32;
    const int incoming=in.size();
    for (int k=0; k<incoming;) {
        checkUserInterrupt();
        const int stop=k+std::min(tile,incoming-k);
        for (int j=0; j<n;) {
            const int end=j+std::min(tile,n-j);
            for (int h=j; h<end; ++h) {
                const auto* col=x+size_t(h)*n;
                for (int s=k; s<stop; ++s) dest[size_t(s)*n+h]=col[in[s]-1];
            }
            j=end;
        }
        k=stop;
    }
    return matrix;
}

// Keep the CSC indices in R storage. Both consumers visit entries by column.
struct SparseProfiles {
    IntegerVector dims, offsets, rows;
    NumericVector values;
    int n;

    // Borrow the compressed columns and check their dimensions and storage bounds.
    explicit SparseProfiles(const S4& x)
        : dims(x.slot("Dim")), offsets(x.slot("p")), rows(x.slot("i")), values(x.slot("x")) {
        if (!x.is("dgCMatrix") || dims.size()!=2 || dims[0]<1 || dims[0]!=dims[1])
            stop("Invalid sparse profile matrix");
        n=dims[0];
        if (offsets.size()!=R_xlen_t(n)+1 || offsets[0]!=0 ||
            offsets[n]!=rows.size() || values.size()!=rows.size())
            stop("Invalid sparse column storage");
    }

    // Visit stored entries by column so callers can process the graph without densifying it.
    template<typename Column>
    void visit(Column begin_column) const {
        for (int j=0; j<n; ++j) {
            if (j%128==0) checkUserInterrupt();
            const int begin=offsets[j], end=offsets[j+1];
            if (end<begin || end>rows.size()) stop("Invalid sparse column offsets");
            auto put=begin_column(j);
            for (int k=begin; k<end; ++k) {
                const int i=rows[k];
                if (i<0 || i>=n) stop("Invalid sparse row index");
                put(i,values[k]);
            }
        }
    }

    // Write outgoing and incoming features directly into the requested dense submatrix.
    NumericMatrix columns(const IntegerVector& out, const IntegerVector& in) const {
        NumericMatrix matrix(n,out.size()+in.size());
        std::vector<int> dest(n,-1);
        for (R_xlen_t s=0; s<in.size(); ++s) dest[in[s]-1]=out.size()+s;
        R_xlen_t next=0;
        double* data=matrix.begin();
        visit([&](int j) {
            double* col=nullptr;
            if (next<out.size() && out[next]==j+1) col=data+size_t(next++)*n;
            return [&,col,j](int i,double value) {
                if (col) col[i]=value;
                if (dest[i]>=0) data[size_t(dest[i])*n+j]=value;
            };
        });
        return matrix;
    }
};
}

//' Materialize selected outgoing and incoming adjacency columns
//'
//' Prepare outgoing profiles followed by incoming profiles in the original vertex order.
//'
//' @param A Validated binary adjacency matrix.
//' @param outgoing One-based columns to include as outgoing features.
//' @param incoming One-based vertex indices to include as incoming features.
//' @return Dense node-by-feature matrix with outgoing columns first.
//' @noRd
// [[Rcpp::export(rng = false)]]
NumericMatrix profile_columns_cpp(SEXP A, const IntegerVector& outgoing, const IntegerVector& incoming) {
    const IntegerVector dims = Rf_isS4(A) ? R_do_slot(A,Rf_install("Dim")) : Rf_getAttrib(A,R_DimSymbol);
    if (dims.size()!=2 || dims[0]<1 || dims[0]!=dims[1] ||
        outgoing.size()+incoming.size()>INT_MAX) stop("Invalid profile dimensions");
    const int n=dims[0];
    for (const auto* cols : {&outgoing,&incoming}) {
        int last=0;
        for (int j : *cols) {
            if (j<=last || j>n) stop("Invalid profile column");
            last=j;
        }
    }
    if (Rf_isS4(A)) return SparseProfiles(S4(A)).columns(outgoing,incoming);
    if (TYPEOF(A)==INTSXP) return dense_columns(IntegerMatrix(A),outgoing,incoming);
    if (TYPEOF(A)==LGLSXP) return dense_columns(LogicalMatrix(A),outgoing,incoming);
    return dense_columns(NumericMatrix(A),outgoing,incoming);
}

namespace {
// Encode eight binary adjacency entries per byte for exact profile comparisons.
template<int Type>
RawVector dense_signature(const Matrix<Type>& A) {
    const auto* x=A.begin();
    const R_xlen_t length=A.size();
    RawVector out=no_init((length+7)/8);
    R_xlen_t i=0;
    for (; i+8<=length; i+=8) {
        unsigned value=0;
        for (int j=0; j<8; ++j) value |= unsigned(x[i+j]!=0)<<j;
        out[i/8]=static_cast<Rbyte>(value);
    }
    if (i<length) {
        unsigned value=0;
        for (int j=0; i+j<length; ++j) value |= unsigned(x[i+j]!=0)<<j;
        out[i/8]=static_cast<Rbyte>(value);
    }
    return out;
}
}

//' Encode the binary adjacency for exact cache lookup
//'
//' Pack a validated binary adjacency matrix in the same bit order as base::packBits.
//'
//' @param A Validated binary adjacency matrix.
//' @return Raw vector of column-major adjacency bits padded to whole bytes.
//' @noRd
// [[Rcpp::export(rng = false)]]
RawVector profile_signature_cpp(SEXP A) {
    if (TYPEOF(A)==INTSXP) return dense_signature(IntegerMatrix(A));
    if (TYPEOF(A)==LGLSXP) return dense_signature(LogicalMatrix(A));
    if (TYPEOF(A)==REALSXP) return dense_signature(NumericMatrix(A));
    const SparseProfiles sparse{S4(A)};
    const std::uint64_t length=std::uint64_t(sparse.n)*sparse.n;
    if ((length+7)/8>R_XLEN_T_MAX) stop("Profile signature exceeds the vector length limit");
    RawVector out(static_cast<R_xlen_t>((length+7)/8));
    sparse.visit([&](int j) {
        const auto base=std::uint64_t(j)*sparse.n;
        return [&,base](int i,double value) {
            if (value!=0) {
                const auto pos=base+i;
                out[pos/8] |= static_cast<Rbyte>(1u<<(pos%8));
            }
        };
    });
    return out;
}
