#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
// [[Rcpp::plugins(cpp17,openmp)]]

using Moments = std::array<double, 5>;

// Weighted columns: L2 and intercept. Outcome: Z_i * Z_j.
static std::array<double, 2> fit(const Moments& m) {
    const double determinant = m[0] * m[2] - m[1] * m[1];
    if (!(determinant > 0) || !std::isfinite(determinant)) return {NA_REAL, NA_REAL};
    return {(m[2] * m[3] - m[1] * m[4]) / determinant,
            (m[0] * m[4] - m[1] * m[3]) / determinant};
}

// GenomicSEM 0.0.5 point estimator with fixed genomic delete blocks.
// Trait-specific N is constant, verified beforehand. Normalizing the square
// root weights by their sum cancels from the WLS normal equations.
// [[Rcpp::export]]
Rcpp::List run_covariance(const Rcpp::NumericMatrix& z,
        const Rcpp::NumericVector& n, const Rcpp::NumericVector& ld,
        const Rcpp::NumericVector& wld, const Rcpp::IntegerVector& blocks,
        const Rcpp::IntegerMatrix& pairs, double m_total, int block_count,
        double cap, int target = -1, double target_cap = 80,
        Rcpp::Nullable<Rcpp::LogicalVector> masked = R_NilValue,
        int threads = 10) {
    const int nr = z.nrow(), np = pairs.nrow();
    const double* values = REAL(z);
    const double* l = REAL(ld);
    const int* block = INTEGER(blocks);
    Rcpp::LogicalVector filter = masked.isNotNull() ? Rcpp::LogicalVector(masked) : Rcpp::LogicalVector(nr,false);
    const int* excluded = LOGICAL(filter);
    std::vector<double> lower(nr), inverse(nr);
    for (int i = 0; i < nr; ++i) {
        lower[i] = std::max(l[i], 1.0);
        inverse[i] = 0.5 / std::max(wld[i], 1.0);
    }
    Rcpp::NumericMatrix point(np,5), deleted(block_count,np), deleted_i(block_count,np);
    double *out = REAL(point), *del = REAL(deleted), *id = REAL(deleted_i);
    const int* pair = INTEGER(pairs);
    const double* ns = REAL(n);
    #pragma omp parallel for schedule(dynamic,2) num_threads(threads)
    for (int p = 0; p < np; ++p) {
        const int a = pair[p], b = pair[p + np];
        const double *x = values + static_cast<size_t>(a)*nr;
        const double *y = values + static_cast<size_t>(b)*nr;
        const double cap_a = a == target ? target_cap : cap;
        const double cap_b = b == target ? target_cap : cap;
        const bool has_target = a == target || b == target;
        double ld_sum = 0, qa = 0, qb = 0, zy = 0;
        int count = 0;
        std::vector<int> used; used.reserve(nr);
        for (int i = 0; i < nr; ++i) {
            const double xx = x[i]*x[i], yy = y[i]*y[i];
            if (!(xx <= cap_a && yy <= cap_b) || (has_target && excluded[i])) continue;
            used.push_back(i);
            ld_sum += l[i]; qa += xx; qb += yy; zy += x[i]*y[i]; ++count;
        }
        out[p + 2*np] = count;
        out[p + 3*np] = count ? zy/count : NA_REAL;
        out[p + 4*np] = count ? ld_sum/count : NA_REAL;
        std::vector<Moments> part(block_count, Moments{});
        const double ca = count ? std::clamp((qa-count)/ld_sum, 0.0, ns[a]/m_total) : 0;
        const double cb = count ? std::clamp((qb-count)/ld_sum, 0.0, ns[b]/m_total) : 0;
        for (const int i : used) {
            const double f = 1 + lower[i]*ca;
            double w;
            if (a == b) w = inverse[i] / (f*f);
            else {
                const double g = 1 + lower[i]*cb;
                const double v = 1/f + 1/g;
                w = inverse[i]*v*v;
            }
            const double wl = w*l[i], wz = w*x[i]*y[i];
            auto& s = part[block[i]];
            s[0] += wl*l[i]; s[1] += wl; s[2] += w;
            s[3] += wz*l[i]; s[4] += wz;
        }
        Moments sum{};
        for (const auto& s : part) for (int j=0;j<5;++j) sum[j]+=s[j];
        const double scale = m_total / std::sqrt(ns[a]*ns[b]);
        const auto point_fit = fit(sum);
        out[p] = point_fit[0]*scale; out[p+np] = point_fit[1];
        for (int k=0;k<block_count;++k) {
            Moments remaining{};
            for (int j=0;j<5;++j) remaining[j]=sum[j]-part[k][j];
            const auto estimate = fit(remaining);
            del[k + p*block_count] = estimate[0]*scale;
            id[k + p*block_count] = estimate[1];
        }
    }
    return Rcpp::List::create(Rcpp::Named("point")=point, Rcpp::Named("deleted")=deleted,
                              Rcpp::Named("deleted_intercept")=deleted_i);
}
