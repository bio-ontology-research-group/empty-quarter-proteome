#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

constexpr double huber_k = 1.345;
constexpr double epsilon = 1e-300;

struct Phenotype {
    const double* values;
    std::vector<int> order;
    std::vector<double> sorted_abs;
    std::vector<double> prefix_sq;

    Phenotype(const double* y, int n) : values(y), order(n), sorted_abs(n), prefix_sq(n + 1) {
        for (int i = 0; i < n; ++i) order[i] = i;
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            return std::abs(y[a]) < std::abs(y[b]);
        });
        for (int i = 0; i < n; ++i) {
            sorted_abs[i] = std::abs(y[order[i]]);
            prefix_sq[i + 1] = prefix_sq[i] + sorted_abs[i] * sorted_abs[i];
        }
    }
};

struct Workspace {
    std::vector<char> in_support;
    std::vector<double> residual;
    std::vector<double> scratch;
    std::vector<double> permuted_t;

    Workspace(int n, int nperm) : in_support(n), permuted_t(nperm) {
        residual.reserve(n);
        scratch.reserve(n);
    }
};

// Merge the residuals changed by the fitted slope with the pre-sorted
// absolute residuals at zero contrast. Only ranks near the median are needed.
double kth_residual(const Phenotype& y, int rank, const int* index, int m, Workspace& work) {
    const auto& sorted = y.sorted_abs;
    const auto begin = sorted.begin();
    const double pivot = sorted[rank];
    const int base_below = std::upper_bound(begin + rank, sorted.end(), pivot) - begin;
    int new_below = base_below;
    for (int j = 0; j < m; ++j) {
        new_below += (std::abs(work.residual[j]) <= pivot) - (std::abs(y.values[index[j]]) <= pivot);
    }

    auto& active = work.scratch;
    active.clear();
    if (new_below > rank) {
        const int offset = new_below - rank - 1;
        for (int i = base_below - 1, count = 0; i >= 0 && count <= offset; --i) {
            if (!work.in_support[y.order[i]]) {
                active.push_back(sorted[i]);
                ++count;
            }
        }
        // Entries below the last retained baseline value cannot rank in the result.
        const double lower = static_cast<int>(active.size()) > offset ? active.back() : -1;
        for (double r : work.residual) {
            const double a = std::abs(r);
            if (a <= pivot && a >= lower) active.push_back(a);
        }
        auto first = active.begin();
        std::nth_element(first, first + offset, active.end(), std::greater<double>());
        return active[offset];
    }

    const int offset = rank - new_below;
    const int n = static_cast<int>(sorted.size());
    for (int i = base_below, count = 0; i < n && count <= offset; ++i) {
        if (!work.in_support[y.order[i]]) {
            active.push_back(sorted[i]);
            ++count;
        }
    }
    const double upper = static_cast<int>(active.size()) > offset ?
        active.back() : std::numeric_limits<double>::infinity();
    for (double r : work.residual) {
        const double a = std::abs(r);
        if (a > pivot && a <= upper) active.push_back(a);
    }
    auto first = active.begin();
    std::nth_element(first, first + offset, active.end());
    return active[offset];
}

double median_residual(const Phenotype& y, const int* index, int m, Workspace& work) {
    const int n = y.sorted_abs.size();
    const double hi = kth_residual(y, n / 2, index, m, work);
    if (n % 2) return hi;
    return (hi + kth_residual(y, n / 2 - 1, index, m, work)) / 2;
}

double robust_t(const Phenotype& y, const int* index, const double* gene, int m,
                double gg, Workspace& work) {
    const int n = y.sorted_abs.size();
    auto& residual = work.residual;
    residual.resize(m);
    double cross = 0;
    for (int j = 0; j < m; ++j) cross += gene[j] * y.values[index[j]];
    double b = cross / gg;
    for (int j = 0; j < m; ++j) residual[j] = y.values[index[j]] - gene[j] * b;

    double scale = 0;
    for (int iteration = 0; iteration < 20; ++iteration) {
        scale = std::max(median_residual(y, index, m, work) / 0.6745, epsilon);
        double numerator = 0, denominator = 0;
        for (int j = 0; j < m; ++j) {
            const double u = std::max(std::abs(residual[j] / scale), epsilon);
            const double weight = std::min(1.0, huber_k / u);
            numerator += weight * gene[j] * y.values[index[j]];
            denominator += weight * gene[j] * gene[j];
        }
        const double next = numerator / std::max(denominator, epsilon);
        double old_sq = y.prefix_sq[n], dif_sq = 0;
        for (int j = 0; j < m; ++j) {
            const double yy = y.values[index[j]];
            const double rn = yy - gene[j] * next;
            old_sq += residual[j] * residual[j] - yy * yy;
            const double d = residual[j] - rn;
            dif_sq += d * d;
            residual[j] = rn;
        }
        b = next;
        if (std::sqrt(dif_sq / std::max(old_sq, 1e-20)) < 1e-4) break;
    }

    const double boundary = huber_k * scale;
    const double cap_sq = boundary * boundary;
    const int base_inside = std::upper_bound(y.sorted_abs.begin(), y.sorted_abs.end(), boundary) - y.sorted_abs.begin();
    int inside = base_inside;
    double clipped = y.prefix_sq[base_inside] + (n - base_inside) * cap_sq;
    for (int j = 0; j < m; ++j) {
        const double yy = y.values[index[j]];
        const double r = residual[j];
        const double u = std::abs(r / scale);
        inside += (u <= huber_k) - (std::abs(yy) <= boundary);
        const double rw = r * std::min(1.0, huber_k / std::max(u, epsilon));
        clipped += rw * rw - std::min(yy * yy, cap_sq);
    }
    const double fraction = static_cast<double>(inside) / n;
    const double var_indicator = fraction * (1.0 - fraction) * n / (n - 1);
    const double adjusted = std::max(fraction, 1e-12);
    const double kappa = 1 + var_indicator / (n * adjusted * adjusted);
    const double se = std::sqrt(std::max(clipped, 0.0) / (n - 1)) * kappa /
                      (adjusted * std::sqrt(gg));
    return b / se;
}

// Y stores the observed contrasts followed by the same ordered null draws as
// the reference implementation. Sparse family contrasts are CSC columns.
extern "C" void run_sparse_rlm(const double* Y, int n, int nperm,
                               const int* offset, const int* index, const double* g, int nfam,
                               double* observed, double* null_mean, double* null_sd, int* draws) {
    std::vector<Phenotype> phenotype;
    phenotype.reserve(nperm + 1);
    for (int k = 0; k <= nperm; ++k) phenotype.emplace_back(Y + static_cast<std::size_t>(k) * n, n);
    const double c = 0.1 / 1.1;

    #pragma omp parallel
    {
        Workspace work(n, nperm);
        #pragma omp for schedule(dynamic, 8)
        for (int f = 0; f < nfam; ++f) {
            const int start = offset[f], m = offset[f + 1] - start;
            const int* ix = index + start;
            const double* gene = g + start;
            double gg = 0;
            for (int j = 0; j < m; ++j) {
                gg += gene[j] * gene[j];
                work.in_support[ix[j]] = 1;
            }
            if (gg == 0) {
                observed[f] = null_mean[f] = null_sd[f] = std::numeric_limits<double>::quiet_NaN();
                draws[f] = 0;
            } else {
                const double fg = robust_t(phenotype[0], ix, gene, m, gg, work);
                observed[f] = fg;
                int count = 0, stop = 0, valid = 0;
                double sum = 0;
                for (int k = 1; k <= nperm; ++k) {
                    const double v = robust_t(phenotype[k], ix, gene, m, gg, work);
                    work.permuted_t[k - 1] = v;
                    if (!std::isnan(v)) {
                        ++valid;
                        sum += v;
                    }
                    count += (std::abs(v) >= std::abs(fg));
                    stop = k;
                    if (static_cast<double>(count) / k > (10.0 / k + c) / (1.0 + c)) break;
                }
                const double mean = sum / valid;
                double sq = 0;
                for (int k = 0; k < stop; ++k) {
                    const double value = work.permuted_t[k];
                    if (!std::isnan(value)) {
                        const double d = value - mean;
                        sq += d * d;
                    }
                }
                draws[f] = stop;
                null_mean[f] = mean;
                null_sd[f] = std::sqrt(sq / (valid - 1));
            }
            for (int j = 0; j < m; ++j) work.in_support[ix[j]] = 0;
        }
    }
}
