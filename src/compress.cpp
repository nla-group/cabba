/*
* Copyright (c) 2021, Stefan Güttel, Xinye Chen
* Licensed under BSD 3-Clause License
* All rights reserved.
*

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its
   contributors may be used to endorse or promote products derived from
   this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/

#include "compress.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace {
double segment_error(const double* x, std::size_t length, double slope, double bound) {
    double sse = 0;
    for (std::size_t k = 1; k <= length; ++k) {
        const double residual = (x[0] + slope * k) - x[k];
        sse += residual * residual;
        if (sse > bound) break;
    }
    return sse;
}

// For a fixed k, the prediction is monotone in the slope. The larger absolute
// residual at the two extreme slopes bounds every candidate's residual.
// Sum over the longest prefix and compare with the shortest prefix's budget.
bool all_extensions_fit(const double* x, std::size_t length, std::size_t last,
                        double bound) {
    double lo = std::numeric_limits<double>::infinity(), hi = -lo;
    for (auto j = length + 1; j <= last; ++j) {
        const double slope = (x[j] - x[0]) / j;
        if (!std::isfinite(slope)) return false;
        lo = std::min(lo, slope);
        hi = std::max(hi, slope);
    }
    double upper = 0;
    for (std::size_t k = 1; k <= last; ++k) {
        const double a = (x[0] + lo * k) - x[k];
        const double b = (x[0] + hi * k) - x[k];
        const double worst = std::max(std::abs(a), std::abs(b));
        upper += worst * worst;
        if (upper > bound) return false;
    }
    return std::isfinite(upper);
}
} // namespace

std::vector<std::vector<double>> compress(const std::vector<double>& series,
                                          double tol, int max_len, bool verbose) {
    if (series.size() < 2 || !std::isfinite(tol) || tol < 0 ||
        (max_len != -1 && max_len < 1))
        throw std::invalid_argument("Need >=2 samples, finite tol >= 0 and max_len = -1 or >= 1");
    for (double v : series)
        if (!std::isfinite(v)) throw std::invalid_argument("Non-finite sample");

    const std::size_t limit = max_len == -1 ? series.size() : max_len;
    std::vector<std::vector<double>> pieces;
    for (std::size_t start = 0; start < series.size() - 1;) {
        // Adjacent samples always define a valid segment. Even if subtraction
        // loses precision, a rejected extension must advance at least one step.
        std::size_t length = 1;
        double inc = series[start + 1] - series[start], error = 0;
        if (!std::isfinite(inc)) throw std::overflow_error("Increment overflow");
        const auto available = std::min(limit, series.size() - 1 - start);
        const auto* x = series.data() + start;
        bool needs_error = false;
        while (length < available) {
            const double bound = tol * length + std::numeric_limits<double>::epsilon();
            // Short segments use the scalar loop. For long segments, try to
            // certify a block, halving it when the bound is inconclusive.
            if (length >= 32) {
                auto step = std::min(length, available - length);
                while (step >= 8 && !all_extensions_fit(x, length, length + step, bound))
                    step /= 2;
                if (step >= 8) {
                    length += step;
                    inc = x[length] - x[0];
                    needs_error = true;
                    continue;
                }
            }
            const auto next = length + 1;
            const double delta = series[start + next] - series[start];
            if (!std::isfinite(delta)) break;
            const double sse = segment_error(x, next, delta / next, bound);
            if (!std::isfinite(sse) || sse > bound) break;
            length = next;
            inc = delta;
            error = sse;
            needs_error = false;
        }
        if (needs_error)
            error = segment_error(x, length, inc / length, std::numeric_limits<double>::infinity());
        pieces.push_back({static_cast<double>(length), inc, error});
        start += length;
    }
    if (verbose)
        std::cout << "Compression: " << series.size() << " samples -> "
                  << pieces.size() << " segments\n";
    return pieces;
}

template <typename T> std::vector<T> stable_range(T n) {
    if (!std::isfinite(n) || n < 0 || std::ceil(n) >= std::vector<T>().max_size())
        throw std::invalid_argument("Invalid range");
    std::vector<T> result(static_cast<std::size_t>(std::ceil(n)));
    std::iota(result.begin(), result.end(), std::size_t{0});
    return result;
}
template std::vector<int> stable_range(int);
template std::vector<float> stable_range(float);
template std::vector<double> stable_range(double);

std::vector<double> inverse_compress(const std::vector<std::vector<double>>& pieces,
                                     double start) {
    if (!std::isfinite(start)) throw std::invalid_argument("Non-finite start");
    std::vector<double> series;
    std::size_t count = 1;
    for (const auto& p : pieces) {
        if (p.size() < 2 || !std::isfinite(p[1]) || !std::isfinite(p[0]) ||
            p[0] < 1 || p[0] != std::floor(p[0]))
            throw std::invalid_argument("Expected positive integer length and finite increment");
        if (p[0] >= static_cast<double>(series.max_size() - count))
            throw std::length_error("Reconstruction too large");
        count += static_cast<std::size_t>(p[0]);
    }
    series.reserve(count);
    series.push_back(start);
    for (const auto& p : pieces) {
        const auto length = static_cast<std::size_t>(p[0]);
        const double slope = p[1] / p[0];
        for (std::size_t k = 1; k < length; ++k)
            series.push_back(start + k * slope);
        start += p[1];
        if (!std::isfinite(start)) throw std::overflow_error("Reconstruction overflow");
        series.push_back(start);
    }
    return series;
}
