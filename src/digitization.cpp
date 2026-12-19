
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

#include "digitization.h"
#include <limits>
#include <utility>

using Rows = std::vector<std::vector<double>>;

void validate_digitization(double alpha, const std::string& sorting, double scl) {
    if (alpha < 0 || scl < 0 || !std::isfinite(alpha) || !std::isfinite(scl))
        throw std::invalid_argument("alpha and scl must be finite and nonnegative");
    if (sorting != "lexi" && sorting != "1-norm" && sorting != "2-norm")
        throw std::invalid_argument("Expected lexi, 1-norm or 2-norm");
}

void cal_standard_value(const std::vector<double>& values, double& mean, double& stddev) {
    if (values.empty()) throw std::invalid_argument("Empty feature column");
    mean = std::accumulate(values.begin(), values.end(), 0.0) / values.size();
    double sum = 0;
    for (double v : values) {
        const double d = v - mean;
        sum += d * d;
    }
    stddev = std::sqrt(sum / values.size());
    if (!std::isfinite(stddev)) throw std::overflow_error("Non-finite standard deviation");
}

namespace {
struct Point { double length, increment; };

void check_rows(const Rows& rows, bool scaled = false) {
    if (rows.empty() || rows.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("Invalid segment count");
    for (const auto& row : rows)
        if (row.size() < 2 || !std::isfinite(row[0]) || !std::isfinite(row[1]) ||
            (!scaled && row[0] < 1))
            throw std::invalid_argument("Invalid segment coordinates");
}

std::vector<Point> scale(const Rows& rows, Model& model, double scl) {
    check_rows(rows);
    std::vector<double> column(rows.size());
    for (int k = 0; k < 2; ++k) {
        for (std::size_t i = 0; i < rows.size(); ++i) column[i] = rows[i][k];
        double mean, deviation;
        cal_standard_value(column, mean, deviation);
        if (deviation == 0) deviation = 1;
        (k == 0 ? model._len_Param : model._inc_Param)[1] = deviation;
    }
    model._scl = scl;
    std::vector<Point> scaled;
    scaled.reserve(rows.size());
    for (const auto& p : rows) {
        Point point{p[0] * scl / model._len_Param[1], p[1] / model._inc_Param[1]};
        if (!std::isfinite(point.length) || !std::isfinite(point.increment))
            throw std::overflow_error("Feature scaling overflow");
        scaled.push_back(point);
    }
    return scaled;
}

// Default fABBA alphabet. For larger codebooks encode chr(33 + label) as UTF-8.
std::string symbol_for(int label, std::size_t count) {
    if (count <= 52)
        return std::string(1, static_cast<char>((label % 2 ? 'a' : 'A') + label / 2));
    const unsigned cp = 33u + static_cast<unsigned>(label);
    if (cp < 128) return std::string(1, static_cast<char>(cp));
    if ((cp >= 0xd800 && cp <= 0xdfff) || cp > 0x10ffff)
        return "#" + std::to_string(cp);
    std::string result;
    if (cp >= 0x10000) {
        result += static_cast<char>(0xf0 | (cp >> 18));
        result += static_cast<char>(0x80 | ((cp >> 12) & 63));
    } else if (cp >= 0x800) {
        result += static_cast<char>(0xe0 | (cp >> 12));
    }
    if (cp < 0x800) result += static_cast<char>(0xc0 | (cp >> 6));
    else result += static_cast<char>(0x80 | ((cp >> 6) & 63));
    result += static_cast<char>(0x80 | (cp & 63));
    return result;
}

std::vector<int> group(const std::vector<Point>& points, const Rows& original,
                       Model& model, double alpha, const std::string& sorting, bool verbose) {
    const std::size_t n = points.size();
    const bool lexi = sorting == "lexi", l1 = sorting == "1-norm";
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::vector<double> key(n);
    for (std::size_t i = 0; i < n; ++i) {
        const auto [x, y] = points[i];
        key[i] = lexi ? x : l1 ? std::abs(x) + std::abs(y) : std::sqrt(x*x + y*y);
        if (!std::isfinite(key[i])) throw std::overflow_error("Sort key overflow");
    }
    std::sort(order.begin(), order.end(), [&](auto i, auto j) {
        if (key[i] != key[j]) return key[i] < key[j];
        if (lexi && points[i].increment != points[j].increment)
            return points[i].increment < points[j].increment;
        return i < j;
    });

    // Lexical ordering sorts increments within each run of equal lengths.
    // A miss above the seed rules out the rest of that run, but a later
    // length can still have a close increment.
    std::vector<std::size_t> run_end;
    if (lexi) {
        run_end.resize(n);
        for (std::size_t first = 0; first < n;) {
            auto end = first + 1;
            while (end < n && key[order[end]] == key[order[first]]) ++end;
            std::fill(run_end.begin() + first, run_end.begin() + end, end);
            first = end;
        }
    }
    std::vector<int> labels(n, -1);
    int groups = 0;
    const double radius2 = alpha * alpha;
    for (std::size_t pos = 0; pos < n; ++pos) {
        const auto seed = order[pos];
        if (labels[seed] != -1) continue;
        labels[seed] = groups;
        for (std::size_t k = pos + 1; k < n; ++k) {
            const auto j = order[k];
            if (labels[j] != -1) continue;
            const double dx = points[j].length - points[seed].length;
            const double dy = points[j].increment - points[seed].increment;
            // Match fabba_agg.py: test distance before applying its stopping rule.
            const bool inside = std::isfinite(radius2) ? dx*dx + dy*dy <= radius2
                                                       : std::hypot(dx, dy) <= alpha;
            if (inside) labels[j] = groups;
            else if (key[j] - key[seed] > alpha || (lexi && dx == alpha && dy > 0))
                break;
            else if (lexi && dy > 0)
                k = run_end[k] - 1;
        }
        ++groups;
    }

    // Average in input order, in the original units, including when scl == 0.
    std::vector<std::size_t> counts(groups);
    model._centers.assign(groups, std::vector<double>(2, 0));
    model._hashmap.clear();
    model._inverse_hashmap.clear();
    model._symbols.clear();
    for (std::size_t i = 0; i < n; ++i) {
        auto& center = model._centers[labels[i]];
        center[0] += original[i][0];
        center[1] += original[i][1];
        ++counts[labels[i]];
    }
    std::vector<std::string> alphabet;
    alphabet.reserve(groups);
    for (int g = 0; g < groups; ++g) {
        for (auto& value : model._centers[g]) {
            value /= counts[g];
            if (!std::isfinite(value)) throw std::overflow_error("Center overflow");
        }
        alphabet.push_back(symbol_for(g, groups));
        model._hashmap.emplace(alphabet.back(), g);
        model._inverse_hashmap.emplace(g, alphabet.back());
    }
    model._symbols.reserve(n);
    for (int label : labels) model._symbols.push_back(alphabet[label]);
    if (verbose) std::cout << "Digitization: " << n << " segments -> " << groups << " symbols\n";
    return labels;
}
} // namespace

Model digitize(const Rows& pieces, double alpha, const std::string& sorting,
               double scl, bool verbose) {
    validate_digitization(alpha, sorting, scl);
    Model model;
    const auto points = scale(pieces, model, scl);
    group(points, pieces, model, alpha, sorting, verbose);
    return model;
}

Rows scale_pieces(Rows pieces, Model& model, double scl) {
    validate_digitization(0, "lexi", scl);
    model = Model{};
    const auto points = scale(pieces, model, scl);
    for (std::size_t i = 0; i < pieces.size(); ++i) {
        model.original_lengths.push_back(pieces[i][0]);
        pieces[i] = {points[i].length, points[i].increment};
    }
    return pieces;
}

std::vector<int> aggregate(const Rows& scaled, Model& model, double alpha,
                           const std::string& sorting, bool verbose) {
    check_rows(scaled, true);
    validate_digitization(alpha, sorting, model._scl);
    std::vector<Point> points;
    Rows original = scaled;
    if ((!model.original_lengths.empty() || model._scl == 0) &&
        model.original_lengths.size() != scaled.size())
        throw std::invalid_argument("Missing original lengths");
    for (std::size_t i = 0; i < scaled.size(); ++i) {
        points.push_back({scaled[i][0], scaled[i][1]});
        original[i][0] = model.original_lengths.empty()
            ? scaled[i][0] * model._len_Param[1] / model._scl : model.original_lengths[i];
        original[i][1] *= model._inc_Param[1];
    }
    return group(points, original, model, alpha, sorting, verbose);
}

Rows inverse_digitize(const Model& model, const std::vector<std::string>& symbols) {
    Rows result;
    result.reserve(symbols.size());
    for (const auto& symbol : symbols) {
        const auto it = model._hashmap.find(symbol);
        if (it == model._hashmap.end()) throw std::invalid_argument("Unknown symbol");
        result.push_back(model._centers.at(it->second));
    }
    return result;
}

Rows inverse_digitize(const Model& model) {
    return inverse_digitize(model, model._symbols);
}
