#ifndef GLOBALFUNC_H
#define GLOBALFUNC_H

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

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

std::string generate_symbol(int value);
std::vector<double> arange(double length);
std::vector<double> arange(int length);
std::vector<std::vector<double>> remove_col(std::vector<std::vector<double>> matrix,
                                            unsigned column = 2);

template <typename T> double norm(const std::vector<T>& vec) {
    double sum = 0;
    for (double value : vec) sum += value * value;
    return std::sqrt(sum);
}

template <typename T> std::vector<T> vslice(const std::vector<T>& series,
                                             std::size_t start, std::size_t stop) {
    if (start > stop || stop > series.size()) throw std::out_of_range("Invalid slice");
    return {series.begin() + start, series.begin() + stop};
}

template <typename T>
std::vector<std::size_t> arg_lexisort(const std::vector<std::vector<T>>& rows) {
    for (const auto& row : rows)
        if (row.size() < 2 || !std::isfinite(row[0]) || !std::isfinite(row[1]))
            throw std::invalid_argument("Expected two finite coordinates");
    std::vector<std::size_t> order(rows.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::sort(order.begin(), order.end(), [&](auto i, auto j) {
        if (rows[i][0] != rows[j][0]) return rows[i][0] < rows[j][0];
        if (rows[i][1] != rows[j][1]) return rows[i][1] < rows[j][1];
        return i < j;
    });
    return order;
}

template <typename T>
std::vector<std::size_t> argsort_norm(const std::vector<std::vector<T>>& rows,
                                     const std::string& mode = "2-norm") {
    if (mode != "1-norm" && mode != "2-norm") throw std::invalid_argument("Invalid norm");
    std::vector<double> keys;
    keys.reserve(rows.size());
    for (const auto& row : rows) {
        double key = 0;
        if (mode == "2-norm") key = norm(row);
        else for (double v : row) key += std::abs(v);
        if (!std::isfinite(key)) throw std::invalid_argument("Non-finite norm");
        keys.push_back(key);
    }
    std::vector<std::size_t> order(rows.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::stable_sort(order.begin(), order.end(), [&](auto i, auto j){ return keys[i] < keys[j]; });
    return order;
}

template <typename T>
std::vector<std::vector<T>> quantize(std::vector<std::vector<T>> pieces) {
    // Round cumulative endpoints so fractional lengths do not accumulate drift.
    double end = 0, previous = 0;
    for (auto& p : pieces) {
        if (p.size() < 2 || p[0] < 1 || !std::isfinite(p[0]) || !std::isfinite(p[1]))
            throw std::invalid_argument("Invalid segment");
        end += p[0];
        const double rounded = std::floor(end + 0.5);
        if (!std::isfinite(rounded) || rounded <= previous)
            throw std::overflow_error("Invalid cumulative length");
        p[0] = static_cast<T>(rounded - previous);
        previous = rounded;
    }
    return pieces;
}

template <typename T> void print_vector(const std::string& log, const std::vector<T>& row) {
    std::cout << log;
    for (const auto& x : row) std::cout << ' ' << x;
    std::cout << '\n';
}

template <typename T>
void print_matrix(const std::string& log, const std::vector<std::vector<T>>& matrix) {
    std::cout << log << '\n';
    for (const auto& row : matrix) print_vector("", row);
}

template <typename T, typename Index>
void print_sort_matrix(const std::string& log, const std::vector<std::vector<T>>& matrix,
                       const std::vector<Index>& order) {
    std::cout << log << '\n';
    for (auto i : order) print_vector("", matrix.at(i));
}
#endif
