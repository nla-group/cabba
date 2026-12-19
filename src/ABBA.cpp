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

#include "ABBA.h"
#include "compress.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <utility>

ABBA::ABBA(double tolerance, double radius, std::string order, double scale,
           int max_length, bool log)
    : tol(tolerance), alpha(radius), sorting(std::move(order)), scl(scale),
      maxlen(max_length), verbose(log) {
    if (!std::isfinite(tol) || tol < 0 || (maxlen != -1 && maxlen < 1))
        throw std::invalid_argument("Invalid tolerance or maximum length");
    validate_digitization(alpha, sorting, scl);
}

std::vector<std::string> ABBA::fit_transform(const std::vector<double>& series) {
    // Match fABBA.fit_transform's default backward fill without mutating input.
    const auto* input = &series;
    std::vector<double> filled;
    if (std::any_of(series.begin(), series.end(), [](double x){ return std::isnan(x); })) {
        filled = series;
        double next = 0;
        for (auto it = filled.rbegin(); it != filled.rend(); ++it) {
            if (std::isnan(*it)) *it = next;
            else next = *it;
        }
        input = &filled;
    }
    parameters = digitize(compress(*input, tol, maxlen, verbose), alpha, sorting, scl, verbose);
    return parameters._symbols;
}

const Model& ABBA::model() const {
    if (parameters._centers.empty()) throw std::logic_error("Call fit_transform first");
    return parameters;
}

std::vector<double> ABBA::inverse_transform(double start) const {
    return inverse_transform(model()._symbols, start, model());
}

std::vector<double> ABBA::inverse_transform(const std::vector<std::string>& symbols,
                                             double start) const {
    return inverse_transform(symbols, start, model());
}

std::vector<double> ABBA::inverse_transform(const std::vector<std::string>& symbols,
                                             double start, const Model& codebook) {
    return inverse_compress(quantize(inverse_digitize(codebook, symbols)), start);
}

void ABBA::print_parameters() const {
    const auto& m = model();
    for (const auto& entry : m._inverse_hashmap) {
        const auto& center = m._centers.at(entry.first);
        std::cout << entry.second << ": length=" << center[0]
                  << ", increment=" << center[1] << '\n';
    }
}
