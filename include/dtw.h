#ifndef DTW_H
#define DTW_H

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
#include <limits>
#include <stdexcept>
#include <vector>

template<typename T> T dist_euclidean(T a, T b) { return (a - b) * (a - b); }
template<typename T> T dist_manhattan(T a, T b) { return std::abs(a - b); }

template<typename T>
float DTW(const std::vector<T>& a, const std::vector<T>& b,
          float (*dist)(float, float), bool take_root) {
    if (!dist) throw std::invalid_argument("Missing distance function");
    const auto inf = std::numeric_limits<float>::infinity();
    std::vector<float> previous(b.size() + 1, inf), current(b.size() + 1, inf);
    previous[0] = 0;
    for (auto x : a) {
        for (std::size_t j = 1; j <= b.size(); ++j)
            current[j] = dist(x, b[j-1]) + std::min({previous[j], current[j-1], previous[j-1]});
        previous.swap(current);
        current[0] = inf;
    }
    return take_root ? std::sqrt(previous.back()) : previous.back();
}
#endif
