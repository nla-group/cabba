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

#ifndef GENTS_H
#define GENTS_H
#include <algorithm>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

inline thread_local std::default_random_engine generator;
inline thread_local std::normal_distribution<double> Normaldistribution(0.0, 1.0);
inline thread_local std::uniform_real_distribution<double> Uniformdistribution(0.0, 1.0);
inline double normal_dist() { return Normaldistribution(generator); }
inline double uniform_dist() { return Uniformdistribution(generator); }
inline double trivial() { return 1.0; }

inline std::vector<double> generate_random_sequence(int count, const std::string& distribution) {
    if (count < 0) throw std::invalid_argument("Negative sequence length");
    std::vector<double> result(count);
    std::generate(result.begin(), result.end(), distribution == "normal" ? normal_dist :
                  distribution == "uniform" ? uniform_dist : trivial);
    return result;
}
#endif
