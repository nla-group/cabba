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

#include "globalFunc.h"

// Legacy printable-ASCII encoding for callers of this utility.
std::string generate_symbol(int value) {
    if (value < 0) throw std::invalid_argument("Negative symbol");
    std::string symbol(1, static_cast<char>(value % 93 + 33));
    if (value >= 93) symbol += std::to_string(value / 93);
    return symbol;
}

std::vector<double> arange(double length) {
    if (!std::isfinite(length) || length < 0 || length >= std::vector<double>().max_size())
        throw std::invalid_argument("Invalid range");
    std::vector<double> result(static_cast<std::size_t>(length));
    std::iota(result.begin(), result.end(), 0.0);
    return result;
}

std::vector<double> arange(int length) { return arange(static_cast<double>(length)); }

std::vector<std::vector<double>> remove_col(std::vector<std::vector<double>> matrix,
                                            unsigned column) {
    for (auto& row : matrix)
        if (column < row.size()) row.erase(row.begin() + column);
    return matrix;
}
