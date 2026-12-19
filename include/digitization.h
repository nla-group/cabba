#ifndef DIGITIZATION_H
#define DIGITIZATION_H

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

#include <map>
#include <string>
#include <vector>
#include "operatorLoader.h"
#include "globalFunc.h"

struct Model {
    double _scl = 1;
    double _len_Param[2] = {0, 1};
    double _inc_Param[2] = {0, 1};
    std::vector<std::string> _symbols;
    std::map<std::string, int> _hashmap;
    std::map<int, std::string> _inverse_hashmap;
    std::vector<std::vector<double>> _centers;
    // Retained only between the standalone scale_pieces and aggregate calls.
    std::vector<double> original_lengths;
};

void validate_digitization(double alpha, const std::string& sorting, double scl);
void cal_standard_value(const std::vector<double>& values, double& mean, double& stddev);
std::vector<std::vector<double>> scale_pieces(std::vector<std::vector<double>> pieces,
                                              Model& model, double scl = 1);
std::vector<int> aggregate(const std::vector<std::vector<double>>& scaled, Model& model,
                           double alpha = 0.5, const std::string& sorting = "2-norm",
                           bool verbose = true);
Model digitize(const std::vector<std::vector<double>>& pieces, double alpha = 0.5,
               const std::string& sorting = "2-norm", double scl = 1, bool verbose = true);
std::vector<std::vector<double>> inverse_digitize(const Model& model);
std::vector<std::vector<double>> inverse_digitize(const Model& model,
                                                 const std::vector<std::string>& symbols);
#endif
