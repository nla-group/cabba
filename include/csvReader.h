
#ifndef CSVREADER_H
#define CSVREADER_H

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

#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <type_traits>
#include <vector>

namespace cabba_csv {
inline std::string quote(const std::string& field) {
    if (field.find_first_of(",\"\r\n") == std::string::npos) return field;
    std::string out = "\"";
    for (char ch : field) {
        if (ch == '"') out += '"';
        out += ch;
    }
    return out + '"';
}

inline bool read_row(std::istream& in, std::vector<std::string>& fields) {
    fields.clear();
    if (in.peek() == std::char_traits<char>::eof()) return false;
    std::string field;
    bool quoted = false, closed = false;
    char ch;
    while (in.get(ch)) {
        if (quoted) {
            if (ch != '"') field += ch;
            else if (in.peek() == '"') { in.get(); field += '"'; }
            else { quoted = false; closed = true; }
        } else if (ch == ',' || ch == '\n' || ch == '\r') {
            fields.push_back(field);
            if (ch == '\r' && in.peek() == '\n') in.get();
            if (ch != ',') return true;
            field.clear();
            closed = false;
        } else if (closed) throw std::runtime_error("Unexpected text after quoted field");
        else if (ch == '"' && field.empty()) quoted = true;
        else if (ch == '"') throw std::runtime_error("Unexpected CSV quote");
        else field += ch;
    }
    if (quoted) throw std::runtime_error("Unterminated quoted field");
    fields.push_back(field);
    return true;
}
} // namespace cabba_csv

template<typename T>
void data_to_csv(const std::vector<std::pair<std::string, std::vector<T>>>& columns,
                 const std::string& filename, bool index) {
    if (columns.empty()) throw std::invalid_argument("No CSV columns");
    const auto n = columns.front().second.size();
    for (const auto& col : columns)
        if (col.second.size() != n) throw std::invalid_argument("Ragged CSV");
    std::ofstream out(filename, std::ios::binary);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    if (index) out << "Index,";
    for (std::size_t j = 0; j < columns.size(); ++j) {
        if (j) out << ',';
        out << cabba_csv::quote(columns[j].first);
    }
    out << '\n' << std::setprecision(std::numeric_limits<T>::max_digits10);
    for (std::size_t i = 0; i < n; ++i) {
        if (index) out << i << ',';
        for (std::size_t j = 0; j < columns.size(); ++j) {
            if (j) out << ',';
            if constexpr (std::is_same_v<T, std::string>)
                out << cabba_csv::quote(columns[j].second[i]);
            else out << columns[j].second[i];
        }
        out << '\n';
    }
    out.close();
}

template<typename T>
void data_to_csv_base(const std::vector<std::pair<std::string, std::vector<T>>>& columns,
                      const std::string& filename) {
    data_to_csv(columns, filename, false);
}

// index=false skips the first column (both its header and its data).
inline std::vector<std::pair<std::string, std::vector<std::string>>>
read_csv_to_pairs(const std::string& filename, bool index = true) {
    std::ifstream in(filename, std::ios::binary);
    if (!in) throw std::runtime_error("Cannot open " + filename);
    in.exceptions(std::ios::badbit);
    std::vector<std::pair<std::string, std::vector<std::string>>> result;
    std::vector<std::string> fields;
    if (!cabba_csv::read_row(in, fields)) return result;
    const auto width = fields.size();
    const std::size_t first = index ? 0 : 1;
    for (auto i = first; i < width; ++i) result.push_back({fields[i], {}});
    while (cabba_csv::read_row(in, fields)) {
        if (fields.size() != width) throw std::runtime_error("Ragged CSV");
        for (auto i = first; i < width; ++i) result[i-first].second.push_back(fields[i]);
    }
    return result;
}
#endif
