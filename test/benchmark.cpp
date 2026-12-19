#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <string>
#include <random>
#include <vector>
#include "ABBA.h"
#include "compress.h"

int main(int argc, char** argv) {
    const std::string signal = argc > 1 ? argv[1] : "uniform";
    if (argc > 2 || (signal != "uniform" && signal != "line" && signal != "sine" &&
                     signal != "normal" && signal != "walk")) {
        std::cerr << "Usage: cabba_benchmark [uniform|line|sine|normal|walk]\n";
        return 2;
    }
    using Clock = std::chrono::steady_clock;
    std::cout << "samples,segments,compression_ms,roundtrip_ms,rmse\n";
    for (int n : {5000, 10000, 20000, 40000}) {
        std::mt19937 rng(42);
        std::uniform_real_distribution<double> uniform;
        std::vector<double> x(n);
        std::normal_distribution<double> normal;
        for (int i = 0; i < n; ++i) {
            if (signal == "uniform") x[i] = uniform(rng);
            else if (signal == "normal") x[i] = normal(rng);
            else if (signal == "walk") x[i] = normal(rng) + (i ? x[i-1] : 0.0);
            else if (signal == "sine") x[i] = std::sin(i / 500.0);
            else x[i] = i * 0.25;
        }
        std::vector<double> compression, roundtrip;
        std::size_t segments = 0;
        double sse = 0;
        for (int i = 0; i < 5; ++i) {
            const auto t0 = Clock::now();
            auto pieces = compress(x, 0.01, n, false);
            const auto t1 = Clock::now();
            compression.push_back(std::chrono::duration<double, std::milli>(t1-t0).count());
            segments = pieces.size();
        }
        for (int i = 0; i < 5; ++i) {
            ABBA model(0.01, 0.01, "lexi", 1, n, false);
            const auto t0 = Clock::now();
            auto symbols = model.fit_transform(x);
            auto y = model.inverse_transform(x[0]);
            const auto t1 = Clock::now();
            if (y.size() != x.size() || symbols.size() != segments) return 1;
            roundtrip.push_back(std::chrono::duration<double, std::milli>(t1-t0).count());
            sse = 0;
            for (int j = 0; j < n; ++j) sse += (y[j]-x[j])*(y[j]-x[j]);
            if (!std::isfinite(sse)) return 1;
        }
        std::sort(compression.begin(), compression.end());
        std::sort(roundtrip.begin(), roundtrip.end());
        std::cout << n << ',' << segments << ',' << compression[2] << ','
                  << roundtrip[2] << ',' << std::sqrt(sse/n) << '\n';
    }
}
