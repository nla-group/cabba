#include "ABBA.h"
#include "csvReader.h"
#include "gents.h"
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>

int main() {
    using Clock = std::chrono::steady_clock;
    using Column = std::pair<std::string, std::vector<double>>;
    std::vector<double> elapsed, errors;
    std::vector<Column> results;
    for (const std::string distribution : {"uniform", "normal"}) {
        const auto series = generate_random_sequence(10000, distribution);
        ABBA model(0.01, 0.01, "lexi", 1, -1, false);
        const auto begin = Clock::now();
        const auto symbols = model.fit_transform(series);
        const auto recovered = model.inverse_transform(series.front());
        const auto end = Clock::now();
        const double seconds = std::chrono::duration<double>(end - begin).count();
        const double error = norm(series - recovered);
        if (!std::isfinite(error)) throw std::runtime_error("Non-finite reconstruction");
        elapsed.push_back(seconds);
        errors.push_back(error);
        results.emplace_back(distribution, series);
        results.emplace_back(distribution + "_reconstructed", recovered);
        std::cout << distribution << ": " << symbols.size() << " segments, "
                  << model.model()._centers.size() << " centers, L2 error " << error
                  << ", " << seconds << " s\n";
    }
    data_to_csv(std::vector<Column>{{"runtime", elapsed}, {"2-norm", errors}},
                "performance.csv", true);
    data_to_csv(results, "benchmark_test.csv", true);
}
