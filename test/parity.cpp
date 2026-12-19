#include "ABBA.h"
#include "compress.h"
#include <fstream>
#include <iomanip>
#include <sstream>

using Row = std::vector<double>;

std::string hex(const std::string& symbol) {
    std::ostringstream out;
    for (unsigned char ch : symbol)
        out << std::hex << std::setfill('0') << std::setw(2) << static_cast<unsigned>(ch);
    return out.str();
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    std::ifstream input(argv[1]);
    if (!input) return 2;
    int cases = 0, failed = 0;
    std::string name, sorting;
    double scl, tol, alpha;
    int limit;
    std::size_t n, m, groups, output_size;
    while (input >> name) {
        input >> sorting >> scl >> tol >> alpha >> limit >> n >> m >> groups >> output_size;
        if (!input) return 2;
        Row x(n);
        for (auto& v : x) input >> v;
        auto pieces = compress(x, tol, limit, false);
        ABBA model(tol, alpha, sorting, scl, limit, false);
        auto symbols = model.fit_transform(x);
        auto y = model.inverse_transform(x.front());
        const auto& centers = model.model()._centers;
        std::string mismatch;
        auto check = [&](bool ok, const char* stage) {
            if (!ok && mismatch.empty()) mismatch = stage;
        };
        auto compare = [&](const Row& row, std::size_t count, const char* stage) {
            check(row.size() == count, stage);
            for (std::size_t i = 0; i < count; ++i) {
                double ref = 0;
                input >> ref;
                check(i < row.size() && std::abs(row[i] - ref) <= 1e-10*(1+std::abs(ref)), stage);
            }
        };
        check(pieces.size() == m, "piece count");
        for (std::size_t i = 0; i < m; ++i)
            compare(i < pieces.size() ? pieces[i] : Row{}, 3, "pieces");
        check(symbols.size() == m, "symbol count");
        for (std::size_t i = 0; i < m; ++i) {
            std::string ref;
            input >> ref;
            check(i < symbols.size() && hex(symbols[i]) == ref, "symbols");
        }
        check(centers.size() == groups, "center count");
        for (std::size_t i = 0; i < groups; ++i)
            compare(i < centers.size() ? centers[i] : Row{}, 2, "centers");
        compare(y, output_size, "reconstruction");
        check(y.size() == x.size(), "duration");
        if (!input) return 2;
        ++cases;
        if (!mismatch.empty()) {
            ++failed;
            std::cerr << name << ' ' << sorting << " scl=" << scl << " tol=" << tol
                      << " alpha=" << alpha << " max_len=" << limit << ": " << mismatch << '\n';
        }
    }
    std::cout << cases - failed << "/" << cases << " Python cases passed\n";
    return !cases || failed || !input.eof();
}
