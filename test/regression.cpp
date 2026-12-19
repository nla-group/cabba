#include "ABBA.h"
#include "compress.h"
#include "csvReader.h"
#include "dtw.h"
#include <cstdio>
#include <limits>

using Row = std::vector<double>;
#define CHECK(expr) do { if (!(expr)) { std::cerr << "Failed line " << __LINE__ << ": " #expr "\n"; return 1; } } while(false)

template<class F> bool rejects(F fn) {
    try { fn(); }
    catch (const std::logic_error&) { return true; }
    return false;
}

int main() {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    ABBA a(.01, .01, "lexi", 1, -1, false);
    CHECK(rejects([&]{ a.inverse_transform(0); }));
    CHECK(rejects([]{ compress({}); }));
    CHECK(rejects([]{ compress({1}); }));
    CHECK(rejects([]{ compress({1,2}, 0, 0); }));
    CHECK(rejects([]{ compress({1,2}, 0, -2); }));
    CHECK(rejects([&]{ compress({1,nan}); }));
    CHECK(rejects([&]{ a.fit_transform({1,inf}); }));
    CHECK(rejects([]{ ABBA(-1); }));
    CHECK(rejects([]{ ABBA(0, -1); }));
    CHECK(rejects([]{ ABBA(0, 0, "typo"); }));
    CHECK(rejects([]{ ABBA(0, 0, "lexi", -1); }));
    CHECK(rejects([]{ inverse_compress({{0,1}}, 0); }));
    CHECK(rejects([]{ inverse_compress({{1.5,1}}, 0); }));
    CHECK(rejects([]{ digitize({{1}}); }));
    CHECK(quantize<double>({}).empty());
    CHECK(compress({1e16,1}, 0, -1, false).at(0)[0] == 1);
    CHECK(compress({0,2,0}, 5, -1, false).at(0)[2] == 4);
    CHECK(compress({0,1,2,3}, 0, 1, false).size() == 3);

    // The last endpoint alone fits but the first rejected extension must
    // still close the segment at the preceding sample.
    Row impulse(257, 0);
    impulse[75] = 1;
    auto split = compress(impulse, .01, -1, false);
    CHECK(split.front()[0] == 74 && split.front()[2] == 0);
    Row ramp(1025);
    for (std::size_t i = 0; i < ramp.size(); ++i) ramp[i] = i * 0.25;
    auto linear = compress(ramp, 0, -1, false);
    CHECK(linear.size() == 1 && linear.front() == Row({1024,256,0}));
    CHECK(inverse_compress(compress(ramp, 0, 97, false), 0) == ramp);

    // A high increment can skip only its own length, not the next length.
    Model groups;
    auto labels = aggregate({{1,0},{1,3},{1,4},{1.1,0}}, groups, .2, "lexi", false);
    CHECK(labels == std::vector<int>({0,1,2,0}));

    for (Row x : {Row{2,5}, Row{0,1,2}, Row{3,3,3}, Row{0,1,0,2}}) {
        x.reserve(16);
        for (double scl : {0., .5, 1., 2.}) {
            ABBA m(.01, .01, "lexi", scl, -1, false);
            auto symbols = m.fit_transform(x);
            CHECK(m.inverse_transform(x.front()) == x);
            CHECK(ABBA::inverse_transform(symbols, x.front(), m.model()) == x);
        }
    }
    Row missing{nan,1,nan,2,nan};
    a.fit_transform(missing);
    CHECK(std::isnan(missing[0]));
    CHECK(a.inverse_transform(1) == Row({1,1,2,2,0}));
    CHECK(a.inverse_transform({}, 3) == Row{3});
    auto count = a.model()._hashmap.size();
    CHECK(rejects([&]{ a.inverse_transform({"unknown"}, 1); }));
    CHECK(a.model()._hashmap.size() == count);

    Row x{0,1}, y{0,1,2};
    CHECK(DTW(x,y,dist_euclidean,true) == 1);
    CHECK(DTW(y,x,dist_euclidean,true) == 1);
    CHECK(DTW(x,x,dist_manhattan,false) == 0);
    CHECK(vslice(y, 1, 3) == Row({1,2}));
    CHECK(rejects([&]{ vslice(x, 1, 3); }));
    CHECK(2.0*x == Row({0,2}) && x[1] == 1);
    std::vector<std::pair<std::string, std::vector<std::string>>> table{
        {"a,b", {"first value","line\nbreak"}}, {"col", {"","a\"b"}}};
    const char* file = "regression.csv";
    data_to_csv(table, file, true);
    CHECK(read_csv_to_pairs(file, false) == table);
    CHECK(read_csv_to_pairs(file).size() == 3);
    std::remove(file);
    return 0;
}
