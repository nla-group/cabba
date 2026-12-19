# cabba

[![C/C++ CI](https://github.com/nla-group/cabba/actions/workflows/c-cpp.yml/badge.svg)](https://github.com/nla-group/cabba/actions/workflows/c-cpp.yml)

cabba is a C++17 library that converts a univariate time series into a sequence of symbols using [fABBA](https://github.com/nla-group/fABBA). It approximates the signal with straight lines and assigns the same symbol to segments with similar durations and changes in value.

For example, the sequence `0, 1, 2, 1, 0, 1, 2` rises, falls and rises again. With the settings below, cabba represents these three segments as `a A a`. Reconstruction is generally lossy. To decode a sequence later, keep its symbols, first sample and codebook together.

## Quick start

```cpp
#include "ABBA.h"
#include <iostream>
#include <vector>

int main() {
    const std::vector<double> samples{0, 1, 2, 1, 0, 1, 2};
    ABBA encoder(0.01, 0.01, "lexi", 1.0, -1, false);
    const auto symbols = encoder.fit_transform(samples);
    const auto restored = encoder.inverse_transform(samples.front());

    for (const auto& symbol : symbols) std::cout << symbol << ' ';
    std::cout << '\n';
    for (double value : restored) std::cout << value << ' ';
    std::cout << '\n';
}
```

```text
a A a
0 1 2 1 0 1 2
```

## Build and install

The library requires a C++17 compiler and CMake 3.15 or later. Python is optional. Run these commands from the repository root.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
cmake --install build --config Release --prefix ./install
```

To use cabba in a CMake project, place the repository in `external/cabba` and link your executable to the `abba` target.

```cmake
add_subdirectory(external/cabba EXCLUDE_FROM_ALL)
target_link_libraries(my_app PRIVATE abba)
```

## Choosing parameters

The constructor takes the following arguments in order.

| Parameter | Default | Effect |
| --- | --- | --- |
| `tol` | `0.1` | Controls the squared error allowed when extending a line segment. Larger values generally produce fewer segments. |
| `alpha` | `0.5` | Sets the grouping radius after scaling. Larger values generally reduce the number of distinct symbols. |
| `sorting` | `"2-norm"` | Orders segments before grouping. Options are `"lexi"`, `"1-norm"` and `"2-norm"`. |
| `scl` | `1.0` | Weights duration relative to the change in value. Set it to zero to group by change alone. |
| `max_len` | `-1` | Limits the number of sample intervals per segment. Use a positive integer or `-1` for no limit. |
| `verbose` | `true` | Prints segment and symbol counts. |

Start with `tol` to control how closely the lines follow the signal, then adjust `alpha` to control the alphabet size. Neither parameter alone bounds the final reconstruction error. The values of `tol`, `alpha` and `scl` must be finite and nonnegative.

## Encoding and reconstruction

`fit_transform(samples)` requires at least two samples. It replaces each NaN with the next observed value and fills trailing gaps with zero. It rejects infinity and leaves the input unchanged. If the first sample is missing, use its filled value when decoding.

`inverse_transform(start)` decodes the most recently fitted sequence. To decode a different sequence with the same codebook, call `inverse_transform(symbols, start)`. An empty sequence returns only the starting value. Unknown symbols and decoding before fitting raise exceptions.

Each call to `fit_transform` replaces the codebook. Copy the model before fitting another signal if you need to decode the earlier sequence.

```cpp
const auto codebook = encoder.model();
const auto decoded = ABBA::inverse_transform(symbols, samples.front(), codebook);
```

Each symbol is a string. Codebooks with up to 52 entries use `A, a, B, b, …`. Larger codebooks start at Unicode code point 33 and use UTF-8, with numeric tokens for invalid code points. Keep the token boundaries when storing symbols.

For line segments without grouping, include `compress.h` and call `compress(samples, tol, max_len, verbose)`. Each row contains the number of intervals, the change in value and the sum of squared residuals. This function requires finite samples and defaults to `tol=0.5`.

## Tests and benchmarks

Run the native tests from the build directory. The demo writes `benchmark_test.csv` and `performance.csv` to its working directory.

```sh
cd build
ctest -C Release --output-on-failure
cmake --build . --config Release --target cabba_benchmark
./cabba_benchmark uniform
./cabba_benchmark sine
```

The benchmark accepts `uniform`, `normal`, `walk`, `sine` or `line`. It reports the median of five runs for compression alone and for the complete encoding and reconstruction process, along with segment count and reconstruction RMSE. Multi-configuration generators usually place executables in the `Release` subdirectory.

### Compare with Python fABBA

The optional tests compare segment lengths, increments, squared errors, symbols, group centers and reconstructed samples against the [Python implementation](https://github.com/nla-group/fABBA/tree/33332e80ae2203cea939b8654b1c335d75466c33). Run the following commands from the cabba repository root in a POSIX shell with a Python environment and a pure Python checkout of fABBA.

```sh
python -m pip install "numpy>=1.24,<3" scipy pandas scikit-learn matplotlib requests joblib
export PYTHONPATH=/path/to/fABBA
cmake -S . -B build-ref -DCABBA_PYTHON_TESTS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build-ref --parallel
cd build-ref
ctest --output-on-failure
```

The tests require identical symbols and compare numbers with absolute and relative tolerances of `1e-10`. Equal norm keys retain their input order in cabba. NumPy may order ties differently, and floating-point rounding near a threshold can change the grouping.

## References

- X. Chen and S. Güttel. *An efficient aggregation method for the symbolic representation of temporal data*. ACM Transactions on Knowledge Discovery from Data, 2022.
- S. Elsworth and S. Güttel. *ABBA: adaptive Brownian bridge-based symbolic aggregation of time series*. Data Mining and Knowledge Discovery 34, 1175–1200, 2020.

## License

[BSD 3-Clause](licence) © 2022 nla-group.
