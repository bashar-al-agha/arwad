# The laws, checked in another language

The laws of the [specification](../spec/) are checked here on random data by a program that shares nothing with Arwad's engines but the data and the results ([ADR-0025](../docs/adr/0025-specification.md)). It is written in [Blood](https://github.com/anomalyco/blood) and calls the machine code that users get, without R in between.

| File | What it is |
|---|---|
| [`blood/glm_tests.blood`](blood/glm_tests.blood), [`blood/mga_count_tests.blood`](blood/mga_count_tests.blood) | One test for each law, named after it. Each is also shown a falsified result, which it has to notice |
| [`blood/cvpat_pair_tests.blood`](blood/cvpat_pair_tests.blood) | Checks the installed R validator on all 4,096 pairs of three keys from 0 to 3. The generated file contains its decisions for these synthetic cases. |
| [`blood/laws_tests.blood`](blood/laws_tests.blood) | How close is close, and how many data sets are drawn |
| [`blood/regression.blood`](blood/regression.blood), [`blood/existence.blood`](blood/existence.blood) | Random data, and what can be said about a result from the data alone |
| [`blood/numbers.blood`](blood/numbers.blood) | The few numerical tools of the checks, with nothing from the engines |
| [`flat/`](flat/) | The part in C that lets a program without R call an engine |
| `blood/engines.blood`, `flat/engines.c`, `blood/vendor/` | Written by [`scripts/flat.R`](../scripts/flat.R) from the package's table of engines; not in the repository |

If a law fails, Blood looks for the smallest data set with which it still fails, and prints it.

GitHub runs the checks after every change, with 20,000 random data sets for each law (job *Laws of the specification* in [`r-check.yml`](../.github/workflows/r-check.yml)), and [`scripts/spec.R`](../scripts/spec.R) stops the build when a law has no test, a test names a law that does not exist, or a falsified result went unnoticed. The summary of each run has a table of the laws.

## Running them

On Linux, with R, a C compiler and [Blood 0.0.26](https://github.com/anomalyco/blood/releases/tag/v0.0.26), from the root of the repository:

```sh
curl -fsSLO https://arwad.dev/src/contrib/PACKAGES                    # the version is in this file
curl -fsSLO https://arwad.dev/src/contrib/arwad_<version>.tar.gz      # the package with its engines
R CMD INSTALL arwad_<version>.tar.gz && tar -xzf arwad_<version>.tar.gz
Rscript scripts/flat.R arwad/src verify
cd verify/blood && blood pkg lock
export LIBRARY_PATH=$PWD/vendor/lib LD_LIBRARY_PATH=$PWD/vendor/lib:$(R RHOME)/lib
blood test --engine native --show-output
```
