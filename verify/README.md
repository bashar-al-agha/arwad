# The laws, checked in another language

The laws of the [specification](../spec/) are checked here on random data by a program that shares nothing with Arwad's engines but the data and the results ([ADR-0025](../docs/adr/0025-specification.md)). It is written in [Blood](https://github.com/anomalyco/blood) and calls the machine code that users get, without R in between.

| File | What it is |
|---|---|
| [`blood/glm_tests.blood`](blood/glm_tests.blood), [`blood/mga_count_tests.blood`](blood/mga_count_tests.blood) | One test for each law, named after it. Each is also shown a falsified result, which it has to notice |
| [`blood/cvpat_pair_tests.blood`](blood/cvpat_pair_tests.blood) | Checks the installed R validator on all 4,096 pairs of three keys from 0 to 3. The generated file contains its decisions for these synthetic cases. |
| [`blood/laws_tests.blood`](blood/laws_tests.blood) | How close is close, and how many data sets are drawn |
| [`blood/regression.blood`](blood/regression.blood), [`blood/existence.blood`](blood/existence.blood), [`blood/least.blood`](blood/least.blood) | Random data, and what can be said about a result from the data alone |
| [`blood/numbers.blood`](blood/numbers.blood) | The few numerical tools of the checks, with nothing from the engines |
| [`flat/`](flat/) | The part in C that lets a program without R call an engine |
| `blood/engines.blood`, `flat/engines.c`, `blood/vendor/` | Written by [`scripts/flat.R`](../scripts/flat.R) from the package's table of engines; not in the repository |

If a law fails, Blood looks for the smallest data set with which it still fails, and prints it.

GitHub runs the Blood checks with 20,000 random trials per tested law in
[`r-check.yml`](../.github/workflows/r-check.yml). The remaining laws have
R tests. [`scripts/spec.R`](../scripts/spec.R) checks coverage and the results
of the falsification tests. The run summary lists the laws and test languages.

## Running them

On Linux, use R, a C compiler and [Blood 0.0.26](https://github.com/anomalyco/blood/releases/tag/v0.0.26).
Use the source package with ready-made engines from the **same revision**
as the tests. A published package may predate a check. To build from this
checkout, set `ARWAD_GOOSE` to the Goose executable and run the following
commands from the repository root. The temporary library keeps the test build
separate from your installed packages.

```sh
(
set -eu
work=$(mktemp -d)
mkdir "$work/lib"
export R_LIBS="$work/lib"
Rscript scripts/spec.R
R CMD INSTALL --no-docs r
cp -r r "$work/arwad"
Rscript scripts/engines.R "$work/arwad"
(cd "$work" && R CMD build arwad && R CMD INSTALL arwad_*.tar.gz)
Rscript scripts/flat.R "$work/arwad/src" verify
cd verify/blood
blood pkg lock
export LIBRARY_PATH=$PWD/vendor/lib LD_LIBRARY_PATH=$PWD/vendor/lib:$(R RHOME)/lib
blood test --engine native --show-output > "$work/laws.txt" 2>&1 || {
  cat "$work/laws.txt"
  exit 1
}
cd ../..
Rscript scripts/spec.R "$work/laws.txt"
)
```
