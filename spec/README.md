# The specification of Arwad

Arwad owns the statistical specification. R, Goose and Blood are implementation technologies underneath it ([ADR-0025](../docs/adr/0025-specification.md)).

## Five principles

1. **Compatibility.** Preserve researchers' existing R workflows.
2. **Performance.** Accelerate computationally intensive statistics.
3. **Verification.** Detect supported categories of statistical mistakes.
4. **Uncertainty.** Preserve statistical dependence throughout calculations.
5. **Reproducibility.** Make scientific conclusions independently inspectable.

## The methods

| Method | Specification | Laws | Checked |
|---|---|---|---|
| Generalised linear models: logistic, Poisson and linear regression | [methods/glm](methods/glm/) | GLM-1 to GLM-10 | in Blood on random data, in R on the reference cases |
| The count behind the comparison of two groups in PLS-SEM | [methods/mga-count](methods/mga-count/) | MGA-1 and MGA-2 | in Blood on random data |
| Pairing observations for a CVPAT comparison | [methods/cvpat-pair](methods/cvpat-pair/) | PAIR-1 to PAIR-6 | key decisions in Blood and R; targets, folds and random state in R |

The other methods are described in their [decision records](../docs/adr/) and get their specifications one by one. The part of R that Arwad compiles is in [subset-v0.md](subset-v0.md).

## What a specification contains

1. **The question** a researcher asks, in plain words.
2. **What goes in and what comes out.**
3. **The definition** of the result, complete enough to calculate it without looking at any program.
4. **The laws**: statements that hold for every data set and can be checked from the data and the result alone. Each has a number, such as GLM-1, and a tolerance.
5. **The five principles**, and what each means for this method.
6. **Reference cases**: data sets with results that were calculated without any implementation of Arwad, with their source.
7. **The limits**: what the method does not say.

## The rules

- A change of a method starts here, with a new version of its specification. The implementations follow.
- A law without a test, or a test for a law that does not exist, stops the build: [`scripts/spec.R`](../scripts/spec.R).
- Where another package breaks a law, the specification does not change. The difference is written down, and Arwad tells the user.
