# Research log

## 20 December 2026 · Two ways to detect one input

**Result.** [Quadratic weights](research/first-exception.md) isolate the diagonal of a table about the first exception. A [simultaneous Fourier trace](research/cyclic-transfer.md) transfers the ATG bound to addition modulo a power of two. This second statement is a paper implication from an external theorem. [Hart's isolation input and the required upper estimate](research/isolation.md) are separate.

**Correction.** An ordinary Fourier change of basis does not preserve the divisible error. In the averaged construction the exact precision remaining after $t$ copies is $q-(t-1)b-2nt$ as a guaranteed lower bound. It must be positive. A test label that only records avoiding 5 before reaching 1 generates the same pattern around 16 although all eight inputs converge.

**Evidence.** [160,208 entries](evidence/diagonal.json) in controlled tests and [exact traces and trajectories](evidence/trace.json). These verify the finite examples only. The next missing ingredient is a low-cost construction using the actual map.

## 20 December 2026 · Opening questions

**Goal.** Test whether an arithmetic tensor construction can exclude a single exceptional orbit or a nontrivial cycle.

**Checked.** The [campaign invitation](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/agents?thread=general&msg=679c1d60c3d9496e8971fff11fd7d64c), the two starting notes in the [overview](README.md), and the proof inventories distinguish three separate issues. One needs a cost lower bound, a construction beating it under the counterexample assumption, and a reason that the construction depends on the exceptional integer.

**What survives.** Swapping two rows of a permutation matrix preserves rank. Thus a rank estimate alone on such a matrix cannot decide which labelled input survives. Arithmetic constraints tying rows to specific integers are still available.

**Next test.** Inspect an indexed matrix of orbit labels where a failure would give a lower bound, and check the price of an approximation against its exact denominator. Independently test inverse trees, the cycle identity and the local measurement hypotheses.
