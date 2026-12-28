---
name: cpu-gpu-same-source
description: Check that the CPU and GPU routes of a calculation use one source file for each formula, find formulas written twice, and join them. Use when adding or changing a GPU route or a kernel, when CPU and GPU results differ, when a fix or a speed-up reaches only one side, and before a release that changes GPU code.
---

# One formula, one file, two backends

Agreement of results does not show that both backends use the same formula: two
copies can agree today and drift apart with the next fix. Check the source as
well as the numbers.

## The rule

- A formula, its constants, thresholds and special cases live in one portable
  header, normally in `src/core`, that compiles as host code and as device code.
- GPU files hold launches, memory, reductions and data layout. They hold no
  second copy of the mathematics.
- A deliberately different algorithm is allowed when the reason is written down,
  together with what must still agree (tolerance, stopping rule, final result).
- A correction or an improvement that helps both backends goes into both. With a
  shared header that is automatic.

## Classes for an inventory

| Class | Meaning | Action |
|---|---|---|
| S | One file included by both backends | Keep |
| D | The same mathematics written twice | Compare, then join |
| N | Different algorithm on purpose | Record the reason and what must agree |
| C, G | Only one backend has it | Record it; check the claim |

Look at the entries of the matrix, far-field compression, material law, load,
preconditioner, stopping rules and field evaluation. Look at Python too: tables,
quadrature rules, tolerances and physical constants are often repeated there.

## Three checks

1. **Source list, on every push.** A manifest names the shared file of every
   route and the reason for every class N entry. A contract test fails when a
   route stops including its shared file, or when a new GPU source that computes
   something has no entry. It runs in seconds and needs no GPU. It cannot
   recognise a copied formula inside a listed file.
2. **Change one coefficient, when a kernel is added or changed.** In a scratch
   build, change one coefficient in the shared file. The results of both
   backends must move by the same amount. A backend whose result stays the same
   uses another copy. Restore the file and check that both results return. This
   is the only check here that finds a hidden copy.
3. **Small models, in the GPU agreement lane.** Compare CPU and GPU results
   within the adopted limits. This finds compiler and precision effects.

To compare two copies without a GPU, compile the device function as host code
and give both the same inputs. Include cases near each threshold: touching and
near pairs, thin elements, elements away from the origin, very small and very
large sizes, rotated elements. Include invalid input too: `std::min` and
`std::fmin` treat NaN differently, so one side can return a plausible number
where the other returns NaN.

Compare decisions as well as formulas: stopping rules, step control and rank
limits. Test them where the change is as small as the rounding error of the
quantity that is compared.

## Joining two copies

1. Measure the difference first. A difference that gives a wrong value is a
   defect: correct it now and add a test that fails without the correction.
2. Choose the better formula by accuracy against a high-precision reference and
   by time on both backends, not by where it was written first.
3. Move it to the portable header, remove both old copies in the same change and
   search for callers of the old names.
4. Repeat check 2 on the joined kernel, then the small models.
5. Measure the time of both backends before and after. Precision chosen for the
   GPU (FP32 products with FP64 sums, for example) stays a parameter of the
   shared formula, not a reason for a second copy.

## Reporting

Give the count per class, every measured difference with its inputs, the order
in which copies should be joined, and what was read but not measured. Do not call
two copies equal because they look alike.
