"""Thread bound shared by tests that use several NGSolve threads only for speed."""

import os


def LimitThreads(count):
    """Use at most count threads and never more than a pytest worker may use.

    The parallel test tiers give each worker RADIA_TEST_NGSOLVE_THREADS. A test
    that needs a fixed count must be marked serial_cores instead.
    """
    import ngsolve as ng

    ng.SetNumThreads(min(count, int(os.environ.get("RADIA_TEST_NGSOLVE_THREADS", count))))
