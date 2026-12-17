# Classic CPU field oracle

The approved 32-group threshold criterion and its approval are in record.json.

The replay uses frozen values from 40-digit mpmath Gauss–Legendre quadrature. Magnetic sources use the surface-charge integral, with equal and opposite prism-interface charges cancelling. The tetrahedron and pyramid use an oriented triangular face decomposition and tensor quadrature transformed to each triangle. For current, differentiating 1/|x-y| in source coordinates gives (x-y)/|x-y|^3. The divergence theorem converts the Biot–Savart volume integral to a surface integral of J cross n divided by |x-y|. The difference between two quadrature orders measures reference consistency empirically.

The fixed stencil contains eight sources, each with near/edge/corner observations and three far-distance groups. Wheel replay uses the archived binary64 reference vectors, so mpmath is needed only to regenerate the reference. The wrong-order probe substitutes the field from a compiled production-kernel probe with the first quadrature axis forced to order one at one current-bar observation and runs the same threshold evaluation.

The local Windows wheel replaces the prior exact Windows wheel's native classic-field extension with a clean scratch build of that extension from aa6b063e. The remaining packaged sources and native module sources are unchanged across the two revisions. The wheel was repacked with fresh RECORD hashes and its installed Radia payload was compared byte-for-byte with archive members.
