void RadiaPlanar(const std::string& command, int nlhs, mxArray* plhs[],
                 int nrhs, const mxArray* prhs[]) {
    if (command == "radia.PlanarChargeField" || command == "radia.PlanarChargeAz") {
        CheckArity(nrhs, 4, nlhs, 1,
            "value = radia_mex('radia.PlanarChargeField|radia.PlanarChargeAz', Xq, Q, P)");
        std::size_t nq_rows = 0, nq_cols = 0, np_rows = 0, np_cols = 0;
        auto xq = RealMatrix(prhs[1], nq_rows, nq_cols, "Xq");
        auto q = RealVector(prhs[2], "Q");
        auto p = RealMatrix(prhs[3], np_rows, np_cols, "P");
        if (nq_cols != 2)
            BadArgument("Xq must have shape count-by-2");
        if (q.size() != nq_rows)
            BadArgument("Q must have one entry per Xq row");
        if (np_cols != 2)
            BadArgument("P must have shape count-by-2");
        const int nq = MatrixDimension(nq_rows, "Xq");
        const int np = MatrixDimension(np_rows, "P");
        if (command == "radia.PlanarChargeField") {
            std::vector<double> result(np_rows * 2, 0.0);
            rad_planar_charges::Field(nq, xq.data(), q.data(), np, p.data(), result.data());
            plhs[0] = RealMatrixOutput(result, np_rows, 2);
        } else {
            std::vector<double> result(np_rows, 0.0);
            rad_planar_charges::FieldAz(nq, xq.data(), q.data(), np, p.data(), result.data());
            plhs[0] = RealColumn(result);
        }
        return;
    }

    if (command == "radia.PlanarMaxwellTorqueCircle") {
        CheckArity(nrhs, 9, nlhs, 1,
            "torque = radia_mex('radia.PlanarMaxwellTorqueCircle', Xq, Q, Rc, cx, cy, n, hextx, hexty)");
        std::size_t rows = 0, cols = 0;
        auto xq = RealMatrix(prhs[1], rows, cols, "Xq");
        auto q = RealVector(prhs[2], "Q");
        if (cols != 2 || q.size() != rows)
            BadArgument("Xq must be count-by-2 and Q must match its row count");
        const double rc = Scalar(prhs[3], "Rc");
        if (rc <= 0.0)
            BadArgument("Rc must be positive");
        const int n = PositiveInteger(prhs[6], "n");
        plhs[0] = mxCreateDoubleScalar(rad_planar_charges::MaxwellTorqueCircle(
            MatrixDimension(rows, "Xq"), xq.data(), q.data(), rc,
            Scalar(prhs[4], "cx"), Scalar(prhs[5], "cy"), n,
            Scalar(prhs[7], "hextx"), Scalar(prhs[8], "hexty")));
        return;
    }

    CheckArity(nrhs, 9, nlhs, 1,
        "force = radia_mex('radia.PlanarMaxwellForceCircle', Xq, Q, Rc, cx, cy, n, hextx, hexty)");
    std::size_t rows = 0, cols = 0;
    auto xq = RealMatrix(prhs[1], rows, cols, "Xq");
    auto q = RealVector(prhs[2], "Q");
    if (cols != 2 || q.size() != rows)
        BadArgument("Xq must be count-by-2 and Q must match its row count");
    const double rc = Scalar(prhs[3], "Rc");
    if (rc <= 0.0)
        BadArgument("Rc must be positive");
    const int n = PositiveInteger(prhs[6], "n");
    std::vector<double> force(2, 0.0);
    rad_planar_charges::MaxwellForceCircle(
        MatrixDimension(rows, "Xq"), xq.data(), q.data(), rc,
        Scalar(prhs[4], "cx"), Scalar(prhs[5], "cy"), n,
        Scalar(prhs[7], "hextx"), Scalar(prhs[8], "hexty"), force.data());
    plhs[0] = RealRow(force);
}
