void HybridSolve(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1, "x = radia_mex('hybrid_vim.solve', A, b)");
    std::size_t ar = 0, ac = 0, br = 0, bc = 0;
    const auto a = ComplexMatrix(prhs[1], ar, ac, "A");
    const auto b = ComplexMatrix(prhs[2], br, bc, "b");
    const auto result = radia::hybrid_vim::DenseSolve(
        a, MatrixDimension(ar, "matrix dimension"), MatrixDimension(ac, "matrix dimension"),
        b, MatrixDimension(br, "matrix dimension"), MatrixDimension(bc, "matrix dimension"));
    plhs[0] = ComplexMatrixOutput(result, ar, bc);
}

void HybridSchur(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 5, nlhs, 1,
        "S = radia_mex('hybrid_vim.schur', Kkk, Kke, Kek, Kee)");
    std::size_t kkr = 0, kkc = 0, ker = 0, kec = 0;
    std::size_t ekr = 0, ekc = 0, eer = 0, eec = 0;
    const auto kk = ComplexMatrix(prhs[1], kkr, kkc, "Kkk");
    const auto ke = ComplexMatrix(prhs[2], ker, kec, "Kke");
    const auto ek = ComplexMatrix(prhs[3], ekr, ekc, "Kek");
    const auto ee = ComplexMatrix(prhs[4], eer, eec, "Kee");
    const auto result = radia::hybrid_vim::DenseSchurComplement(
        kk, MatrixDimension(kkr, "matrix dimension"), MatrixDimension(kkc, "matrix dimension"),
        ke, MatrixDimension(ker, "matrix dimension"), MatrixDimension(kec, "matrix dimension"),
        ek, MatrixDimension(ekr, "matrix dimension"), MatrixDimension(ekc, "matrix dimension"),
        ee, MatrixDimension(eer, "matrix dimension"), MatrixDimension(eec, "matrix dimension"));
    plhs[0] = ComplexMatrixOutput(result, kkr, kkc);
}

void HybridScalar(std::string_view command, int nlhs, mxArray* plhs[],
                  int nrhs, const mxArray* prhs[]) {
    Complex result;
    if (command == "hybrid_vim.skin_impedance") {
        CheckArity(nrhs, 4, nlhs, 1,
            "z = radia_mex('hybrid_vim.skin_impedance', s, sigma, mu)");
        result = radia::hybrid_vim::SkinImpedance(
            ComplexScalar(prhs[1], "s"), Scalar(prhs[2], "sigma"),
            Scalar(prhs[3], "mu"));
    } else if (command == "hybrid_vim.sibc_admittance_tail") {
        CheckArity(nrhs, 5, nlhs, 1,
            "y = radia_mex('hybrid_vim.sibc_admittance_tail', s, measure, sigma, mu)");
        result = radia::hybrid_vim::SIBCAdmittanceTail(
            ComplexScalar(prhs[1], "s"), Scalar(prhs[2], "surface_measure"),
            Scalar(prhs[3], "sigma"), Scalar(prhs[4], "mu"));
    } else if (command == "hybrid_vim.sibc_termination_impedance") {
        CheckArity(nrhs, 4, nlhs, 1,
            "z = radia_mex('hybrid_vim.sibc_termination_impedance', s, k_sibc, d)");
        result = radia::hybrid_vim::SIBCSchurTerminationImpedance(
            ComplexScalar(prhs[1], "s"), Scalar(prhs[2], "k_sibc"),
            Scalar(prhs[3], "d"));
    } else {
        CheckArity(nrhs, 4, nlhs, 1,
            "y = radia_mex('hybrid_vim.sibc_termination_admittance', s, k_sibc, d)");
        result = radia::hybrid_vim::SIBCSchurTerminationAdmittance(
            ComplexScalar(prhs[1], "s"), Scalar(prhs[2], "k_sibc"),
            Scalar(prhs[3], "d"));
    }
    plhs[0] = ComplexScalarOutput(result);
}
