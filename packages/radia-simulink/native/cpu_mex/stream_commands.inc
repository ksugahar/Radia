void StreamACATSVD(int nlhs, mxArray* plhs[], int nrhs,
                   const mxArray* prhs[]) {
    CheckArity(nrhs, 5, nlhs, 4,
        "[U,S,V,k_aca] = radia_mex('stream.aca_tsvd', A, modes, kmax, aca_eps)");
    std::size_t rows = 0, cols = 0;
    const auto matrix = RealMatrix(prhs[1], rows, cols, "A");
    if (rows == 0 || cols == 0 ||
        rows > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
        cols > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("A must be a nonempty matrix with native integer dimensions");
    const int modes = PositiveInteger(prhs[2], "modes");
    const int kmax = NonnegativeInteger(prhs[3], "kmax");
    const double aca_eps = Scalar(prhs[4], "aca_eps");
    if (aca_eps <= 0.0)
        BadArgument("aca_eps must be positive");
    if (!std::all_of(matrix.begin(), matrix.end(),
                     [](double value) { return std::isfinite(value); }))
        BadArgument("A must contain finite values");

    const int row_count = static_cast<int>(rows);
    const int col_count = static_cast<int>(cols);
    const auto result = radia::stream_function::ACATSVD(
        row_count, col_count,
        [&matrix, col_count](int row, int col) {
            return matrix[static_cast<std::size_t>(row) * col_count + col];
        }, modes, kmax, aca_eps);
    plhs[0] = RealMatrixOutput(result.U, result.M, result.modes);
    plhs[1] = RealColumn(result.S);
    plhs[2] = RealMatrixOutput(result.V, result.N, result.modes);
    plhs[3] = mxCreateDoubleScalar(result.k_aca);
}
