void EVRSTMethodAlgebra(int nlhs, mxArray* plhs[], int nrhs,
                        const mxArray* prhs[]) {
    CheckArity(nrhs, 8, nlhs, 1,
        "out = radia_mex('evrs.tmethod', curl_map, div_map, grad_map, "
        "evrs_map, resistance_current, inductance_current, port_current)");

    std::size_t curl_rows = 0, curl_cols = 0;
    std::size_t div_rows = 0, div_cols = 0;
    std::size_t grad_rows = 0, grad_cols = 0;
    std::size_t evrs_rows = 0, evrs_cols = 0;
    std::size_t resistance_rows = 0, resistance_cols = 0;
    std::size_t inductance_rows = 0, inductance_cols = 0;
    std::size_t port_rows = 0, port_cols = 0;

    const auto curl = RealMatrix(prhs[1], curl_rows, curl_cols, "curl_map");
    const auto div = RealMatrix(prhs[2], div_rows, div_cols, "div_map");
    const auto grad = RealMatrix(prhs[3], grad_rows, grad_cols, "grad_map");
    const auto evrs = RealMatrix(prhs[4], evrs_rows, evrs_cols, "evrs_map");
    const auto resistance = RealMatrix(prhs[5], resistance_rows, resistance_cols,
                                        "resistance_current");
    const auto inductance = RealMatrix(prhs[6], inductance_rows, inductance_cols,
                                       "inductance_current");
    const auto port = RealMatrix(prhs[7], port_rows, port_cols, "port_current");

    const auto r = radia::evrs::BuildTMethodAlgebra(
        curl, MatrixDimension(curl_rows, "curl_map rows"),
        MatrixDimension(curl_cols, "curl_map columns"),
        div, MatrixDimension(div_rows, "div_map rows"),
        MatrixDimension(div_cols, "div_map columns"),
        grad, MatrixDimension(grad_rows, "grad_map rows"),
        MatrixDimension(grad_cols, "grad_map columns"),
        evrs, MatrixDimension(evrs_rows, "evrs_map rows"),
        MatrixDimension(evrs_cols, "evrs_map columns"),
        resistance, MatrixDimension(resistance_rows, "resistance rows"),
        MatrixDimension(resistance_cols, "resistance columns"),
        inductance, MatrixDimension(inductance_rows, "inductance rows"),
        MatrixDimension(inductance_cols, "inductance columns"),
        port, MatrixDimension(port_rows, "port rows"),
        MatrixDimension(port_cols, "port columns"));

    const char* fields[] = {
        "current_evrs", "resistance_t", "inductance_t", "resistance_evrs",
        "inductance_evrs", "port_t", "port_evrs", "diagnostics"};
    plhs[0] = mxCreateStructMatrix(1, 1, 8, fields);
    mxSetField(plhs[0], 0, "current_evrs",
               RealMatrixOutput(r.current_evrs, r.n_current, r.n_evrs));
    mxSetField(plhs[0], 0, "resistance_t",
               RealMatrixOutput(r.resistance_t, r.n_t, r.n_t));
    mxSetField(plhs[0], 0, "inductance_t",
               RealMatrixOutput(r.inductance_t, r.n_t, r.n_t));
    mxSetField(plhs[0], 0, "resistance_evrs",
               RealMatrixOutput(r.resistance_evrs, r.n_evrs, r.n_evrs));
    mxSetField(plhs[0], 0, "inductance_evrs",
               RealMatrixOutput(r.inductance_evrs, r.n_evrs, r.n_evrs));
    mxSetField(plhs[0], 0, "port_t",
               RealMatrixOutput(r.port_t, r.n_t, r.n_ports));
    mxSetField(plhs[0], 0, "port_evrs",
               RealMatrixOutput(r.port_evrs, r.n_evrs, r.n_ports));

    const char* diagnostic_fields[] = {
        "n_current", "n_t", "n_phi", "n_evrs", "n_ports", "n_rho",
        "div_curl_norm", "div_evrs_norm", "resistance_gauge_norm",
        "inductance_gauge_norm", "port_gauge_norm", "resistance_symmetry_norm",
        "inductance_symmetry_norm", "evrs_resistance_symmetry_norm",
        "evrs_inductance_symmetry_norm", "evrs_resistance_galerkin_residual",
        "evrs_inductance_galerkin_residual"};
    mxArray* diagnostics = mxCreateStructMatrix(1, 1, 17, diagnostic_fields);
    mxSetField(diagnostics, 0, "n_current", mxCreateDoubleScalar(r.n_current));
    mxSetField(diagnostics, 0, "n_t", mxCreateDoubleScalar(r.n_t));
    mxSetField(diagnostics, 0, "n_phi", mxCreateDoubleScalar(r.n_phi));
    mxSetField(diagnostics, 0, "n_evrs", mxCreateDoubleScalar(r.n_evrs));
    mxSetField(diagnostics, 0, "n_ports", mxCreateDoubleScalar(r.n_ports));
    mxSetField(diagnostics, 0, "n_rho", mxCreateDoubleScalar(r.n_rho));
    mxSetField(diagnostics, 0, "div_curl_norm",
               mxCreateDoubleScalar(r.div_curl_norm));
    mxSetField(diagnostics, 0, "div_evrs_norm",
               mxCreateDoubleScalar(r.div_evrs_norm));
    mxSetField(diagnostics, 0, "resistance_gauge_norm",
               mxCreateDoubleScalar(r.resistance_gauge_norm));
    mxSetField(diagnostics, 0, "inductance_gauge_norm",
               mxCreateDoubleScalar(r.inductance_gauge_norm));
    mxSetField(diagnostics, 0, "port_gauge_norm",
               mxCreateDoubleScalar(r.port_gauge_norm));
    mxSetField(diagnostics, 0, "resistance_symmetry_norm",
               mxCreateDoubleScalar(r.resistance_symmetry_norm));
    mxSetField(diagnostics, 0, "inductance_symmetry_norm",
               mxCreateDoubleScalar(r.inductance_symmetry_norm));
    mxSetField(diagnostics, 0, "evrs_resistance_symmetry_norm",
               mxCreateDoubleScalar(r.evrs_resistance_symmetry_norm));
    mxSetField(diagnostics, 0, "evrs_inductance_symmetry_norm",
               mxCreateDoubleScalar(r.evrs_inductance_symmetry_norm));
    mxSetField(diagnostics, 0, "evrs_resistance_galerkin_residual",
               mxCreateDoubleScalar(r.evrs_resistance_galerkin_residual));
    mxSetField(diagnostics, 0, "evrs_inductance_galerkin_residual",
               mxCreateDoubleScalar(r.evrs_inductance_galerkin_residual));
    mxSetField(plhs[0], 0, "diagnostics", diagnostics);
}
