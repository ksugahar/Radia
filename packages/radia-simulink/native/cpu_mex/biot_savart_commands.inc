void BiotSavartSegments(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if ((nrhs != 5 && nrhs != 6) || nlhs != 2)
        BadArgument("usage: [real, imaginary] = radia_mex('biot_savart.a_segments_complex', segments, obs, I_re, I_im [, n_threads])");
    std::size_t segment_count = 0, endpoints = 0, axes = 0;
    const auto segments = RealTensor3(prhs[1], segment_count, endpoints, axes, "segments");
    std::size_t obs_count = 0, columns = 0;
    const auto obs = RealMatrix(prhs[2], obs_count, columns, "obs");
    const auto current_re = RealVector(prhs[3], "I_re");
    const auto current_im = RealVector(prhs[4], "I_im");
    if (segment_count == 0 || endpoints != 2 || axes != 3 || obs_count == 0 || columns != 3
        || current_re.size() != segment_count || current_im.size() != segment_count)
        BadArgument("expected N-by-2-by-3 segments, M-by-3 observations and N currents");
    const int ns = MatrixDimension(segment_count, "segment count");
    const int np = MatrixDimension(obs_count, "observation count");
    const int requested = nrhs == 6 ? NonnegativeInteger(prhs[5], "n_threads") : 0;
    const int threads = requested == 0 ? shared_cpu_threads() : requested;
    std::vector<double> out_re(obs.size()), out_im(obs.size());
    radia::bs::AFromSegmentsComplex(
        segments.data(), ns, obs.data(), np, current_re.data(), current_im.data(),
        out_re.data(), out_im.data(), threads);
    plhs[0] = RealMatrixOutput(out_re, obs_count, 3);
    plhs[1] = RealMatrixOutput(out_im, obs_count, 3);
}

template <bool potential>
void BiotSavartTriangles(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if ((nrhs != 5 && nrhs != 6) || nlhs != 2)
        BadArgument("usage: [real, imaginary] = radia_mex('biot_savart.<a|b>_triangles_complex', vertices, J_re, J_im, obs [, n_threads])");
    std::size_t triangle_count = 0, corners = 0, axes = 0;
    const auto vertices = RealTensor3(prhs[1], triangle_count, corners, axes, "vertices");
    std::size_t re_rows = 0, re_cols = 0, im_rows = 0, im_cols = 0;
    const auto current_re = RealMatrix(prhs[2], re_rows, re_cols, "J_re");
    const auto current_im = RealMatrix(prhs[3], im_rows, im_cols, "J_im");
    std::size_t obs_count = 0, columns = 0;
    const auto obs = RealMatrix(prhs[4], obs_count, columns, "obs");
    if (triangle_count == 0 || corners != 3 || axes != 3 || obs_count == 0 || columns != 3
        || re_rows != triangle_count || im_rows != triangle_count || re_cols != 3 || im_cols != 3)
        BadArgument("expected N-by-3-by-3 vertices, N-by-3 currents and M-by-3 observations");
    const int nt = MatrixDimension(triangle_count, "triangle count");
    const int np = MatrixDimension(obs_count, "observation count");
    const int requested = nrhs == 6 ? NonnegativeInteger(prhs[5], "n_threads") : 0;
    const int threads = requested == 0 ? shared_cpu_threads() : requested;
    std::vector<double> out_re(obs.size()), out_im(obs.size());
    constexpr auto evaluate = potential ? radia::bs::AFromTrianglesComplex : radia::bs::BFromTrianglesComplex;
    evaluate(vertices.data(), nt, current_re.data(), current_im.data(), obs.data(), np,
             out_re.data(), out_im.data(), threads);
    plhs[0] = RealMatrixOutput(out_re, obs_count, 3);
    plhs[1] = RealMatrixOutput(out_im, obs_count, 3);
}
