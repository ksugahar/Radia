void RadiaEquivalenceSource(std::string_view command, int nlhs, mxArray* plhs[],
                            int nrhs, const mxArray* prhs[]) {
    if (command == "equivalence.static_h") {
        if ((nrhs != 6 && nrhs != 7) || nlhs != 1)
            BadArgument("usage: H = radia_mex('equivalence.static_h', centroids, normals, areas, H_surf, obs [, n_threads])");
        std::size_t face_rows = 0, face_cols = 0, normal_rows = 0, normal_cols = 0;
        std::size_t field_rows = 0, field_cols = 0, obs_rows = 0, obs_cols = 0;
        auto centroids = RealMatrix(prhs[1], face_rows, face_cols, "centroids");
        auto normals = RealMatrix(prhs[2], normal_rows, normal_cols, "normals");
        auto areas = RealVector(prhs[3], "areas");
        auto H_surf = RealMatrix(prhs[4], field_rows, field_cols, "H_surf");
        auto obs = RealMatrix(prhs[5], obs_rows, obs_cols, "obs");
        if (face_cols != 3 || normal_cols != 3 || field_cols != 3 || obs_cols != 3 ||
            normal_rows != face_rows || areas.size() != face_rows || field_rows != face_rows)
            BadArgument("centroids, normals, H_surf, and obs must be count-by-3; face arrays must match");
        const int requested = nrhs == 7 ? NonnegativeInteger(prhs[6], "n_threads") : 0;
        const int n_threads = requested == 0 ? shared_cpu_threads() : requested;
        std::vector<double> output(obs_rows * 3, 0.0);
        radia::eqsrc::EvaluateStaticH(
            centroids.data(), normals.data(), areas.data(), H_surf.data(),
            MatrixDimension(face_rows, "centroids"), obs.data(),
            MatrixDimension(obs_rows, "obs"), output.data(), n_threads);
        plhs[0] = RealMatrixOutput(output, obs_rows, 3);
        return;
    }

    if ((nrhs != 10 && nrhs != 11) || nlhs != 4)
        BadArgument("usage: [Ere,Eim,Hre,Him] = radia_mex('equivalence.harmonic', centroids, normals, areas, Ere, Eim, Hre, Him, obs, omega [, n_threads])");
    std::size_t face_rows = 0, face_cols = 0, normal_rows = 0, normal_cols = 0;
    std::size_t er_rows = 0, er_cols = 0, ei_rows = 0, ei_cols = 0;
    std::size_t hr_rows = 0, hr_cols = 0, hi_rows = 0, hi_cols = 0;
    std::size_t obs_rows = 0, obs_cols = 0;
    auto centroids = RealMatrix(prhs[1], face_rows, face_cols, "centroids");
    auto normals = RealMatrix(prhs[2], normal_rows, normal_cols, "normals");
    auto areas = RealVector(prhs[3], "areas");
    auto E_re = RealMatrix(prhs[4], er_rows, er_cols, "E_re");
    auto E_im = RealMatrix(prhs[5], ei_rows, ei_cols, "E_im");
    auto H_re = RealMatrix(prhs[6], hr_rows, hr_cols, "H_re");
    auto H_im = RealMatrix(prhs[7], hi_rows, hi_cols, "H_im");
    auto obs = RealMatrix(prhs[8], obs_rows, obs_cols, "obs");
    const double omega = Scalar(prhs[9], "omega");
    if (omega <= 0.0)
        BadArgument("omega must be positive for equivalence.harmonic");
    if (face_cols != 3 || normal_cols != 3 || er_cols != 3 || ei_cols != 3 ||
        hr_cols != 3 || hi_cols != 3 || obs_cols != 3 ||
        normal_rows != face_rows || areas.size() != face_rows ||
        er_rows != face_rows || ei_rows != face_rows ||
        hr_rows != face_rows || hi_rows != face_rows)
        BadArgument("all equivalence face arrays must have matching count-by-3 shapes");
    const int requested = nrhs == 11 ? NonnegativeInteger(prhs[10], "n_threads") : 0;
    const int n_threads = requested == 0 ? shared_cpu_threads() : requested;
    std::vector<double> E_re_out(obs_rows * 3, 0.0), E_im_out(obs_rows * 3, 0.0);
    std::vector<double> H_re_out(obs_rows * 3, 0.0), H_im_out(obs_rows * 3, 0.0);
    radia::eqsrc::EvaluateHarmonic(
        centroids.data(), normals.data(), areas.data(), E_re.data(), E_im.data(),
        H_re.data(), H_im.data(), MatrixDimension(face_rows, "centroids"),
        obs.data(), MatrixDimension(obs_rows, "obs"), omega,
        E_re_out.data(), E_im_out.data(), H_re_out.data(), H_im_out.data(), n_threads);
    plhs[0] = RealMatrixOutput(E_re_out, obs_rows, 3);
    plhs[1] = RealMatrixOutput(E_im_out, obs_rows, 3);
    plhs[2] = RealMatrixOutput(H_re_out, obs_rows, 3);
    plhs[3] = RealMatrixOutput(H_im_out, obs_rows, 3);
}
