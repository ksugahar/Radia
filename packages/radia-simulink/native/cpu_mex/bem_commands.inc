template <bool p2>
void BemGalerkin(int nlhs, mxArray* plhs[],
                 int nrhs, const mxArray* prhs[]) {
    const int required = p2 ? 6 : 4;
    const int maximum = required + 3;
    if (nlhs != 2 || nrhs < required || nrhs > maximum)
        BadArgument(p2
            ? "usage: [SL,DL] = radia_mex('bem.assemble_sldl_p2', verts, tris, "
              "p2_nodes, dofs_per_tri, n_dof [, regular_degree, singular_n_q, n_threads])"
            : "usage: [SL,DL] = radia_mex('bem.assemble_sldl', verts, tris, "
              "p2_nodes [, regular_degree, singular_n_q, n_threads])");

    std::size_t vertex_rows = 0, vertex_cols = 0;
    const auto vertices = RealMatrix(prhs[1], vertex_rows, vertex_cols, "verts");
    if (vertex_rows == 0 || vertex_cols != 3)
        BadArgument("verts must have shape (n_vertices,3)");
    std::size_t triangle_rows = 0, triangle_cols = 0;
    const auto triangles = IntegerMatrix<std::int64_t>(
        prhs[2], triangle_rows, triangle_cols, "tris");
    if (triangle_rows == 0 || triangle_cols != 3)
        BadArgument("tris must have shape (n_triangles,3)");
    std::size_t p2_rows = 0, p2_cols = 0;
    const auto p2_nodes = RealMatrix(prhs[3], p2_rows, p2_cols, "p2_nodes");
    if (p2_rows != triangle_rows || p2_cols != 18)
        BadArgument("p2_nodes must have shape (n_triangles,18)");
    if (vertex_rows > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
        triangle_rows > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("too many vertices or triangles");

    if (!AllFinite(vertices) || !AllFinite(p2_nodes)
        || std::any_of(triangles.begin(), triangles.end(), [vertex_rows](std::int64_t index) {
               return index < 0 || static_cast<std::size_t>(index) >= vertex_rows;
           }))
        BadArgument("BEM requires finite coordinates and valid zero-based triangle indices");
    int n_dof = static_cast<int>(vertex_rows);
    std::vector<std::int64_t> dofs;
    if constexpr (p2) {
        std::size_t dof_rows = 0, dof_cols = 0;
        dofs = IntegerMatrix<std::int64_t>(prhs[4], dof_rows, dof_cols, "dofs_per_tri");
        if (dof_rows != triangle_rows || dof_cols != 6)
            BadArgument("dofs_per_tri must have shape (n_triangles,6)");
        n_dof = PositiveInteger(prhs[5], "n_dof");
        if (std::any_of(dofs.begin(), dofs.end(), [n_dof](std::int64_t index) {
                return index < 0 || index >= n_dof;
            }))
            BadArgument("BEM requires valid zero-based DOF indices");
    }
    const int regular_degree = nrhs > required ? PositiveInteger(prhs[required], "regular_quad_degree") : 11;
    const int singular_order = nrhs > required + 1 ? PositiveInteger(prhs[required + 1], "singular_n_q") : 8;
    const int requested = nrhs > required + 2 ? NonnegativeInteger(prhs[required + 2], "n_threads") : 0;
    const int n_threads = requested == 0 ? shared_cpu_threads() : requested;

    const auto destroy = &mxDestroyArray;
    std::unique_ptr<mxArray, decltype(destroy)> sl(mxCreateDoubleMatrix(n_dof, n_dof, mxREAL), destroy);
    std::unique_ptr<mxArray, decltype(destroy)> dl(mxCreateDoubleMatrix(n_dof, n_dof, mxREAL), destroy);
    if constexpr (p2) {
        radia::bem::AssembleSLDL_P2(
            vertices.data(), static_cast<int>(vertex_rows), triangles.data(),
            static_cast<int>(triangle_rows), p2_nodes.data(), dofs.data(), n_dof,
            regular_degree, singular_order, n_threads, mxGetDoubles(sl.get()), mxGetDoubles(dl.get()));
    } else {
        radia::bem::AssembleSLDL(
            vertices.data(), static_cast<int>(vertex_rows), triangles.data(),
            static_cast<int>(triangle_rows), p2_nodes.data(), regular_degree,
            singular_order, n_threads, mxGetDoubles(sl.get()), mxGetDoubles(dl.get()));
    }
    radia::matlab::transpose_square_in_place(sl.get());
    radia::matlab::transpose_square_in_place(dl.get());
    plhs[0] = sl.release();
    plhs[1] = dl.release();
}
