std::uint64_t RegisterChargeGram(std::unique_ptr<ChargeGramHandle> gram) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const std::uint64_t handle = next_handle++;
    charge_gram_registry.emplace(handle, std::move(gram));
    mexLock();
    return handle;
}

ChargeGramHandle& ChargeGram(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = charge_gram_registry.find(handle);
    if (found == charge_gram_registry.end())
        BadArgument("invalid or stale HACApK charge-Gram handle");
    return *found->second;
}

void ChargeGramDestroy(int nlhs, mxArray**, int nrhs, const mxArray** prhs) {
    CheckArity(nrhs, 2, nlhs, 0, "hacapk.charge_gram.destroy requires one handle");
    DestroyRegistered(charge_gram_registry, Handle(prhs[1]),
                      "invalid or stale HACApK charge-Gram handle");
}

HACApKBoundaryHandle& HACApKBoundary(std::uint64_t token, bool peec) {
    const auto found = hacapk_boundary_registry.find(token);
    if (found == hacapk_boundary_registry.end() || found->second->peec != peec)
        BadArgument("invalid, stale or wrong-family HACApK handle");
    return *found->second;
}

template <bool PEEC>
void HACApKBoundaryCreate(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, PEEC ? 7 : 3, nlhs, 1, "invalid HACApK constructor arguments");
    std::size_t rows = 0, columns = 0, other_rows = 0, other_columns = 0;
    auto coordinates = RealMatrix(in[1], rows, columns, "coordinates");
    auto entries = RealMatrix(in[2], other_rows, other_columns,
                              PEEC ? "directions" : "entries");
    if (rows == 0 || rows > INT_MAX || columns != 3 || other_rows != rows
        || other_columns != (PEEC ? 3 : rows) || !AllFinite(coordinates) || !AllFinite(entries))
        BadArgument("HACApK geometry and entries must have finite values and matching dimensions");
    auto holder = std::make_unique<HACApKBoundaryHandle>();
    holder->peec = PEEC;
    if constexpr (PEEC) {
        const auto lengths = FixedRealVector(in[3], rows, "lengths");
        const auto widths = FixedRealVector(in[4], rows, "widths");
        const auto heights = FixedRealVector(in[5], rows, "heights");
        const auto sigmas = FixedRealVector(in[6], rows, "conductivities");
        if (!AllFinite(lengths) || !AllFinite(widths) || !AllFinite(heights) || !AllFinite(sigmas))
            BadArgument("PEEC dimensions and conductivities must be finite");
        holder->builder = std::make_unique<radia::PEECMatrixBuilder>();
        for (std::size_t row = 0; row < rows; ++row) {
            const auto offset = 3 * row;
            const double direction_norm = std::hypot(entries[offset], entries[offset + 1], entries[offset + 2]);
            const TVector3d direction(entries[offset], entries[offset + 1], entries[offset + 2]);
            if (lengths[row] <= 0 || widths[row] <= 0 || heights[row] <= 0 || sigmas[row] <= 0
                || !std::isfinite(direction_norm) || direction_norm == 0)
                BadArgument("PEEC requires positive dimensions and conductivity and nonzero directions");
            holder->builder->AddSegment(radia::PEECSegment(
                TVector3d(coordinates[offset], coordinates[offset + 1], coordinates[offset + 2]),
                direction, lengths[row], widths[row], heights[row], sigmas[row]));
        }
        holder->manager = std::make_unique<RadHACApKPEECManager>(*holder->builder);
    } else {
        holder->coordinates = std::move(coordinates);
        holder->entries = std::move(entries);
        holder->manager = std::make_unique<RadHACApKBEMManager>(
            holder->coordinates.data(), holder->entries.data(), static_cast<int>(rows));
    }
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(Uint64Output(0), &mxDestroyArray);
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const auto token = next_handle++;
    hacapk_boundary_registry.emplace(token, std::move(holder));
    *mxGetUint64s(result.get()) = token;
    mexLock();
    out[0] = result.release();
}

template <bool PEEC>
void HACApKBoundaryDestroy(int nlhs, mxArray**, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 0, "HACApK destroy requires a handle");
    {
        std::lock_guard<std::mutex> guard(registry_mutex);
        const auto token = Handle(in[1]);
        HACApKBoundary(token, PEEC);
        hacapk_boundary_registry.erase(token);
    }
    mexUnlock();
}

template <bool PEEC>
void HACApKBoundaryBuild(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 7, nlhs, 1, "HACApK build requires a handle and five build options");
    auto params = PEEC ? RadHACApKPEECDefaultParams() : RadHACApKBEMDefaultParams();
    const double eps = Scalar(in[2], "aca_eps");
    const int leaf = IntegerScalar(in[3], "leaf_size");
    const double eta = Scalar(in[4], "eta");
    const int rank = IntegerScalar(in[5], "max_rank");
    params.print_level = IntegerScalar(in[6], "print_level");
    if (eps > 0) params.aca_eps = eps;
    if (leaf > 0) params.leaf_size = leaf;
    if (eta > 0) params.eta = eta;
    if (rank > 0) params.max_rank = rank;
    std::lock_guard<std::mutex> guard(registry_mutex);
    out[0] = mxCreateLogicalScalar(HACApKBoundary(Handle(in[1]), PEEC).manager->BuildHMatrix(params));
}

template <bool PEEC>
void HACApKBoundaryMatVec(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 1, "HACApK matvec requires a handle and vector");
    const auto x = RealVector(in[2], "x");
    std::lock_guard<std::mutex> guard(registry_mutex);
    auto& manager = *HACApKBoundary(Handle(in[1]), PEEC).manager;
    if (!manager.IsValid() || manager.GetNDOF() <= 0
        || x.size() != static_cast<std::size_t>(manager.GetNDOF()) || !AllFinite(x))
        BadArgument("HACApK matvec requires a built operator and one finite value per DOF");
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(
        mxCreateDoubleMatrix(x.size(), 1, mxREAL), &mxDestroyArray);
    manager.MatVecInto(x, mxGetDoubles(result.get()), x.size());
    out[0] = result.release();
}

void ChargeGramCreateMonopole(int nlhs, mxArray* plhs[], int nrhs,
                              const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_monopole', "
        "centroids, measures, self_energy)");
    std::size_t rows = 0, cols = 0;
    auto centroids = RealMatrix(prhs[1], rows, cols, "centroids");
    auto measures = RealVector(prhs[2], "measures");
    auto self_energy = RealVector(prhs[3], "self_energy");
    if (rows == 0 || rows > INT_MAX || cols != 3 || measures.size() != rows ||
        self_energy.size() != rows)
        BadArgument("centroids must be N-by-3 and measures/self_energy must have N entries");
    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = static_cast<int>(rows);
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        std::move(centroids), std::move(measures), std::move(self_energy));
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramBuild(int nlhs, mxArray* plhs[], int nrhs,
                     const mxArray* prhs[]) {
    CheckArity(nrhs, 7, nlhs, 1,
        "ok = radia_mex('hacapk.charge_gram.build', handle, aca_eps, "
        "leaf_size, eta, max_rank, print_level)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    RadHACApKParams params;
    const double aca_eps = Scalar(prhs[2], "aca_eps");
    const int leaf_size = IntegerScalar(prhs[3], "leaf_size");
    const double eta = Scalar(prhs[4], "eta");
    const int max_rank = IntegerScalar(prhs[5], "max_rank");
    params.print_level = IntegerScalar(prhs[6], "print_level");
    if (aca_eps > 0.0) params.aca_eps = aca_eps;
    if (leaf_size > 0) params.leaf_size = leaf_size;
    if (eta > 0.0) params.eta = eta;
    if (max_rank > 0) params.max_rank = max_rank;
    plhs[0] = mxCreateLogicalScalar(holder.manager->BuildHMatrix(params));
}

void ChargeGramMatVec(int nlhs, mxArray* plhs[],
                      int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
        "y = radia_mex('hacapk.charge_gram.<matvec>', handle, x)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const auto x = RealVector(prhs[2], "x");
    const int n = holder.n_dof;
    if (!holder.manager->IsValid())
        BadArgument("charge-Gram matvec requires build() first");
    if (n <= 0 || x.size() != static_cast<std::size_t>(n))
        BadArgument("x must have one entry per charge degree of freedom after build");
    const auto size = static_cast<std::size_t>(n);
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> y(
        mxCreateDoubleMatrix(size, 1, mxREAL), &mxDestroyArray);
    // All three charge-Gram applies share this symmetric kernel.
    holder.manager->MatVecSym(x, mxGetDoubles(y.get()), size);
    plhs[0] = y.release();
}

void ChargeGramEntry(int nlhs, mxArray* plhs[], int nrhs,
                     const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "value = radia_mex('hacapk.charge_gram.entry', handle, i, j)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const int n = holder.n_dof;
    const int i = PositiveInteger(prhs[2], "i");
    const int j = PositiveInteger(prhs[3], "j");
    if (i > n || j > n)
        BadArgument("charge entry indices are out of range");
    plhs[0] = mxCreateDoubleScalar(
        holder.manager->GetInteractionMatrixElement(i - 1, j - 1));
}

mxArray* HACApKInfo(const RadHACApKBase& manager, int n_dof) {
    const auto& stats = manager.GetStats();
    const char* fields[] = {
        "n_dof", "valid", "n_lowrank", "n_dense", "max_rank", "n_leaves",
        "compression", "build_time", "memory_mb", "dense_memory_mb"};
    mxArray* result = mxCreateStructMatrix(1, 1, 10, fields);
    mxSetField(result, 0, "n_dof", mxCreateDoubleScalar(n_dof));
    mxSetField(result, 0, "valid", mxCreateLogicalScalar(manager.IsValid()));
    mxSetField(result, 0, "n_lowrank", mxCreateDoubleScalar(stats.n_lowrank));
    mxSetField(result, 0, "n_dense", mxCreateDoubleScalar(stats.n_dense));
    mxSetField(result, 0, "max_rank", mxCreateDoubleScalar(stats.max_rank));
    mxSetField(result, 0, "n_leaves", mxCreateDoubleScalar(stats.n_leaves));
    mxSetField(result, 0, "compression", mxCreateDoubleScalar(stats.compression));
    mxSetField(result, 0, "build_time", mxCreateDoubleScalar(stats.build_time));
    mxSetField(result, 0, "memory_mb", mxCreateDoubleScalar(stats.memory_mb));
    mxSetField(result, 0, "dense_memory_mb",
               mxCreateDoubleScalar(stats.dense_memory_mb));
    return result;
}

void ChargeGramInfo(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "HACApK charge-Gram info requires a handle");
    const auto& holder = ChargeGram(Handle(in[1]));
    out[0] = HACApKInfo(*holder.manager, holder.n_dof);
}

template <bool PEEC>
void HACApKBoundaryInfo(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "HACApK info requires a handle");
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto& manager = *HACApKBoundary(Handle(in[1]), PEEC).manager;
    out[0] = HACApKInfo(manager, manager.GetNDOF());
}

void ChargeGramCreateSampled(const std::string& command, int nlhs,
                             mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    const bool planar = command == "hacapk.charge_gram.create_sampled_planar_log";
    CheckArity(nrhs, planar ? 5 : 4, nlhs, 1,
        planar
            ? "handle = radia_mex('hacapk.charge_gram.create_sampled_planar_log', points, weights, kernel_epsilon, reference_length)"
            : "handle = radia_mex('hacapk.charge_gram.create_sampled_laplace', points, weights, kernel_epsilon)");
    std::size_t rows = 0, cols = 0;
    auto points = RealMatrix(prhs[1], rows, cols, "points");
    auto weights = RealVector(prhs[2], "weights");
    if (rows == 0 || rows > INT_MAX || cols != 3 || weights.size() != rows)
        BadArgument("points must be N-by-3 and weights must have N entries");
    const double kernel_epsilon = Scalar(prhs[3], "kernel_epsilon");
    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = static_cast<int>(rows);
    if (planar) {
        holder->manager = std::make_shared<RadHACApKChargeGram>(
            std::move(points), std::move(weights), kernel_epsilon,
            Scalar(prhs[4], "reference_length"));
    } else {
        holder->manager = std::make_shared<RadHACApKChargeGram>(
            std::move(points), std::move(weights), kernel_epsilon);
    }
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramSetImageRotations(int nlhs, mxArray*[], int nrhs,
                                 const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
        "radia_mex('hacapk.charge_gram.set_image_rotations', handle, angles_rad)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    holder.manager->SetImageRotations(
        RealVector(prhs[2], "image_rot_angle"));
}

mxArray* PairStructOutput(const std::vector<std::pair<std::string, double>>& values) {
    std::vector<const char*> fields;
    fields.reserve(values.size());
    for (const auto& item : values) fields.push_back(item.first.c_str());
    mxArray* result = mxCreateStructMatrix(1, 1, fields.size(), fields.data());
    for (const auto& item : values)
        mxSetField(result, 0, item.first.c_str(), mxCreateDoubleScalar(item.second));
    return result;
}

void ChargeGramStats(int nlhs, mxArray* plhs[], int nrhs,
                     const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "stats = radia_mex('hacapk.charge_gram.stats', handle)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const auto& stats = holder.manager->GetStats();
    std::vector<std::pair<std::string, double>> values = {
        {"n_dof", static_cast<double>(stats.n_dof)},
        {"n_leaves", static_cast<double>(stats.n_leaves)},
        {"n_lowrank", static_cast<double>(stats.n_lowrank)},
        {"n_dense", static_cast<double>(stats.n_dense)},
        {"max_rank", static_cast<double>(stats.max_rank)},
        {"compression", stats.compression}, {"build_time", stats.build_time},
        {"memory_mb", stats.memory_mb}, {"dense_memory_mb", stats.dense_memory_mb}};
    const auto cache = holder.manager->HexCacheStats();
    values.insert(values.end(), cache.begin(), cache.end());
    plhs[0] = PairStructOutput(values);
}

void ChargeGramConfigureChargeMap(int nlhs, mxArray* plhs[], int nrhs,
                                  const mxArray* prhs[]) {
    CheckArity(nrhs, 6, nlhs, 0,
               "radia_mex('hacapk.charge_gram.configure_charge_map', handle, B_indptr, B_indices, B_data, n_face)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    holder.manager->ConfigureChargeMap(
        IntegerVector(prhs[2], "B_indptr"), IntegerVector(prhs[3], "B_indices"),
        RealVector(prhs[4], "B_data"), NonnegativeInteger(prhs[5], "n_face"));
}

void ChargeGramConfigureVectorChargeMap(int nlhs, mxArray* plhs[], int nrhs,
                                        const mxArray* prhs[]) {
    CheckArity(nrhs, 7, nlhs, 0,
               "radia_mex('hacapk.charge_gram.configure_vector_charge_map', handle, B_indptr, B_indices, B_data, n_face, n_components)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    holder.manager->ConfigureVectorChargeMap(
        IntegerVector(prhs[2], "B_indptr"), IntegerVector(prhs[3], "B_indices"),
        RealVector(prhs[4], "B_data"), NonnegativeInteger(prhs[5], "n_face"),
        PositiveInteger(prhs[6], "n_components"));
}

void ChargeGramConfigureMass(const std::string& command, int nlhs,
                             mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 6, nlhs, 0,
               "radia_mex('hacapk.charge_gram.configure_<mass>', handle, rows, cols, values, n_face)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    auto rows = IntegerVector(prhs[2], "mI");
    auto cols = IntegerVector(prhs[3], "mJ");
    auto values = RealVector(prhs[4], "mV");
    if (rows.size() != cols.size() || rows.size() != values.size())
        BadArgument("COO rows, cols, and values must have the same length");
    const int n_face = NonnegativeInteger(prhs[5], "n_face");
    if (command == "hacapk.charge_gram.configure_mass_matrix")
        holder.manager->ConfigureMassMatrix(std::move(rows), std::move(cols),
                                            std::move(values), n_face);
    else
        holder.manager->ConfigureGeometryMassMatrix(std::move(rows), std::move(cols),
                                                    std::move(values), n_face);
}

void ChargeGramConfigureMassNGSolve(const std::string& command, int nlhs,
                                    mxArray* plhs[], int nrhs,
                                    const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
               "radia_mex('hacapk.charge_gram.configure_<mass>_ngsolve', charge_handle, matrix_handle)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const auto& matrix = Matrix(Handle(prhs[2]));
    auto mass = ExtractNGSolveScalarSparse(matrix.matrix, command.c_str());
    if (command == "hacapk.charge_gram.configure_mass_matrix_ngsolve")
        holder.manager->ConfigureMassMatrix(
            std::move(mass.rows), std::move(mass.cols),
            std::move(mass.values), mass.size);
    else
        holder.manager->ConfigureGeometryMassMatrix(
            std::move(mass.rows), std::move(mass.cols),
            std::move(mass.values), mass.size);
}

void ChargeGramRestoreGeometryMassMatrix(int nlhs, mxArray* plhs[], int nrhs,
                                         const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "changed = radia_mex('hacapk.charge_gram.restore_geometry_mass_matrix', handle)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    plhs[0] = mxCreateLogicalScalar(holder.manager->RestoreGeometryMassMatrix());
}

void ChargeGramSetConfiguredConstraints(int nlhs, mxArray*[], int nrhs,
                                        const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 0,
        "radia_mex('hacapk.charge_gram.set_configured_constraints', "
        "handle, dofs, preserve_existing)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    holder.manager->SetConfiguredConstraints(
        IntegerVector(prhs[2], "dofs"),
        Boolean(prhs[3], "preserve_existing"));
}

void ChargeGramOperatorInfo(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('hacapk.charge_gram.operator_info', handle)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const char* fields[] = {"operator_configured", "charge_map_configured",
                            "mass_matrix_configured", "geometry_mass_configured",
                            "n_face", "constraint_count"};
    plhs[0] = mxCreateStructMatrix(1, 1, 6, fields);
    mxSetField(plhs[0], 0, "operator_configured",
               mxCreateLogicalScalar(holder.manager->HasConfiguredChargeMap() &&
                                     holder.manager->HasConfiguredMassMatrix() &&
                                     holder.manager->HasConfiguredGeometryMassMatrix()));
    mxSetField(plhs[0], 0, "charge_map_configured",
               mxCreateLogicalScalar(holder.manager->HasConfiguredChargeMap()));
    mxSetField(plhs[0], 0, "mass_matrix_configured",
               mxCreateLogicalScalar(holder.manager->HasConfiguredMassMatrix()));
    mxSetField(plhs[0], 0, "geometry_mass_configured",
               mxCreateLogicalScalar(holder.manager->HasConfiguredGeometryMassMatrix()));
    mxSetField(plhs[0], 0, "n_face",
               mxCreateDoubleScalar(holder.manager->ConfiguredNFace()));
    mxSetField(plhs[0], 0, "constraint_count",
               mxCreateDoubleScalar(holder.manager->ConfiguredConstraintCount()));
}

void ChargeGramConfiguredActiveHMatrixStats(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if ((nrhs < 2 || nrhs > 3) || nlhs != 1)
        BadArgument(
            "usage: stats = radia_mex('hacapk.charge_gram."
            "configured_active_hmatrix_stats', handle [, component])");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const int component = nrhs == 3
        ? PositiveInteger(prhs[2], "component") - 1
        : 0;
    const auto values = holder.manager->ConfiguredActiveHMatrixStats(component);
    plhs[0] = PairStructOutput({
        {"active_charges", static_cast<double>(values[0])},
        {"total_charges", static_cast<double>(values[1])},
        {"active_upper_leaves", static_cast<double>(values[2])},
        {"total_upper_leaves", static_cast<double>(values[3])},
    });
}

void ChargeGramDemagMatrix(int nlhs, mxArray* plhs[], int nrhs,
                           const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
        "matrix = radia_mex('hacapk.charge_gram.demag_matrix', handle)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    auto matrix = std::make_shared<radia::ngsolve_bridge::HDivDemagMatrix>(
        holder.manager);
    plhs[0] = Uint64Output(RegisterMatrix(MakeNGSolveMatrixHandle(
        std::move(matrix), nullptr, "hdiv_demag_matrix")));
}

void ChargeGramConfiguredApply(const std::string& command, int nlhs,
                               mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if (command == "hacapk.charge_gram.demag_apply") {
        if ((nrhs != 3 && nrhs != 4) || nlhs != 1)
            BadArgument("usage: y = radia_mex('hacapk.charge_gram.demag_apply', handle, x, symmetric)");
    } else {
        CheckArity(nrhs, 3, nlhs, 1,
                   "y = radia_mex('hacapk.charge_gram.<configured_apply>', handle, x)");
    }
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const int n = holder.manager->ConfiguredNFace();
    auto x = RealVector(prhs[2], "x");
    if (n < 0 || x.size() != static_cast<std::size_t>(n))
        BadArgument("x must have one entry per configured face degree of freedom");
    std::vector<double> y(static_cast<std::size_t>(n), 0.0);
    if (command == "hacapk.charge_gram.demag_apply") {
        const bool symmetric = nrhs == 4 ? Boolean(prhs[3], "symmetric") : true;
        holder.manager->ApplyConfiguredDemag(x.data(), y.data(), symmetric);
    } else if (command == "hacapk.charge_gram.geometry_mass_apply") {
        holder.manager->ApplyConfiguredGeometryMass(x.data(), y.data());
    } else {
        y = holder.manager->ApplyConfiguredMassRiesz(x);
    }
    plhs[0] = RealColumn(y);
}

void ChargeGramLinearMaterialApply(const std::string& command, int nlhs,
                                   mxArray* plhs[], int nrhs,
                                   const mxArray* prhs[]) {
    CheckArity(nrhs, 5, nlhs, 1,
        "y = radia_mex('hacapk.charge_gram."
        "apply_configured_linear_material_operator[_many]', handle, "
        "inv_chi, x, respect_constraints)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const double inv_chi = Scalar(prhs[2], "inv_chi");
    const bool respect_constraints = Boolean(prhs[4], "respect_constraints");
    if (command ==
        "hacapk.charge_gram.apply_configured_linear_material_operator") {
        auto x = RealVector(prhs[3], "x");
        auto y = holder.manager->ApplyConfiguredLinearMaterialOperator(
            inv_chi, x, respect_constraints);
        plhs[0] = RealColumn(y);
        return;
    }
    std::size_t nrhs_value = 0, n_face = 0;
    auto x = RealMatrix(prhs[3], nrhs_value, n_face, "x");
    if (nrhs_value == 0 ||
        n_face != static_cast<std::size_t>(holder.manager->ConfiguredNFace()))
        BadArgument("x must have shape n_rhs-by-configured_n_face");
    if (nrhs_value >
        static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the right-hand-side count exceeds the native integer range");
    auto y = holder.manager->ApplyConfiguredLinearMaterialOperatorMany(
        inv_chi, x, static_cast<int>(nrhs_value), respect_constraints);
    plhs[0] = RealMatrixOutput(y, nrhs_value, n_face);
}

void ChargeGramConfiguredLinearMaterialElementBlocks(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 5, nlhs, 1,
        "values = radia_mex('hacapk.charge_gram."
        "configured_linear_material_element_blocks', handle, inv_chi, "
        "candidate_dofs, block_offsets)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const double inv_chi = Scalar(prhs[2], "inv_chi");
    auto candidate_dofs = IntegerVector(prhs[3], "candidate_dofs");
    auto block_offsets = IntegerVector(prhs[4], "block_offsets");
    plhs[0] = RealColumn(
        holder.manager->ConfiguredLinearMaterialElementBlocks(
            inv_chi, candidate_dofs, block_offsets));
}

void ChargeGramConfiguredLinearMaterialCandidateClusters(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 5, nlhs, 1,
        "result = radia_mex('hacapk.charge_gram."
        "configured_linear_material_candidate_clusters', handle, "
        "candidate_dofs, block_offsets, requested_clusters)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    auto candidate_dofs = IntegerVector(prhs[2], "candidate_dofs");
    auto block_offsets = IntegerVector(prhs[3], "block_offsets");
    const int requested_clusters =
        PositiveInteger(prhs[4], "requested_clusters");
    int n_cluster = 0;
    auto labels = holder.manager->ConfiguredLinearMaterialCandidateClusters(
        candidate_dofs, block_offsets, requested_clusters, n_cluster);
    const char* fields[] = {"labels", "n_cluster"};
    plhs[0] = mxCreateStructMatrix(1, 1, 2, fields);
    mxSetField(plhs[0], 0, "labels", Int32Column(labels));
    mxSetField(plhs[0], 0, "n_cluster", mxCreateDoubleScalar(n_cluster));
}

void ChargeGramReduceConfiguredCandidateSchur(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 12, nlhs, 1,
        "result = radia_mex('hacapk.charge_gram."
        "reduce_configured_candidate_schur', handle, inv_chi, "
        "candidate_dofs, rhs, state, response_matrix, adjoints, tol, "
        "maxit, solve_batch_size, mass_riesz)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const double inv_chi = Scalar(prhs[2], "inv_chi");
    auto candidate_dofs = IntegerVector(prhs[3], "candidate_dofs");
    auto rhs = RealVector(prhs[4], "rhs");
    auto state = RealVector(prhs[5], "state");
    std::size_t n_response = 0, response_cols = 0;
    auto response = RealMatrix(
        prhs[6], n_response, response_cols, "response_matrix");
    std::size_t adjoint_rows = 0, adjoint_cols = 0;
    auto adjoints = RealMatrix(
        prhs[7], adjoint_rows, adjoint_cols, "adjoints");
    const int n_face = holder.manager->ConfiguredNFace();
    if (n_response == 0 || response_cols != static_cast<std::size_t>(n_face) ||
        adjoint_rows != n_response || adjoint_cols != response_cols)
        BadArgument(
            "response_matrix and adjoints must share shape n_response-by-configured_n_face");
    if (n_response >
        static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the response count exceeds the native integer range");
    const double tol = Scalar(prhs[8], "tol");
    const int maxit = PositiveInteger(prhs[9], "maxit");
    const int solve_batch_size = PositiveInteger(prhs[10], "solve_batch_size");
    const bool mass_riesz = Boolean(prhs[11], "mass_riesz");
    auto reduced = holder.manager->ReduceConfiguredCandidateSchur(
        inv_chi, candidate_dofs, rhs, state, response, adjoints,
        static_cast<int>(n_response), tol, maxit, solve_batch_size,
        mass_riesz);
    const char* fields[] = {"schur", "rhs", "response", "iters",
                            "operator_s", "solve_s", "contraction_s"};
    plhs[0] = mxCreateStructMatrix(1, 1, 7, fields);
    mxSetField(plhs[0], 0, "schur",
        RealMatrixOutput(reduced.schur, reduced.n_candidate,
                         reduced.n_candidate));
    mxSetField(plhs[0], 0, "rhs", RealColumn(reduced.rhs));
    mxSetField(plhs[0], 0, "response",
        RealMatrixOutput(reduced.response, reduced.n_response,
                         reduced.n_candidate));
    const std::vector<double> iterations(
        reduced.iterations.begin(), reduced.iterations.end());
    mxSetField(plhs[0], 0, "iters", RealColumn(iterations));
    mxSetField(plhs[0], 0, "operator_s",
               mxCreateDoubleScalar(reduced.operator_s));
    mxSetField(plhs[0], 0, "solve_s",
               mxCreateDoubleScalar(reduced.solve_s));
    mxSetField(plhs[0], 0, "contraction_s",
               mxCreateDoubleScalar(reduced.contraction_s));
}

void ChargeGramReduceConfiguredCandidateDirectionalSchur(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 14, nlhs, 1,
        "result = radia_mex('hacapk.charge_gram."
        "reduce_configured_candidate_directional_schur', handle, inv_chi, "
        "candidate_dofs, block_offsets, directions, rhs, state, "
        "response_matrix, adjoints, tol, maxit, solve_batch_size, mass_riesz)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const double inv_chi = Scalar(prhs[2], "inv_chi");
    auto candidate_dofs = IntegerVector(prhs[3], "candidate_dofs");
    auto block_offsets = IntegerVector(prhs[4], "block_offsets");
    auto directions = RealVector(prhs[5], "directions");
    auto rhs = RealVector(prhs[6], "rhs");
    auto state = RealVector(prhs[7], "state");
    std::size_t n_response = 0, response_cols = 0;
    auto response = RealMatrix(
        prhs[8], n_response, response_cols, "response_matrix");
    std::size_t adjoint_rows = 0, adjoint_cols = 0;
    auto adjoints = RealMatrix(
        prhs[9], adjoint_rows, adjoint_cols, "adjoints");
    const int n_face = holder.manager->ConfiguredNFace();
    if (n_response == 0 || response_cols != static_cast<std::size_t>(n_face) ||
        adjoint_rows != n_response || adjoint_cols != response_cols)
        BadArgument(
            "response_matrix and adjoints must share shape n_response-by-configured_n_face");
    if (n_response >
        static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the response count exceeds the native integer range");
    const double tol = Scalar(prhs[10], "tol");
    const int maxit = PositiveInteger(prhs[11], "maxit");
    const int solve_batch_size = PositiveInteger(prhs[12], "solve_batch_size");
    const bool mass_riesz = Boolean(prhs[13], "mass_riesz");
    auto reduced = holder.manager->ReduceConfiguredCandidateDirectionalSchur(
        inv_chi, candidate_dofs, block_offsets, directions, rhs, state,
        response, adjoints, static_cast<int>(n_response), tol, maxit,
        solve_batch_size, mass_riesz);
    const char* fields[] = {
        "schur", "rhs", "response", "iters", "coupling_mode_iters",
        "coupling_rank", "coupling_relative_truncation_error", "operator_s",
        "solve_s", "contraction_s"};
    plhs[0] = mxCreateStructMatrix(1, 1, 10, fields);
    mxSetField(plhs[0], 0, "schur",
        RealMatrixOutput(reduced.schur, reduced.n_candidate,
                         reduced.n_candidate));
    mxSetField(plhs[0], 0, "rhs", RealColumn(reduced.rhs));
    mxSetField(plhs[0], 0, "response",
        RealMatrixOutput(reduced.response, reduced.n_response,
                         reduced.n_candidate));
    const std::vector<double> iterations(
        reduced.iterations.begin(), reduced.iterations.end());
    const std::vector<double> coupling_iterations(
        reduced.coupling_mode_iterations.begin(),
        reduced.coupling_mode_iterations.end());
    mxSetField(plhs[0], 0, "iters", RealColumn(iterations));
    mxSetField(plhs[0], 0, "coupling_mode_iters",
               RealColumn(coupling_iterations));
    mxSetField(plhs[0], 0, "coupling_rank",
               mxCreateDoubleScalar(reduced.coupling_rank));
    mxSetField(plhs[0], 0, "coupling_relative_truncation_error",
               mxCreateDoubleScalar(
                   reduced.coupling_relative_truncation_error));
    mxSetField(plhs[0], 0, "operator_s",
               mxCreateDoubleScalar(reduced.operator_s));
    mxSetField(plhs[0], 0, "solve_s",
               mxCreateDoubleScalar(reduced.solve_s));
    mxSetField(plhs[0], 0, "contraction_s",
               mxCreateDoubleScalar(reduced.contraction_s));
}

void ChargeGramSolveConfigured(const std::string& command, int nlhs,
                               mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if (nlhs != 1 || nrhs < 4 || nrhs > 8)
        BadArgument("usage: result = radia_mex('hacapk.charge_gram.solve_configured_linear_material[_auto_prec]', handle, inv_chi, rhs, tol, maxit, symmetric, x0)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const double inv_chi = Scalar(prhs[2], "inv_chi");
    auto rhs = RealVector(prhs[3], "rhs");
    const double tol = nrhs >= 5 ? Scalar(prhs[4], "tol") : 1.0e-8;
    const int maxit = nrhs >= 6 ? PositiveInteger(prhs[5], "maxit") : 5000;
    const bool symmetric = nrhs >= 7 ? Boolean(prhs[6], "symmetric") : true;
    std::vector<double> x0;
    const std::vector<double>* x0_ptr = nullptr;
    if (nrhs >= 8 && mxGetNumberOfElements(prhs[7]) != 0) {
        x0 = RealVector(prhs[7], "x0");
        x0_ptr = &x0;
    }
    int iters = 0;
    double prec_min = 0.0, prec_max = 0.0;
    std::vector<double> result;
    if (command == "hacapk.charge_gram.solve_configured_linear_material")
        result = holder.manager->SolveConfiguredLinearMaterial(
            inv_chi, rhs, tol, maxit, iters, true, symmetric, x0_ptr);
    else
        result = holder.manager->SolveConfiguredLinearMaterialAutoPrec(
            inv_chi, rhs, tol, maxit, iters, prec_min, prec_max, x0_ptr);
    const char* fields[] = {"m", "iters", "prec_min", "prec_max", "timings"};
    plhs[0] = mxCreateStructMatrix(1, 1, 5, fields);
    mxSetField(plhs[0], 0, "m", RealColumn(result));
    mxSetField(plhs[0], 0, "iters", mxCreateDoubleScalar(iters));
    mxSetField(plhs[0], 0, "prec_min", mxCreateDoubleScalar(prec_min));
    mxSetField(plhs[0], 0, "prec_max", mxCreateDoubleScalar(prec_max));
    mxSetField(plhs[0], 0, "timings", PairStructOutput(holder.manager->LastSolveTimings()));
}

void ChargeGramSolveConfiguredMany(int nlhs, mxArray* plhs[], int nrhs,
                                   const mxArray* prhs[]) {
    CheckArity(nrhs, 11, nlhs, 1,
        "result = radia_mex('hacapk.charge_gram."
        "solve_configured_linear_material_auto_prec_many', handle, "
        "inv_chi, rhs, tol, maxit, cluster_coarse_size, "
        "cluster_deflation_size, recycle_size, mass_riesz, x0)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const double inv_chi = Scalar(prhs[2], "inv_chi");
    std::size_t nrhs_value = 0, n_face = 0;
    auto rhs = RealMatrix(prhs[3], nrhs_value, n_face, "rhs");
    if (nrhs_value == 0 ||
        n_face != static_cast<std::size_t>(holder.manager->ConfiguredNFace()))
        BadArgument("rhs must have shape n_rhs-by-configured_n_face");
    if (nrhs_value >
        static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the right-hand-side count exceeds the native integer range");
    const double tol = Scalar(prhs[4], "tol");
    const int maxit = PositiveInteger(prhs[5], "maxit");
    const int cluster_coarse_size =
        NonnegativeInteger(prhs[6], "cluster_coarse_size");
    const int cluster_deflation_size =
        NonnegativeInteger(prhs[7], "cluster_deflation_size");
    const int recycle_size = NonnegativeInteger(prhs[8], "recycle_size");
    const bool mass_riesz = Boolean(prhs[9], "mass_riesz");
    std::vector<double> x0;
    const std::vector<double>* x0_ptr = nullptr;
    if (mxGetNumberOfElements(prhs[10]) != 0) {
        std::size_t x0_rows = 0, x0_cols = 0;
        x0 = RealMatrix(prhs[10], x0_rows, x0_cols, "x0");
        if (x0_rows != nrhs_value || x0_cols != n_face)
            BadArgument("x0 must have the same shape as rhs");
        x0_ptr = &x0;
    }
    std::vector<int> iterations;
    double prec_min = 0.0, prec_max = 0.0;
    double coarse_setup_s = 0.0, projection_s = 0.0;
    int coarse_dim = 0, recycle_dim = 0;
    auto result = holder.manager->SolveConfiguredLinearMaterialAutoPrecMany(
        inv_chi, rhs, static_cast<int>(nrhs_value), tol, maxit,
        cluster_coarse_size, cluster_deflation_size, recycle_size,
        iterations, prec_min, prec_max, coarse_dim, recycle_dim,
        coarse_setup_s, projection_s, mass_riesz, x0_ptr);
    const char* fields[] = {
        "m", "iters", "prec_min", "prec_max", "coarse_dim",
        "recycle_dim", "coarse_setup_s", "projection_s",
        "last_rhs_timings"};
    plhs[0] = mxCreateStructMatrix(1, 1, 9, fields);
    mxSetField(plhs[0], 0, "m",
               RealMatrixOutput(result, nrhs_value, n_face));
    const std::vector<double> iteration_values(
        iterations.begin(), iterations.end());
    mxSetField(plhs[0], 0, "iters", RealColumn(iteration_values));
    mxSetField(plhs[0], 0, "prec_min", mxCreateDoubleScalar(prec_min));
    mxSetField(plhs[0], 0, "prec_max", mxCreateDoubleScalar(prec_max));
    mxSetField(plhs[0], 0, "coarse_dim", mxCreateDoubleScalar(coarse_dim));
    mxSetField(plhs[0], 0, "recycle_dim", mxCreateDoubleScalar(recycle_dim));
    mxSetField(plhs[0], 0, "coarse_setup_s",
               mxCreateDoubleScalar(coarse_setup_s));
    mxSetField(plhs[0], 0, "projection_s",
               mxCreateDoubleScalar(projection_s));
    mxSetField(plhs[0], 0, "last_rhs_timings",
               PairStructOutput(holder.manager->LastSolveTimings()));
}

void ChargeGramHexStateCheck(int nlhs, mxArray* plhs[], int nrhs,
                             const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "check = radia_mex('hacapk.charge_gram.hex_state_check', handle)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const char* fields[] = {"ctor", "now"};
    plhs[0] = mxCreateStructMatrix(1, 1, 2, fields);
    mxSetField(plhs[0], 0, "ctor", mxCreateDoubleScalar(holder.manager->HexStateCtorChecksum()));
    mxSetField(plhs[0], 0, "now", mxCreateDoubleScalar(holder.manager->HexStateChecksum()));
}

void ChargeGramHexStoredNodes(int nlhs, mxArray* plhs[], int nrhs,
                              const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "nodes = radia_mex('hacapk.charge_gram.hex_stored_nodes', handle)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const char* fields[] = {"cell_nodes", "face_nodes"};
    plhs[0] = mxCreateStructMatrix(1, 1, 2, fields);
    mxSetField(plhs[0], 0, "cell_nodes", RealColumn(holder.manager->HexStoredCellNodes()));
    mxSetField(plhs[0], 0, "face_nodes", RealColumn(holder.manager->HexStoredFaceNodes()));
}

void ChargeGramHexStateBreakdown(int nlhs, mxArray* plhs[], int nrhs,
                                 const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "breakdown = radia_mex('hacapk.charge_gram.hex_state_breakdown', handle)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    plhs[0] = PairStructOutput(holder.manager->HexStateBreakdown());
}

void ReadQuadrature(const mxArray* point_value, const mxArray* weight_value,
                    std::size_t dimension, bool required,
                    const char* point_name, const char* weight_name,
                    std::vector<double>& points,
                    std::vector<double>& weights) {
    std::size_t rows = 0, cols = 0;
    points = RealMatrix(point_value, rows, cols, point_name);
    weights = RealVector(weight_value, weight_name);
    if (points.empty() && weights.empty()) {
        if (required)
            BadArgument(std::string(point_name) + " and " + weight_name + " may not be empty");
        return;
    }
    if (rows == 0 || cols != dimension || weights.size() != rows)
        BadArgument(std::string(point_name) + " must have one row per " + weight_name + " entry");
    for (double point : points)
        if (!std::isfinite(point))
            BadArgument(std::string(point_name) + " must contain finite values");
    for (double weight : weights)
        if (!std::isfinite(weight) || weight <= 0.0)
            BadArgument(std::string(weight_name) + " must contain positive finite values");
}

void ReadRule1D(const mxArray* point_value, const mxArray* weight_value,
                const char* point_name, const char* weight_name,
                std::vector<double>& points, std::vector<double>& weights) {
    points = RealVector(point_value, point_name);
    weights = RealVector(weight_value, weight_name);
    if (points.empty() || points.size() != weights.size())
        BadArgument(std::string(point_name) + " and " + weight_name +
                    " must be nonempty vectors of equal length");
    for (double point : points)
        if (!std::isfinite(point) || point < 0.0 || point > 1.0)
            BadArgument(std::string(point_name) + " points must be finite and lie in [0,1]");
    for (double weight : weights)
        if (!std::isfinite(weight) || weight <= 0.0)
            BadArgument(std::string(weight_name) + " weights must be positive and finite");
}

void ValidateChargeDescriptors(const std::vector<int>& charge_host,
                               const std::vector<int>& charge_kind,
                               const std::vector<int>& charge_expo,
                               std::size_t exponent_rows,
                               std::size_t exponent_cols,
                               int n_cell, int n_face) {
    const std::size_t n_charge = charge_host.size();
    if (n_charge == 0 || charge_kind.size() != n_charge ||
        exponent_rows != n_charge || exponent_cols != 3)
        BadArgument("charge_host/kind must have n_charge entries and charge_expo must be n_charge-by-3");
    if (n_charge > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("n_charge exceeds the native integer range");
    for (std::size_t charge = 0; charge < n_charge; ++charge) {
        const int kind = charge_kind[charge];
        const int host = charge_host[charge];
        if (kind != 0 && kind != 1)
            BadArgument("charge_kind entries must be 0 (cell) or 1 (face)");
        const int host_count = kind == 0 ? n_cell : n_face;
        if (host < 0 || host >= host_count)
            BadArgument("charge_host contains an index outside its cell/face host range");
        const int ex = charge_expo[3 * charge];
        const int ey = charge_expo[3 * charge + 1];
        const int ez = charge_expo[3 * charge + 2];
        const long long total_degree = static_cast<long long>(ex) + ey + ez;
        if (ex < 0 || ey < 0 || ez < 0 || total_degree > 18)
            BadArgument("charge_expo degrees must be nonnegative with total degree at most 18");
        if (kind == 1 && ez != 0)
            BadArgument("face charge_expo must have a zero third exponent");
    }
}

void ChargeGramCreateAnalyticPolytope(int nlhs, mxArray* plhs[], int nrhs,
                                      const mxArray* prhs[]) {
    CheckArity(nrhs, 14, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_analytic_polytope', "
        "cell_tris, cell_troff, cell_cent, cell_meas, face_tris, "
        "face_troff, face_cent, face_meas, n_el, near_factor, "
        "image_masks, image_signs, far_quad)");
    const int n_el = PositiveInteger(prhs[9], "n_el");
    std::size_t cell_tri_rows = 0, cell_tri_cols = 0;
    auto cell_tris = RealMatrix(prhs[1], cell_tri_rows, cell_tri_cols, "cell_tris");
    if (cell_tri_rows == 0 || cell_tri_cols != 3 || cell_tri_rows % 3 != 0)
        BadArgument("cell_tris must have shape (3*n_triangle)-by-3");
    auto cell_troff = IntegerVector(prhs[2], "cell_troff");
    std::size_t cell_cent_rows = 0, cell_cent_cols = 0;
    auto cell_cent = RealMatrix(prhs[3], cell_cent_rows, cell_cent_cols, "cell_cent");
    auto cell_meas = RealVector(prhs[4], "cell_meas");
    if (cell_cent_rows != static_cast<std::size_t>(n_el) || cell_cent_cols != 3 ||
        cell_meas.size() != static_cast<std::size_t>(n_el))
        BadArgument("cell_cent must be n_el-by-3 with n_el cell_meas entries");

    std::size_t face_tri_rows = 0, face_tri_cols = 0;
    auto face_tris = RealMatrix(prhs[5], face_tri_rows, face_tri_cols, "face_tris");
    if (face_tri_rows != 0 && (face_tri_cols != 3 || face_tri_rows % 3 != 0))
        BadArgument("face_tris must have shape (3*n_triangle)-by-3");
    auto face_troff = IntegerVector(prhs[6], "face_troff");
    if (face_troff.empty())
        BadArgument("face_troff must contain at least the initial zero");
    const std::size_t n_face = face_troff.size() - 1;
    std::size_t face_cent_rows = 0, face_cent_cols = 0;
    auto face_cent = RealMatrix(prhs[7], face_cent_rows, face_cent_cols, "face_cent");
    auto face_meas = RealVector(prhs[8], "face_meas");
    if (face_cent_rows != n_face || (n_face != 0 && face_cent_cols != 3) ||
        face_meas.size() != n_face)
        BadArgument("face_cent must be n_face-by-3 with n_face face_meas entries");

    auto validate_offsets = [](const std::vector<int>& offsets,
                               std::size_t entities, std::size_t triangles,
                               const char* name) {
        if (offsets.size() != entities + 1 || offsets.front() != 0 ||
            offsets.back() != static_cast<int>(triangles))
            BadArgument(std::string(name) +
                        " must be a zero-based CSR offset vector ending at n_triangle");
        for (std::size_t i = 1; i < offsets.size(); ++i)
            if (offsets[i] < offsets[i - 1])
                BadArgument(std::string(name) + " must be nondecreasing");
    };
    validate_offsets(cell_troff, static_cast<std::size_t>(n_el),
                     cell_tri_rows / 3, "cell_troff");
    validate_offsets(face_troff, n_face, face_tri_rows / 3, "face_troff");

    auto image_masks = IntegerVector(prhs[11], "image_masks");
    auto image_signs = RealVector(prhs[12], "image_signs");
    if (image_masks.size() != image_signs.size())
        BadArgument("image_masks and image_signs must have equal lengths");
    const int far_quad = IntegerScalar(prhs[13], "far_quad");
    if (far_quad < 0)
        BadArgument("far_quad must be nonnegative");
    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = n_el + static_cast<int>(n_face);
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        std::move(cell_tris), std::move(cell_troff), std::move(cell_cent),
        std::move(cell_meas), std::move(face_tris), std::move(face_troff),
        std::move(face_cent), std::move(face_meas), n_el,
        Scalar(prhs[10], "near_factor"), std::move(image_masks),
        std::move(image_signs), far_quad);
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramCreateAnalyticTet(int nlhs, mxArray* plhs[], int nrhs,
                                 const mxArray* prhs[]) {
    CheckArity(nrhs, 8, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_analytic_tet', "
        "cell_verts, face_verts, n_el, near_factor, image_masks, "
        "image_signs, far_quad)");
    const int n_el = PositiveInteger(prhs[3], "n_el");
    std::size_t cell_rows = 0, cell_cols = 0;
    auto cell_verts = RealMatrix(prhs[1], cell_rows, cell_cols, "cell_verts");
    if (cell_rows != 4u * static_cast<std::size_t>(n_el) || cell_cols != 3)
        BadArgument("cell_verts must have shape (4*n_el)-by-3");
    std::size_t face_rows = 0, face_cols = 0;
    auto face_verts = RealMatrix(prhs[2], face_rows, face_cols, "face_verts");
    if (face_rows != 0 && (face_cols != 3 || face_rows % 3 != 0))
        BadArgument("face_verts must have shape (3*n_face)-by-3");
    auto image_masks = IntegerVector(prhs[5], "image_masks");
    auto image_signs = RealVector(prhs[6], "image_signs");
    if (image_masks.size() != image_signs.size())
        BadArgument("image_masks and image_signs must have equal lengths");
    const int far_quad = IntegerScalar(prhs[7], "far_quad");
    if (far_quad < 0)
        BadArgument("far_quad must be nonnegative");
    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = n_el + static_cast<int>(face_rows / 3);
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        std::move(cell_verts), std::move(face_verts), n_el,
        Scalar(prhs[4], "near_factor"), std::move(image_masks),
        std::move(image_signs), far_quad);
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramCreateCurvedHighOrderTet(int nlhs, mxArray* plhs[], int nrhs,
                                        const mxArray* prhs[]) {
    CheckArity(nrhs, 24, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_curved_high_order_tet', "
        "cell_nodes, face_nodes, cell_vertices, face_vertices, n_el, curve_order, "
        "charge_host, charge_kind, charge_expo, ref_tet_pts, ref_tet_w, "
        "ref_tri_pts, ref_tri_w, curve_gl, curve_gw, ref_tet_pts_lo, "
        "ref_tet_w_lo, ref_tri_pts_lo, ref_tri_w_lo, ho_far_factor, "
        "image_masks, image_signs, reference_density)");
    const int n_el = PositiveInteger(prhs[5], "n_el");
    const int curve_order = PositiveInteger(prhs[6], "curve_order");
    if (curve_order != 2)
        BadArgument("curve_order must be 2 for the P2 curved tetrahedron contract");
    std::size_t cell_node_rows = 0, cell_node_cols = 0;
    auto cell_nodes = RealMatrix(prhs[1], cell_node_rows, cell_node_cols, "cell_nodes");
    if (cell_node_rows != 10u * static_cast<std::size_t>(n_el) || cell_node_cols != 3)
        BadArgument("cell_nodes must have shape (10*n_el)-by-3");
    std::size_t face_node_rows = 0, face_node_cols = 0;
    auto face_nodes = RealMatrix(prhs[2], face_node_rows, face_node_cols, "face_nodes");
    if (face_node_rows != 0 && (face_node_cols != 3 || face_node_rows % 6 != 0))
        BadArgument("face_nodes must have shape (6*n_face)-by-3");
    const int n_face = static_cast<int>(face_node_rows / 6);

    std::size_t cell_vertex_rows = 0, cell_vertex_cols = 0;
    auto cell_vertices = IntegerMatrix(
        prhs[3], cell_vertex_rows, cell_vertex_cols, "cell_vertices");
    if (cell_vertex_rows != static_cast<std::size_t>(n_el) || cell_vertex_cols != 4)
        BadArgument("cell_vertices must have shape n_el-by-4");
    std::size_t face_vertex_rows = 0, face_vertex_cols = 0;
    auto face_vertices = IntegerMatrix(
        prhs[4], face_vertex_rows, face_vertex_cols, "face_vertices");
    if (face_vertex_rows != static_cast<std::size_t>(n_face) ||
        (n_face != 0 && face_vertex_cols != 3))
        BadArgument("face_vertices must have shape n_face-by-3");
    for (int vertex : cell_vertices)
        if (vertex < 0)
            BadArgument("cell_vertices must use nonnegative zero-based vertex IDs");
    for (int vertex : face_vertices)
        if (vertex < 0)
            BadArgument("face_vertices must use nonnegative zero-based vertex IDs");

    auto charge_host = IntegerVector(prhs[7], "charge_host");
    auto charge_kind = IntegerVector(prhs[8], "charge_kind");
    std::size_t exponent_rows = 0, exponent_cols = 0;
    auto charge_expo = IntegerMatrix(
        prhs[9], exponent_rows, exponent_cols, "charge_expo");
    ValidateChargeDescriptors(charge_host, charge_kind, charge_expo,
                              exponent_rows, exponent_cols, n_el, n_face);

    std::vector<double> ref_tet_pts, ref_tet_w, ref_tri_pts, ref_tri_w;
    std::vector<double> ref_tet_pts_lo, ref_tet_w_lo, ref_tri_pts_lo, ref_tri_w_lo;
    ReadQuadrature(prhs[10], prhs[11], 3, true, "ref_tet_pts", "ref_tet_w",
                   ref_tet_pts, ref_tet_w);
    ReadQuadrature(prhs[12], prhs[13], 2, true, "ref_tri_pts", "ref_tri_w",
                   ref_tri_pts, ref_tri_w);
    auto curve_gl = RealVector(prhs[14], "curve_gl");
    auto curve_gw = RealVector(prhs[15], "curve_gw");
    if (curve_gl.empty() || curve_gl.size() != curve_gw.size())
        BadArgument("curve_gl and curve_gw must be nonempty vectors of equal length");
    for (double point : curve_gl)
        if (!std::isfinite(point) || point < 0.0 || point > 1.0)
            BadArgument("curve_gl points must be finite and lie in [0,1]");
    for (double weight : curve_gw)
        if (!std::isfinite(weight) || weight <= 0.0)
            BadArgument("curve_gw weights must be positive and finite");
    ReadQuadrature(prhs[16], prhs[17], 3, false, "ref_tet_pts_lo", "ref_tet_w_lo",
                   ref_tet_pts_lo, ref_tet_w_lo);
    ReadQuadrature(prhs[18], prhs[19], 2, false, "ref_tri_pts_lo", "ref_tri_w_lo",
                   ref_tri_pts_lo, ref_tri_w_lo);
    if (ref_tet_w_lo.empty() != ref_tri_w_lo.empty())
        BadArgument("low tet and triangle quadrature rules must be supplied together");
    const double ho_far_factor = Scalar(prhs[20], "ho_far_factor");
    if (ho_far_factor <= 0.0)
        BadArgument("ho_far_factor must be positive");
    auto image_masks = IntegerVector(prhs[21], "image_masks");
    auto image_signs = RealVector(prhs[22], "image_signs");
    if (image_masks.size() != image_signs.size())
        BadArgument("image_masks and image_signs must have equal lengths");
    for (double sign : image_signs)
        if (!std::isfinite(sign))
            BadArgument("image_signs must contain finite values");
    const bool reference_density = Boolean(prhs[23], "reference_density");

    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = static_cast<int>(charge_host.size());
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        std::move(cell_nodes), std::move(face_nodes),
        std::move(cell_vertices), std::move(face_vertices), n_el, curve_order,
        std::move(charge_host), std::move(charge_kind), std::move(charge_expo),
        std::move(ref_tet_pts), std::move(ref_tet_w),
        std::move(ref_tri_pts), std::move(ref_tri_w),
        std::move(curve_gl), std::move(curve_gw),
        std::move(ref_tet_pts_lo), std::move(ref_tet_w_lo),
        std::move(ref_tri_pts_lo), std::move(ref_tri_w_lo), ho_far_factor,
        std::move(image_masks), std::move(image_signs), reference_density);
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramCreateCurvedPolytope(int nlhs, mxArray* plhs[], int nrhs,
                                    const mxArray* prhs[]) {
    CheckArity(nrhs, 16, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_curved_polytope', "
        "cell_curved_nodes, cell_subtet_off, cell_cent, cell_meas, "
        "face_curved_nodes, face_subtri_off, face_cent, face_meas, "
        "ref_tet_pts, ref_tet_w, ref_tri_pts, ref_tri_w, curve_gl, "
        "curve_gw, n_el)");
    const int n_el = PositiveInteger(prhs[15], "n_el");
    std::size_t cell_node_rows = 0, cell_node_cols = 0;
    auto cell_nodes = RealMatrix(
        prhs[1], cell_node_rows, cell_node_cols, "cell_curved_nodes");
    if (cell_node_rows == 0 || cell_node_cols != 3 || cell_node_rows % 10 != 0)
        BadArgument("cell_curved_nodes must have shape (10*n_subtet)-by-3");
    const int n_subtet = static_cast<int>(cell_node_rows / 10);
    auto cell_offsets = IntegerVector(prhs[2], "cell_subtet_off");
    if (cell_offsets.size() != static_cast<std::size_t>(n_el + 1) ||
        cell_offsets.front() != 0 || cell_offsets.back() != n_subtet)
        BadArgument("cell_subtet_off must be a zero-based n_el+1 CSR vector ending at n_subtet");
    for (std::size_t i = 1; i < cell_offsets.size(); ++i)
        if (cell_offsets[i] <= cell_offsets[i - 1])
            BadArgument("every curved polytope cell must contain at least one subtet");

    std::size_t cell_cent_rows = 0, cell_cent_cols = 0;
    auto cell_cent = RealMatrix(prhs[3], cell_cent_rows, cell_cent_cols, "cell_cent");
    auto cell_meas = RealVector(prhs[4], "cell_meas");
    if (cell_cent_rows != static_cast<std::size_t>(n_el) || cell_cent_cols != 3 ||
        cell_meas.size() != static_cast<std::size_t>(n_el))
        BadArgument("cell_cent must be n_el-by-3 with n_el cell_meas entries");

    std::size_t face_node_rows = 0, face_node_cols = 0;
    auto face_nodes = RealMatrix(
        prhs[5], face_node_rows, face_node_cols, "face_curved_nodes");
    if (face_node_rows != 0 && (face_node_cols != 3 || face_node_rows % 6 != 0))
        BadArgument("face_curved_nodes must have shape (6*n_subtri)-by-3");
    const int n_subtri = static_cast<int>(face_node_rows / 6);
    auto face_offsets = IntegerVector(prhs[6], "face_subtri_off");
    if (face_offsets.empty())
        BadArgument("face_subtri_off must contain at least the initial zero");
    const int n_bf = static_cast<int>(face_offsets.size() - 1);
    if (face_offsets.front() != 0 || face_offsets.back() != n_subtri)
        BadArgument("face_subtri_off must be a zero-based CSR vector ending at n_subtri");
    for (std::size_t i = 1; i < face_offsets.size(); ++i)
        if (face_offsets[i] <= face_offsets[i - 1])
            BadArgument("every curved polytope face must contain at least one subtriangle");

    std::size_t face_cent_rows = 0, face_cent_cols = 0;
    auto face_cent = RealMatrix(prhs[7], face_cent_rows, face_cent_cols, "face_cent");
    auto face_meas = RealVector(prhs[8], "face_meas");
    if (face_cent_rows != static_cast<std::size_t>(n_bf) ||
        (n_bf != 0 && face_cent_cols != 3) ||
        face_meas.size() != static_cast<std::size_t>(n_bf))
        BadArgument("face_cent must be n_face-by-3 with n_face face_meas entries");

    auto finite_geometry = [](const std::vector<double>& values) {
        return std::all_of(values.begin(), values.end(),
                           [](double value) { return std::isfinite(value); });
    };
    if (!finite_geometry(cell_nodes) || !finite_geometry(cell_cent) ||
        !finite_geometry(face_nodes) || !finite_geometry(face_cent))
        BadArgument("curved polytope nodes and centroids must contain finite values");
    for (double measure : cell_meas)
        if (!std::isfinite(measure) || measure <= 0.0)
            BadArgument("cell_meas entries must be positive and finite");
    for (double measure : face_meas)
        if (!std::isfinite(measure) || measure <= 0.0)
            BadArgument("face_meas entries must be positive and finite");

    std::vector<double> ref_tet_pts, ref_tet_w, ref_tri_pts, ref_tri_w;
    std::vector<double> curve_gl, curve_gw;
    ReadQuadrature(prhs[9], prhs[10], 3, true, "ref_tet_pts", "ref_tet_w",
                   ref_tet_pts, ref_tet_w);
    ReadQuadrature(prhs[11], prhs[12], 2, true, "ref_tri_pts", "ref_tri_w",
                   ref_tri_pts, ref_tri_w);
    ReadRule1D(prhs[13], prhs[14], "curve_gl", "curve_gw", curve_gl, curve_gw);

    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = n_el + n_bf;
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        std::move(cell_nodes), std::move(cell_offsets), std::move(cell_cent),
        std::move(cell_meas), std::move(face_nodes), std::move(face_offsets),
        std::move(face_cent), std::move(face_meas), std::move(ref_tet_pts),
        std::move(ref_tet_w), std::move(ref_tri_pts), std::move(ref_tri_w),
        std::move(curve_gl), std::move(curve_gw), n_el);
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramCreateHex(int nlhs, mxArray* plhs[], int nrhs,
                         const mxArray* prhs[]) {
    CheckArity(nrhs, 24, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_hex', hex_cell_nodes, "
        "quad_face_nodes, n_el, n_bf, charge_host, charge_kind, charge_expo, "
        "sym_tet_pts, sym_tet_w, sym_tri_pts, sym_tri_w, gl_out, gw_out, "
        "gl_in, gw_in, far_tet_pts, far_tet_w, far_tri_pts, far_tri_w, "
        "near_grade, far_inner_factor, image_masks, image_signs)");
    const int n_el = PositiveInteger(prhs[3], "n_el");
    const int n_bf = NonnegativeInteger(prhs[4], "n_bf");
    std::size_t cell_rows = 0, cell_cols = 0;
    auto cell_nodes = RealMatrix(prhs[1], cell_rows, cell_cols, "hex_cell_nodes");
    if (cell_rows != 27u * static_cast<std::size_t>(n_el) || cell_cols != 3)
        BadArgument("hex_cell_nodes must have shape (27*n_el)-by-3");
    std::size_t face_rows = 0, face_cols = 0;
    auto face_nodes = RealMatrix(prhs[2], face_rows, face_cols, "quad_face_nodes");
    if (face_rows != 9u * static_cast<std::size_t>(n_bf) ||
        (n_bf != 0 && face_cols != 3))
        BadArgument("quad_face_nodes must have shape (9*n_bf)-by-3");

    auto charge_host = IntegerVector(prhs[5], "charge_host");
    auto charge_kind = IntegerVector(prhs[6], "charge_kind");
    std::size_t exponent_rows = 0, exponent_cols = 0;
    auto charge_expo = IntegerMatrix(
        prhs[7], exponent_rows, exponent_cols, "charge_expo");
    ValidateChargeDescriptors(charge_host, charge_kind, charge_expo,
                              exponent_rows, exponent_cols, n_el, n_bf);

    std::vector<double> sym_tet_pts, sym_tet_w, sym_tri_pts, sym_tri_w;
    std::vector<double> far_tet_pts, far_tet_w, far_tri_pts, far_tri_w;
    std::vector<double> gl_out, gw_out, gl_in, gw_in;
    ReadQuadrature(prhs[8], prhs[9], 3, true, "sym_tet_pts", "sym_tet_w",
                   sym_tet_pts, sym_tet_w);
    ReadQuadrature(prhs[10], prhs[11], 2, true, "sym_tri_pts", "sym_tri_w",
                   sym_tri_pts, sym_tri_w);
    ReadRule1D(prhs[12], prhs[13], "gl_out", "gw_out", gl_out, gw_out);
    ReadRule1D(prhs[14], prhs[15], "gl_in", "gw_in", gl_in, gw_in);
    ReadQuadrature(prhs[16], prhs[17], 3, true, "far_tet_pts", "far_tet_w",
                   far_tet_pts, far_tet_w);
    ReadQuadrature(prhs[18], prhs[19], 2, true, "far_tri_pts", "far_tri_w",
                   far_tri_pts, far_tri_w);
    const double near_grade = Scalar(prhs[20], "near_grade");
    const double far_inner_factor = Scalar(prhs[21], "far_inner_factor");
    if (near_grade <= 0.0 || far_inner_factor <= 0.0)
        BadArgument("near_grade and far_inner_factor must be positive");
    auto image_masks = IntegerVector(prhs[22], "image_masks");
    auto image_signs = RealVector(prhs[23], "image_signs");
    if (image_masks.size() != image_signs.size())
        BadArgument("image_masks and image_signs must have equal lengths");
    for (double sign : image_signs)
        if (!std::isfinite(sign))
            BadArgument("image_signs must contain finite values");

    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = static_cast<int>(charge_host.size());
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        std::move(cell_nodes), std::move(face_nodes), n_el, n_bf,
        std::move(charge_host), std::move(charge_kind), std::move(charge_expo),
        std::move(sym_tet_pts), std::move(sym_tet_w),
        std::move(sym_tri_pts), std::move(sym_tri_w),
        std::move(gl_out), std::move(gw_out), std::move(gl_in), std::move(gw_in),
        std::move(far_tet_pts), std::move(far_tet_w),
        std::move(far_tri_pts), std::move(far_tri_w), near_grade,
        far_inner_factor, std::move(image_masks), std::move(image_signs));
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramCreateHighOrderTet(int nlhs, mxArray* plhs[], int nrhs,
                                  const mxArray* prhs[]) {
    CheckArity(nrhs, 22, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_high_order_tet', "
        "cell_verts, face_verts, n_el, charge_host, charge_kind, charge_expo, "
        "ref_tet_pts, ref_tet_w, ref_tri_pts, ref_tri_w, ref_tet_pts_lo, "
        "ref_tet_w_lo, ref_tri_pts_lo, ref_tri_w_lo, ho_far_factor, "
        "ref_tet_pts_in, ref_tet_w_in, ref_tri_pts_in, ref_tri_w_in, "
        "image_masks, image_signs)");
    const int n_el = PositiveInteger(prhs[3], "n_el");
    std::size_t cell_rows = 0, cell_cols = 0;
    auto cell_verts = RealMatrix(prhs[1], cell_rows, cell_cols, "cell_verts");
    if (cell_rows != 4u * static_cast<std::size_t>(n_el) || cell_cols != 3)
        BadArgument("cell_verts must have shape (4*n_el)-by-3");
    std::size_t face_rows = 0, face_cols = 0;
    auto face_verts = RealMatrix(prhs[2], face_rows, face_cols, "face_verts");
    if (face_rows != 0 && (face_cols != 3 || face_rows % 3 != 0))
        BadArgument("face_verts must have shape (3*n_face)-by-3");
    const int n_face = static_cast<int>(face_rows / 3);

    auto charge_host = IntegerVector(prhs[4], "charge_host");
    auto charge_kind = IntegerVector(prhs[5], "charge_kind");
    std::size_t exponent_rows = 0, exponent_cols = 0;
    auto charge_expo = IntegerMatrix(
        prhs[6], exponent_rows, exponent_cols, "charge_expo");
    const std::size_t n_charge = charge_host.size();
    ValidateChargeDescriptors(charge_host, charge_kind, charge_expo,
                              exponent_rows, exponent_cols, n_el, n_face);
    std::vector<double> ref_tet_pts, ref_tet_w, ref_tri_pts, ref_tri_w;
    std::vector<double> ref_tet_pts_lo, ref_tet_w_lo, ref_tri_pts_lo, ref_tri_w_lo;
    std::vector<double> ref_tet_pts_in, ref_tet_w_in, ref_tri_pts_in, ref_tri_w_in;
    ReadQuadrature(prhs[7], prhs[8], 3, true, "ref_tet_pts", "ref_tet_w",
                   ref_tet_pts, ref_tet_w);
    ReadQuadrature(prhs[9], prhs[10], 2, true, "ref_tri_pts", "ref_tri_w",
                   ref_tri_pts, ref_tri_w);
    ReadQuadrature(prhs[11], prhs[12], 3, false, "ref_tet_pts_lo", "ref_tet_w_lo",
                   ref_tet_pts_lo, ref_tet_w_lo);
    ReadQuadrature(prhs[13], prhs[14], 2, false, "ref_tri_pts_lo", "ref_tri_w_lo",
                   ref_tri_pts_lo, ref_tri_w_lo);
    if (ref_tet_w_lo.empty() != ref_tri_w_lo.empty())
        BadArgument("low tet and triangle quadrature rules must be supplied together");
    const double ho_far_factor = Scalar(prhs[15], "ho_far_factor");
    if (ho_far_factor <= 0.0)
        BadArgument("ho_far_factor must be positive");
    ReadQuadrature(prhs[16], prhs[17], 3, false, "ref_tet_pts_in", "ref_tet_w_in",
                   ref_tet_pts_in, ref_tet_w_in);
    ReadQuadrature(prhs[18], prhs[19], 2, false, "ref_tri_pts_in", "ref_tri_w_in",
                   ref_tri_pts_in, ref_tri_w_in);
    if (ref_tet_w_in.empty() != ref_tri_w_in.empty())
        BadArgument("inner tet and triangle quadrature rules must be supplied together");
    auto image_masks = IntegerVector(prhs[20], "image_masks");
    auto image_signs = RealVector(prhs[21], "image_signs");
    if (image_masks.size() != image_signs.size())
        BadArgument("image_masks and image_signs must have equal lengths");
    for (double sign : image_signs)
        if (!std::isfinite(sign))
            BadArgument("image_signs must contain finite values");

    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = static_cast<int>(n_charge);
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        std::move(cell_verts), std::move(face_verts), n_el,
        std::move(charge_host), std::move(charge_kind), std::move(charge_expo),
        std::move(ref_tet_pts), std::move(ref_tet_w),
        std::move(ref_tri_pts), std::move(ref_tri_w),
        std::move(ref_tet_pts_lo), std::move(ref_tet_w_lo),
        std::move(ref_tri_pts_lo), std::move(ref_tri_w_lo), ho_far_factor,
        std::move(ref_tet_pts_in), std::move(ref_tet_w_in),
        std::move(ref_tri_pts_in), std::move(ref_tri_w_in),
        std::move(image_masks), std::move(image_signs));
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramCreateLocalPolynomials(int nlhs, mxArray* plhs[], int nrhs,
                                      const mxArray* prhs[]) {
    CheckArity(nrhs, 8, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_local_polynomials', "
        "cell_verts, n_el, charge_host, polynomial_coefficients, "
        "polynomial_exponents, ref_tet_pts, ref_tet_w)");
    const int n_el = PositiveInteger(prhs[2], "n_el");
    std::size_t cell_rows = 0, cell_cols = 0;
    auto cell_verts = RealMatrix(prhs[1], cell_rows, cell_cols, "cell_verts");
    if (cell_rows != 4u * static_cast<std::size_t>(n_el) || cell_cols != 3)
        BadArgument("cell_verts must have shape (4*n_el)-by-3");
    auto charge_host = IntegerVector(prhs[3], "charge_host");
    std::size_t coefficient_rows = 0, coefficient_cols = 0;
    auto coefficients = RealMatrix(
        prhs[4], coefficient_rows, coefficient_cols, "polynomial_coefficients");
    std::size_t exponent_rows = 0, exponent_cols = 0;
    auto exponent_values = RealMatrix(
        prhs[5], exponent_rows, exponent_cols, "polynomial_exponents");
    std::size_t ref_rows = 0, ref_cols = 0;
    auto ref_points = RealMatrix(prhs[6], ref_rows, ref_cols, "ref_tet_pts");
    auto ref_weights = RealVector(prhs[7], "ref_tet_w");
    if (charge_host.size() != coefficient_rows)
        BadArgument("charge_host and polynomial_coefficients must have equal row counts");
    if (exponent_cols != 3 || exponent_rows != coefficient_cols)
        BadArgument("polynomial_exponents must have shape (n_monomial,3)");
    if (ref_cols != 3 || ref_rows != ref_weights.size() || ref_rows == 0)
        BadArgument("ref_tet_pts must be N-by-3 with one ref_tet_w per row");
    for (int host : charge_host)
        if (host < 0 || host >= n_el)
            BadArgument("charge_host uses zero-based indices in [0,n_el)");
    std::vector<int> exponents(exponent_values.size());
    for (std::size_t i = 0; i < exponent_values.size(); ++i) {
        const double value = exponent_values[i];
        if (value < 0.0 || value != std::floor(value) ||
            value > static_cast<double>(std::numeric_limits<int>::max()))
            BadArgument("polynomial_exponents must contain nonnegative integers");
        exponents[i] = static_cast<int>(value);
    }
    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = static_cast<int>(coefficient_rows);
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        std::move(cell_verts), n_el, std::move(charge_host),
        std::move(coefficients), std::move(exponents),
        std::move(ref_points), std::move(ref_weights));
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramCreatePlanar2D(int nlhs, mxArray* plhs[], int nrhs,
                              const mxArray* prhs[]) {
    CheckArity(nrhs, 25, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_planar_2d', dim2, "
        "geometry_order, cell_map, cell_type, edge_map, n_el, n_be, "
        "charge_host, charge_kind, charge_expo, sym_tri_pts, sym_tri_w, "
        "gl_quad, gw_quad, gl_edge, gw_edge, gl_in, gw_in, far_tri_pts, "
        "far_tri_w, near_grade, far_inner_factor, image_masks, image_signs)");
    const int dim2 = PositiveInteger(prhs[1], "dim2");
    if (dim2 != 2)
        BadArgument("dim2 must equal 2 for the planar logarithmic kernel");
    const int geometry_order = PositiveInteger(prhs[2], "geometry_order");
    if (geometry_order > 3)
        BadArgument("geometry_order must lie in {1,2,3}");
    const int n_el = PositiveInteger(prhs[6], "n_el");
    const int n_be = NonnegativeInteger(prhs[7], "n_be");

    std::size_t cell_rows = 0, cell_cols = 0;
    auto cell_map = RealMatrix(prhs[3], cell_rows, cell_cols, "cell_map");
    const std::size_t cell_coefficients =
        static_cast<std::size_t>(geometry_order + 1) *
        static_cast<std::size_t>(geometry_order + 1);
    if (cell_rows != static_cast<std::size_t>(n_el) * cell_coefficients ||
        cell_cols != 2)
        BadArgument("cell_map must have shape (n_el*(geometry_order+1)^2)-by-2");
    auto cell_type = IntegerVector(prhs[4], "cell_type");
    if (cell_type.size() != static_cast<std::size_t>(n_el))
        BadArgument("cell_type must have n_el entries");
    for (int type : cell_type)
        if (type != 0 && type != 1)
            BadArgument("cell_type entries must be 0 (triangle) or 1 (quadrilateral)");

    std::size_t edge_rows = 0, edge_cols = 0;
    auto edge_map = RealMatrix(prhs[5], edge_rows, edge_cols, "edge_map");
    if (edge_rows != static_cast<std::size_t>(n_be) *
                         static_cast<std::size_t>(geometry_order + 1) ||
        (n_be != 0 && edge_cols != 2))
        BadArgument("edge_map must have shape (n_be*(geometry_order+1))-by-2");
    if (!std::all_of(cell_map.begin(), cell_map.end(),
                     [](double value) { return std::isfinite(value); }) ||
        !std::all_of(edge_map.begin(), edge_map.end(),
                     [](double value) { return std::isfinite(value); }))
        BadArgument("cell_map and edge_map must contain finite values");

    auto charge_host = IntegerVector(prhs[8], "charge_host");
    auto charge_kind = IntegerVector(prhs[9], "charge_kind");
    std::size_t exponent_rows = 0, exponent_cols = 0;
    auto charge_expo = IntegerMatrix(
        prhs[10], exponent_rows, exponent_cols, "charge_expo");
    ValidateChargeDescriptors(charge_host, charge_kind, charge_expo,
                              exponent_rows, exponent_cols, n_el, n_be);
    for (std::size_t charge = 0; charge < charge_host.size(); ++charge) {
        const int ex = charge_expo[3 * charge];
        const int ey = charge_expo[3 * charge + 1];
        const int ez = charge_expo[3 * charge + 2];
        if (ex > 3 || ey > 3 || ez != 0)
            BadArgument("planar charge exponents must satisfy ex,ey <= 3 and ez = 0");
        if (charge_kind[charge] == 1 && ey != 0)
            BadArgument("planar edge charges support only the first reference exponent");
    }

    std::vector<double> sym_tri_pts, sym_tri_w, far_tri_pts, far_tri_w;
    std::vector<double> gl_quad, gw_quad, gl_edge, gw_edge, gl_in, gw_in;
    ReadQuadrature(prhs[11], prhs[12], 2, true, "sym_tri_pts", "sym_tri_w",
                   sym_tri_pts, sym_tri_w);
    ReadRule1D(prhs[13], prhs[14], "gl_quad", "gw_quad", gl_quad, gw_quad);
    ReadRule1D(prhs[15], prhs[16], "gl_edge", "gw_edge", gl_edge, gw_edge);
    ReadRule1D(prhs[17], prhs[18], "gl_in", "gw_in", gl_in, gw_in);
    ReadQuadrature(prhs[19], prhs[20], 2, true, "far_tri_pts", "far_tri_w",
                   far_tri_pts, far_tri_w);
    const double near_grade = Scalar(prhs[21], "near_grade");
    const double far_inner_factor = Scalar(prhs[22], "far_inner_factor");
    if (!std::isfinite(near_grade) || !std::isfinite(far_inner_factor) ||
        near_grade <= 0.0 || far_inner_factor <= 0.0)
        BadArgument("near_grade and far_inner_factor must be positive and finite");
    auto image_masks = IntegerVector(prhs[23], "image_masks");
    auto image_signs = RealVector(prhs[24], "image_signs");
    if (image_masks.size() != image_signs.size())
        BadArgument("image_masks and image_signs must have equal lengths");
    for (int mask : image_masks)
        if (mask < 1 || mask > 3)
            BadArgument("planar image_masks entries must use x/y bits 1..3");
    for (double sign : image_signs)
        if (!std::isfinite(sign))
            BadArgument("image_signs must contain finite values");

    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = static_cast<int>(charge_host.size());
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        dim2, geometry_order, std::move(cell_map), std::move(cell_type),
        std::move(edge_map), n_el, n_be, std::move(charge_host),
        std::move(charge_kind), std::move(charge_expo),
        std::move(sym_tri_pts), std::move(sym_tri_w),
        std::move(gl_quad), std::move(gw_quad),
        std::move(gl_edge), std::move(gw_edge),
        std::move(gl_in), std::move(gw_in),
        std::move(far_tri_pts), std::move(far_tri_w), near_grade,
        far_inner_factor, std::move(image_masks), std::move(image_signs));
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramCreateWedge(int nlhs, mxArray* plhs[], int nrhs,
                           const mxArray* prhs[]) {
    CheckArity(nrhs, 27, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_wedge', wedge_cell_nodes, "
        "face_nodes, face_type, n_el, n_bf, charge_host, charge_kind, charge_expo, "
        "sym_tet_pts, sym_tet_w, sym_tri_pts, sym_tri_w, field_tri_pts, "
        "field_tri_w, gl_out, gw_out, gl_in, gw_in, far_tet_pts, far_tet_w, "
        "far_tri_pts, far_tri_w, near_grade, far_inner_factor, image_masks, "
        "image_signs)");
    const int n_el = PositiveInteger(prhs[4], "n_el");
    const int n_bf = NonnegativeInteger(prhs[5], "n_bf");
    std::size_t cell_rows = 0, cell_cols = 0;
    auto cell_nodes = RealMatrix(prhs[1], cell_rows, cell_cols, "wedge_cell_nodes");
    if (cell_rows != 18u * static_cast<std::size_t>(n_el) || cell_cols != 3)
        BadArgument("wedge_cell_nodes must have shape (18*n_el)-by-3");
    std::size_t face_rows = 0, face_cols = 0;
    auto face_nodes = RealMatrix(prhs[2], face_rows, face_cols, "face_nodes");
    if (face_rows != 9u * static_cast<std::size_t>(n_bf) ||
        (n_bf != 0 && face_cols != 3))
        BadArgument("face_nodes must have shape (9*n_bf)-by-3");
    auto face_type = IntegerVector(prhs[3], "face_type");
    if (face_type.size() != static_cast<std::size_t>(n_bf))
        BadArgument("face_type must have n_bf entries");
    for (int type : face_type)
        if (type != 0 && type != 1)
            BadArgument("face_type entries must be 0 (triangle) or 1 (quadrilateral)");

    auto charge_host = IntegerVector(prhs[6], "charge_host");
    auto charge_kind = IntegerVector(prhs[7], "charge_kind");
    std::size_t exponent_rows = 0, exponent_cols = 0;
    auto charge_expo = IntegerMatrix(
        prhs[8], exponent_rows, exponent_cols, "charge_expo");
    ValidateChargeDescriptors(charge_host, charge_kind, charge_expo,
                              exponent_rows, exponent_cols, n_el, n_bf);
    for (int exponent : charge_expo)
        if (exponent > 2)
            BadArgument("wedge charge_expo entries must lie in {0,1,2}");

    std::vector<double> sym_tet_pts, sym_tet_w, sym_tri_pts, sym_tri_w;
    std::vector<double> field_tri_pts, field_tri_w;
    std::vector<double> far_tet_pts, far_tet_w, far_tri_pts, far_tri_w;
    std::vector<double> gl_out, gw_out, gl_in, gw_in;
    ReadQuadrature(prhs[9], prhs[10], 3, true, "sym_tet_pts", "sym_tet_w",
                   sym_tet_pts, sym_tet_w);
    ReadQuadrature(prhs[11], prhs[12], 2, true, "sym_tri_pts", "sym_tri_w",
                   sym_tri_pts, sym_tri_w);
    ReadQuadrature(prhs[13], prhs[14], 2, true, "field_tri_pts", "field_tri_w",
                   field_tri_pts, field_tri_w);
    ReadRule1D(prhs[15], prhs[16], "gl_out", "gw_out", gl_out, gw_out);
    ReadRule1D(prhs[17], prhs[18], "gl_in", "gw_in", gl_in, gw_in);
    ReadQuadrature(prhs[19], prhs[20], 3, true, "far_tet_pts", "far_tet_w",
                   far_tet_pts, far_tet_w);
    ReadQuadrature(prhs[21], prhs[22], 2, true, "far_tri_pts", "far_tri_w",
                   far_tri_pts, far_tri_w);
    const double near_grade = Scalar(prhs[23], "near_grade");
    const double far_inner_factor = Scalar(prhs[24], "far_inner_factor");
    if (near_grade <= 0.0 || far_inner_factor <= 0.0)
        BadArgument("near_grade and far_inner_factor must be positive");
    auto image_masks = IntegerVector(prhs[25], "image_masks");
    auto image_signs = RealVector(prhs[26], "image_signs");
    if (image_masks.size() != image_signs.size())
        BadArgument("image_masks and image_signs must have equal lengths");
    for (double sign : image_signs)
        if (!std::isfinite(sign))
            BadArgument("image_signs must contain finite values");

    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = static_cast<int>(charge_host.size());
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        std::move(cell_nodes), std::move(face_nodes), std::move(face_type),
        n_el, n_bf, std::move(charge_host), std::move(charge_kind),
        std::move(charge_expo), std::move(sym_tet_pts), std::move(sym_tet_w),
        std::move(sym_tri_pts), std::move(sym_tri_w),
        std::move(field_tri_pts), std::move(field_tri_w),
        std::move(gl_out), std::move(gw_out), std::move(gl_in), std::move(gw_in),
        std::move(far_tet_pts), std::move(far_tet_w),
        std::move(far_tri_pts), std::move(far_tri_w), near_grade,
        far_inner_factor, std::move(image_masks), std::move(image_signs));
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramHexDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "matrix = radia_mex('hacapk.charge_gram.hex_directional_derivative', "
        "handle, cell_node_velocity, face_node_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    std::size_t cell_count = 0, cell_nodes = 0, cell_components = 0;
    std::size_t face_count = 0, face_nodes = 0, face_components = 0;
    auto cell_velocity = RealTensor3(
        prhs[2], cell_count, cell_nodes, cell_components, "cell_node_velocity");
    auto face_velocity = RealTensor3(
        prhs[3], face_count, face_nodes, face_components, "face_node_velocity");
    if (cell_nodes != 27 || cell_components != 3)
        BadArgument("cell_node_velocity must have shape ncell-by-27-by-3");
    if (face_nodes != 9 || face_components != 3)
        BadArgument("face_node_velocity must have shape nface-by-9-by-3");
    const auto finite = [](double value) { return std::isfinite(value); };
    if (!std::all_of(cell_velocity.begin(), cell_velocity.end(), finite) ||
        !std::all_of(face_velocity.begin(), face_velocity.end(), finite))
        BadArgument("charge-Gram velocities must contain finite values");
    auto derivative = holder.manager->HexChargeGramDirectionalDerivative(
        cell_velocity, face_velocity);
    const std::size_t n = static_cast<std::size_t>(
        std::llround(std::sqrt(static_cast<double>(derivative.size()))));
    if (n * n != derivative.size() ||
        !std::all_of(derivative.begin(), derivative.end(), finite))
        throw std::runtime_error(
            "HEX charge-Gram derivative returned an invalid matrix");
    plhs[0] = RealMatrixOutput(derivative, n, n);
}

void ChargeGramHexFaceSelfBlockDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "block = radia_mex('hacapk.charge_gram."
        "hex_face_self_block_directional_derivative', handle, host, node_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const int host = PositiveInteger(prhs[2], "host");
    std::size_t rows = 0, cols = 0;
    auto velocity = RealMatrix(prhs[3], rows, cols, "node_velocity");
    if (rows != 9 || cols != 3)
        BadArgument("node_velocity must have shape 9-by-3");
    if (!std::all_of(velocity.begin(), velocity.end(),
                     [](double value) { return std::isfinite(value); }))
        BadArgument("node_velocity must contain finite values");
    auto derivative = holder.manager->HexFaceSelfBlockDirectionalDerivative(
        host - 1, velocity);
    const std::size_t block_size = static_cast<std::size_t>(
        std::llround(std::sqrt(static_cast<double>(derivative.size()))));
    if (block_size * block_size != derivative.size())
        throw std::runtime_error(
            "HEX face self-block derivative returned a nonsquare block");
    plhs[0] = RealMatrixOutput(derivative, block_size, block_size);
}

void ChargeGramHexVolumeSelfBlockDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "block = radia_mex('hacapk.charge_gram."
        "hex_volume_self_block_directional_derivative', handle, host, node_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const int host = PositiveInteger(prhs[2], "host");
    std::size_t rows = 0, cols = 0;
    auto velocity = RealMatrix(prhs[3], rows, cols, "node_velocity");
    if (rows != 27 || cols != 3)
        BadArgument("node_velocity must have shape 27-by-3");
    if (!std::all_of(velocity.begin(), velocity.end(),
                     [](double value) { return std::isfinite(value); }))
        BadArgument("node_velocity must contain finite values");
    auto derivative = holder.manager->HexVolumeSelfBlockDirectionalDerivative(
        host - 1, velocity);
    const std::size_t block_size = static_cast<std::size_t>(
        std::llround(std::sqrt(static_cast<double>(derivative.size()))));
    if (block_size * block_size != derivative.size())
        throw std::runtime_error("HEX self-block derivative returned a nonsquare block");
    plhs[0] = RealMatrixOutput(derivative, block_size, block_size);
}

void ChargeGramTetChargeMapRowDirectionalRates(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "rates = radia_mex('hacapk.charge_gram."
        "tet_charge_map_row_directional_rates', handle, "
        "cell_vertex_velocity, face_vertex_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    std::size_t cell_count = 0, cell_nodes = 0, cell_components = 0;
    std::size_t face_count = 0, face_nodes = 0, face_components = 0;
    auto cell_velocity = RealTensor3(
        prhs[2], cell_count, cell_nodes, cell_components, "cell_vertex_velocity");
    auto face_velocity = RealTensor3(
        prhs[3], face_count, face_nodes, face_components, "face_vertex_velocity");
    if (cell_nodes != 4 || cell_components != 3)
        BadArgument("cell_vertex_velocity must have shape ncell-by-4-by-3");
    if (face_nodes != 3 || face_components != 3)
        BadArgument("face_vertex_velocity must have shape nface-by-3-by-3");
    const auto finite = [](double value) { return std::isfinite(value); };
    if (!std::all_of(cell_velocity.begin(), cell_velocity.end(), finite) ||
        !std::all_of(face_velocity.begin(), face_velocity.end(), finite))
        BadArgument("charge-map velocities must contain finite values");
    auto rates = holder.manager->TetChargeMapRowDirectionalRates(
        cell_velocity, face_velocity);
    if (!std::all_of(rates.begin(), rates.end(), finite))
        throw std::runtime_error("TET charge-map derivative returned invalid rates");
    plhs[0] = RealColumn(rates);
}

void ChargeGramTetDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "matrix = radia_mex('hacapk.charge_gram.tet_directional_derivative', "
        "handle, cell_vertex_velocity, face_vertex_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    std::size_t cell_count = 0, cell_nodes = 0, cell_components = 0;
    std::size_t face_count = 0, face_nodes = 0, face_components = 0;
    auto cell_velocity = RealTensor3(
        prhs[2], cell_count, cell_nodes, cell_components, "cell_vertex_velocity");
    auto face_velocity = RealTensor3(
        prhs[3], face_count, face_nodes, face_components, "face_vertex_velocity");
    if (cell_nodes != 4 || cell_components != 3)
        BadArgument("cell_vertex_velocity must have shape ncell-by-4-by-3");
    if (face_nodes != 3 || face_components != 3)
        BadArgument("face_vertex_velocity must have shape nface-by-3-by-3");
    const auto finite = [](double value) { return std::isfinite(value); };
    if (!std::all_of(cell_velocity.begin(), cell_velocity.end(), finite) ||
        !std::all_of(face_velocity.begin(), face_velocity.end(), finite))
        BadArgument("charge-Gram velocities must contain finite values");
    auto derivative = holder.manager->TetChargeGramDirectionalDerivative(
        cell_velocity, face_velocity);
    const std::size_t n = static_cast<std::size_t>(
        std::llround(std::sqrt(static_cast<double>(derivative.size()))));
    if (n * n != derivative.size() ||
        !std::all_of(derivative.begin(), derivative.end(), finite))
        throw std::runtime_error(
            "TET charge-Gram derivative returned an invalid matrix");
    plhs[0] = RealMatrixOutput(derivative, n, n);
}

void ChargeGramTetFaceSelfBlockDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "block = radia_mex('hacapk.charge_gram."
        "tet_face_self_block_directional_derivative', handle, host, node_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const int host = PositiveInteger(prhs[2], "host");
    std::size_t rows = 0, cols = 0;
    auto velocity = RealMatrix(prhs[3], rows, cols, "node_velocity");
    if (rows != 3 || cols != 3)
        BadArgument("node_velocity must have shape 3-by-3");
    if (!std::all_of(velocity.begin(), velocity.end(),
                     [](double value) { return std::isfinite(value); }))
        BadArgument("node_velocity must contain finite values");
    auto derivative = holder.manager->TetFaceSelfBlockDirectionalDerivative(
        host - 1, velocity);
    const std::size_t block_size = static_cast<std::size_t>(
        std::llround(std::sqrt(static_cast<double>(derivative.size()))));
    if (block_size * block_size != derivative.size())
        throw std::runtime_error(
            "TET face self-block derivative returned a nonsquare block");
    plhs[0] = RealMatrixOutput(derivative, block_size, block_size);
}

void ChargeGramTetVolumeSelfBlockDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "block = radia_mex('hacapk.charge_gram."
        "tet_volume_self_block_directional_derivative', handle, host, node_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const int host = PositiveInteger(prhs[2], "host");
    std::size_t rows = 0, cols = 0;
    auto velocity = RealMatrix(prhs[3], rows, cols, "node_velocity");
    if (rows != 4 || cols != 3)
        BadArgument("node_velocity must have shape 4-by-3");
    if (!std::all_of(velocity.begin(), velocity.end(),
                     [](double value) { return std::isfinite(value); }))
        BadArgument("node_velocity must contain finite values");
    auto derivative = holder.manager->TetVolumeSelfBlockDirectionalDerivative(
        host - 1, velocity);
    const std::size_t block_size = static_cast<std::size_t>(
        std::llround(std::sqrt(static_cast<double>(derivative.size()))));
    if (block_size * block_size != derivative.size())
        throw std::runtime_error(
            "TET volume self-block derivative returned a nonsquare block");
    plhs[0] = RealMatrixOutput(derivative, block_size, block_size);
}

void ChargeGramWedgeDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "matrix = radia_mex('hacapk.charge_gram.wedge_directional_derivative', "
        "handle, cell_node_velocity, face_node_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    std::size_t cell_count = 0, cell_nodes = 0, cell_components = 0;
    std::size_t face_count = 0, face_nodes = 0, face_components = 0;
    auto cell_velocity = RealTensor3(
        prhs[2], cell_count, cell_nodes, cell_components, "cell_node_velocity");
    auto face_velocity = RealTensor3(
        prhs[3], face_count, face_nodes, face_components, "face_node_velocity");
    if (cell_nodes != 18 || cell_components != 3)
        BadArgument("cell_node_velocity must have shape ncell-by-18-by-3");
    if (face_nodes != 9 || face_components != 3)
        BadArgument("face_node_velocity must have shape nface-by-9-by-3");
    const auto finite = [](double value) { return std::isfinite(value); };
    if (!std::all_of(cell_velocity.begin(), cell_velocity.end(), finite) ||
        !std::all_of(face_velocity.begin(), face_velocity.end(), finite))
        BadArgument("charge-Gram velocities must contain finite values");
    auto derivative = holder.manager->WedgeChargeGramDirectionalDerivative(
        cell_velocity, face_velocity);
    const std::size_t n = static_cast<std::size_t>(
        std::llround(std::sqrt(static_cast<double>(derivative.size()))));
    if (n * n != derivative.size() ||
        !std::all_of(derivative.begin(), derivative.end(), finite))
        throw std::runtime_error(
            "WEDGE charge-Gram derivative returned an invalid matrix");
    plhs[0] = RealMatrixOutput(derivative, n, n);
}

void ChargeGramWedgeFaceSelfBlockDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "block = radia_mex('hacapk.charge_gram."
        "wedge_face_self_block_directional_derivative', handle, host, node_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const int host = PositiveInteger(prhs[2], "host");
    std::size_t rows = 0, cols = 0;
    auto velocity = RealMatrix(prhs[3], rows, cols, "node_velocity");
    if ((rows != 6 && rows != 9) || cols != 3)
        BadArgument("node_velocity must have shape 6-by-3 or 9-by-3");
    if (!std::all_of(velocity.begin(), velocity.end(),
                     [](double value) { return std::isfinite(value); }))
        BadArgument("node_velocity must contain finite values");
    auto derivative = holder.manager->WedgeFaceSelfBlockDirectionalDerivative(
        host - 1, velocity);
    const std::size_t block_size = static_cast<std::size_t>(
        std::llround(std::sqrt(static_cast<double>(derivative.size()))));
    if (block_size * block_size != derivative.size())
        throw std::runtime_error(
            "WEDGE face self-block derivative returned a nonsquare block");
    plhs[0] = RealMatrixOutput(derivative, block_size, block_size);
}

void ChargeGramWedgeVolumeSelfBlockDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "block = radia_mex('hacapk.charge_gram."
        "wedge_volume_self_block_directional_derivative', handle, host, node_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const int host = PositiveInteger(prhs[2], "host");
    std::size_t rows = 0, cols = 0;
    auto velocity = RealMatrix(prhs[3], rows, cols, "node_velocity");
    if (rows != 18 || cols != 3)
        BadArgument("node_velocity must have shape 18-by-3");
    if (!std::all_of(velocity.begin(), velocity.end(),
                     [](double value) { return std::isfinite(value); }))
        BadArgument("node_velocity must contain finite values");
    auto derivative = holder.manager->WedgeVolumeSelfBlockDirectionalDerivative(
        host - 1, velocity);
    const std::size_t block_size = static_cast<std::size_t>(
        std::llround(std::sqrt(static_cast<double>(derivative.size()))));
    if (block_size * block_size != derivative.size())
        throw std::runtime_error(
            "WEDGE volume self-block derivative returned a nonsquare block");
    plhs[0] = RealMatrixOutput(derivative, block_size, block_size);
}

void ChargeGramConfiguredFieldFunctionalRows(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "rows = radia_mex('hacapk.charge_gram."
        "configured_field_functional_rows', handle, observations, weights)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    std::size_t n_observations = 0, observation_components = 0;
    auto observations = RealMatrix(
        prhs[2], n_observations, observation_components, "observations");
    std::size_t n_rows = 0, weight_observations = 0;
    std::size_t weight_components = 0;
    auto weights = RealTensor3(prhs[3], n_rows, weight_observations,
                               weight_components, "weights");
    if (n_observations == 0 || observation_components != 3 || n_rows == 0 ||
        weight_observations != n_observations || weight_components != 3)
        BadArgument(
            "observations must be n-by-3 and weights must be n_rows-by-n-by-3");
    if (n_rows > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the functional-row count exceeds the native integer range");
    auto rows = holder.manager->ConfiguredFieldFunctionalRows(
        observations, weights, static_cast<int>(n_rows));
    plhs[0] = RealMatrixOutput(
        rows, n_rows,
        static_cast<std::size_t>(holder.manager->ConfiguredNFace()));
}

void ChargeGramConfiguredFieldFunctionalRowsDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 6, nlhs, 1,
        "rows = radia_mex('hacapk.charge_gram."
        "configured_field_functional_rows_directional_derivative', handle, "
        "observations, weights, cell_vertex_velocity, face_vertex_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    std::size_t n_observations = 0, observation_components = 0;
    auto observations = RealMatrix(
        prhs[2], n_observations, observation_components, "observations");
    std::size_t n_rows = 0, weight_observations = 0;
    std::size_t weight_components = 0;
    auto weights = RealTensor3(prhs[3], n_rows, weight_observations,
                               weight_components, "weights");
    std::size_t n_modes = 0, n_cells = 0, cell_nodes = 0;
    std::size_t cell_components = 0;
    auto cell_velocity = RealTensor4(
        prhs[4], n_modes, n_cells, cell_nodes, cell_components,
        "cell_vertex_velocity");
    std::size_t face_modes = 0, n_faces = 0, face_nodes = 0;
    std::size_t face_components = 0;
    auto face_velocity = RealTensor4(
        prhs[5], face_modes, n_faces, face_nodes, face_components,
        "face_vertex_velocity");
    if (n_observations == 0 || observation_components != 3 || n_rows == 0 ||
        weight_observations != n_observations || weight_components != 3)
        BadArgument(
            "observations must be n-by-3 and weights must be n_rows-by-n-by-3");
    if (n_modes == 0 || face_modes != n_modes || cell_nodes != 4 ||
        face_nodes != 3 || cell_components != 3 || face_components != 3)
        BadArgument(
            "velocity arrays must be n_modes-by-n_host-by-n_node-by-3 for flat TET geometry");
    if (n_rows > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
        n_modes > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the row or mode count exceeds the native integer range");
    auto derivative =
        holder.manager->ConfiguredFieldFunctionalRowsDirectionalDerivative(
            observations, weights, static_cast<int>(n_rows),
            static_cast<int>(n_modes), cell_velocity, face_velocity);
    plhs[0] = RealTensor3Output(
        derivative, n_modes, n_rows,
        static_cast<std::size_t>(holder.manager->ConfiguredNFace()));
}

void ChargeGramConfiguredFieldValuesShapeDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 7, nlhs, 1,
        "values = radia_mex('hacapk.charge_gram."
        "configured_field_values_shape_derivative', handle, observations, "
        "magnetization, magnetization_jacobian, cell_vertex_velocity, "
        "face_vertex_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    std::size_t n_observations = 0, observation_components = 0;
    auto observations = RealMatrix(
        prhs[2], n_observations, observation_components, "observations");
    auto magnetization = RealVector(prhs[3], "magnetization");
    std::size_t n_modes = 0, state_dofs = 0;
    auto magnetization_jacobian = RealMatrix(
        prhs[4], n_modes, state_dofs, "magnetization_jacobian");
    std::size_t cell_modes = 0, n_cells = 0, cell_nodes = 0;
    std::size_t cell_components = 0;
    auto cell_velocity = RealTensor4(
        prhs[5], cell_modes, n_cells, cell_nodes, cell_components,
        "cell_vertex_velocity");
    std::size_t face_modes = 0, n_faces = 0, face_nodes = 0;
    std::size_t face_components = 0;
    auto face_velocity = RealTensor4(
        prhs[6], face_modes, n_faces, face_nodes, face_components,
        "face_vertex_velocity");
    const std::size_t n_face =
        static_cast<std::size_t>(holder.manager->ConfiguredNFace());
    if (n_observations == 0 || observation_components != 3)
        BadArgument("observations must have shape n_observations-by-3");
    if (n_modes == 0 || state_dofs != n_face ||
        magnetization.size() != n_face)
        BadArgument(
            "state arrays must have shape n_face and n_modes-by-n_face");
    if (cell_modes != n_modes || face_modes != n_modes || cell_nodes != 4 ||
        face_nodes != 3 || cell_components != 3 || face_components != 3)
        BadArgument(
            "velocity arrays must be n_modes-by-n_host-by-n_node-by-3 for flat TET geometry");
    if (n_modes > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the mode count exceeds the native integer range");
    auto values = holder.manager->ConfiguredFieldValuesShapeDerivative(
        observations, magnetization, magnetization_jacobian,
        static_cast<int>(n_modes), cell_velocity, face_velocity);
    plhs[0] = RealTensor3Output(
        values, n_modes, n_observations, static_cast<std::size_t>(3));
}

void ChargeGramDirectionalDerivativeContractions(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 7, nlhs, 1,
        "values = radia_mex('hacapk.charge_gram."
        "directional_derivative_contractions', parent, family, cell_velocity, "
        "face_velocity, left, right)");
    ChargeGramHandle& parent = ChargeGram(Handle(prhs[1]));
    const std::string family_name = Text(prhs[2], "family");
    ChargeDerivativeFamily family;
    std::size_t expected_cell_nodes = 0;
    std::size_t expected_face_nodes = 0;
    if (family_name == "hex") {
        family = ChargeDerivativeFamily::Hex;
        expected_cell_nodes = 27;
        expected_face_nodes = 9;
    } else if (family_name == "tet") {
        family = ChargeDerivativeFamily::Tet;
        expected_cell_nodes = 4;
        expected_face_nodes = 3;
    } else if (family_name == "wedge") {
        family = ChargeDerivativeFamily::Wedge;
        expected_cell_nodes = 18;
        expected_face_nodes = 9;
    } else {
        BadArgument("family must be 'hex', 'tet', or 'wedge'");
    }

    std::size_t n_mode = 0, cell_count = 0, cell_nodes = 0;
    std::size_t cell_components = 0, face_modes = 0, face_count = 0;
    std::size_t face_nodes = 0, face_components = 0;
    auto cell_velocity = RealTensor4(prhs[3], n_mode, cell_count, cell_nodes,
                                     cell_components, "cell_velocity");
    auto face_velocity = RealTensor4(prhs[4], face_modes, face_count, face_nodes,
                                     face_components, "face_velocity");
    if (n_mode == 0 || n_mode != face_modes)
        BadArgument("cell_velocity and face_velocity must have the same positive mode count");
    if (cell_nodes != expected_cell_nodes || cell_components != 3)
        BadArgument("cell_velocity has the wrong node count for the selected family");
    if (face_nodes != expected_face_nodes || face_components != 3)
        BadArgument("face_velocity has the wrong node count for the selected family");
    if (n_mode > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the derivative mode count exceeds the native integer range");
    auto left = RealVector(prhs[5], "left");
    auto right = RealVector(prhs[6], "right");
    if (left.size() != static_cast<std::size_t>(parent.n_dof) ||
        right.size() != static_cast<std::size_t>(parent.n_dof))
        BadArgument("left and right must contain one entry per charge degree of freedom");
    const auto finite = [](double value) { return std::isfinite(value); };
    if (!std::all_of(cell_velocity.begin(), cell_velocity.end(), finite) ||
        !std::all_of(face_velocity.begin(), face_velocity.end(), finite) ||
        !std::all_of(left.begin(), left.end(), finite) ||
        !std::all_of(right.begin(), right.end(), finite))
        BadArgument("derivative velocities and contraction vectors must be finite");
    auto values = parent.manager->DirectionalDerivativeContractions(
        family, static_cast<int>(n_mode), cell_velocity, face_velocity,
        left, right);
    if (!std::all_of(values.begin(), values.end(), finite))
        throw std::runtime_error("charge-Gram derivative contractions returned invalid values");
    plhs[0] = RealColumn(values);
}

void ChargeGramDirectionalDerivativeContractionsMany(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 7, nlhs, 1,
        "values = radia_mex('hacapk.charge_gram."
        "directional_derivative_contractions_many', parent, family, "
        "cell_velocity, face_velocity, left, right)");
    ChargeGramHandle& parent = ChargeGram(Handle(prhs[1]));
    const std::string family_name = Text(prhs[2], "family");
    ChargeDerivativeFamily family;
    std::size_t expected_cell_nodes = 0;
    std::size_t expected_face_nodes = 0;
    if (family_name == "hex") {
        family = ChargeDerivativeFamily::Hex;
        expected_cell_nodes = 27;
        expected_face_nodes = 9;
    } else if (family_name == "tet") {
        family = ChargeDerivativeFamily::Tet;
        expected_cell_nodes = 4;
        expected_face_nodes = 3;
    } else if (family_name == "wedge") {
        family = ChargeDerivativeFamily::Wedge;
        expected_cell_nodes = 18;
        expected_face_nodes = 9;
    } else {
        BadArgument("family must be 'hex', 'tet', or 'wedge'");
    }

    std::size_t n_mode = 0, cell_count = 0, cell_nodes = 0;
    std::size_t cell_components = 0, face_modes = 0, face_count = 0;
    std::size_t face_nodes = 0, face_components = 0;
    auto cell_velocity = RealTensor4(prhs[3], n_mode, cell_count, cell_nodes,
                                     cell_components, "cell_velocity");
    auto face_velocity = RealTensor4(prhs[4], face_modes, face_count, face_nodes,
                                     face_components, "face_velocity");
    if (n_mode == 0 || n_mode != face_modes)
        BadArgument("cell_velocity and face_velocity must have the same positive mode count");
    if (cell_nodes != expected_cell_nodes || cell_components != 3)
        BadArgument("cell_velocity has the wrong node count for the selected family");
    if (face_nodes != expected_face_nodes || face_components != 3)
        BadArgument("face_velocity has the wrong node count for the selected family");
    if (n_mode > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the derivative mode count exceeds the native integer range");

    std::size_t n_left = 0, left_size = 0;
    auto left = RealMatrix(prhs[5], n_left, left_size, "left");
    auto right = RealVector(prhs[6], "right");
    if (n_left == 0 || left_size != static_cast<std::size_t>(parent.n_dof) ||
        right.size() != static_cast<std::size_t>(parent.n_dof))
        BadArgument("left must be n_left-by-n_dof and right must contain n_dof entries");
    if (n_left > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the left-vector count exceeds the native integer range");
    const auto finite = [](double value) { return std::isfinite(value); };
    if (!std::all_of(cell_velocity.begin(), cell_velocity.end(), finite) ||
        !std::all_of(face_velocity.begin(), face_velocity.end(), finite) ||
        !std::all_of(left.begin(), left.end(), finite) ||
        !std::all_of(right.begin(), right.end(), finite))
        BadArgument("derivative velocities and contraction vectors must be finite");
    auto values = parent.manager->DirectionalDerivativeContractionsMany(
        family, static_cast<int>(n_mode), static_cast<int>(n_left),
        cell_velocity, face_velocity, left, right);
    if (!std::all_of(values.begin(), values.end(), finite))
        throw std::runtime_error(
            "charge-Gram derivative contractions returned invalid values");
    plhs[0] = RealMatrixOutput(values, n_left, n_mode);
}

std::uint64_t RegisterChargeGramDerivative(
    std::unique_ptr<ChargeGramDerivativeHandle> derivative) {
    if (!derivative->manager)
        BadArgument("charge-Gram derivative construction returned null");
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const std::uint64_t handle = next_handle++;
    charge_gram_derivative_registry.emplace(handle, std::move(derivative));
    mexLock();
    return handle;
}

ChargeGramDerivativeHandle& ChargeGramDerivative(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = charge_gram_derivative_registry.find(handle);
    if (found == charge_gram_derivative_registry.end())
        BadArgument("invalid or stale HACApK charge-Gram derivative handle");
    return *found->second;
}

void ChargeGramDerivativeDestroy(int nl, mxArray**, int nr, const mxArray** in) {
    CheckArity(nr, 2, nl, 0, "hacapk.charge_gram_derivative.destroy requires one handle");
    DestroyRegistered(charge_gram_derivative_registry, Handle(in[1]),
                      "invalid or stale HACApK charge-Gram derivative handle");
}

void ChargeGramDirectionalDerivativeOperatorCreate(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 8, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.directional_derivative_operator', "
        "parent, family, cell_velocity, face_velocity, aca_eps, leaf_size, eta)");
    ChargeGramHandle& parent = ChargeGram(Handle(prhs[1]));
    const std::string family_name = Text(prhs[2], "family");
    ChargeDerivativeFamily family;
    std::size_t expected_cell_nodes = 0;
    std::size_t expected_face_nodes = 0;
    if (family_name == "hex") {
        family = ChargeDerivativeFamily::Hex;
        expected_cell_nodes = 27;
        expected_face_nodes = 9;
    } else if (family_name == "tet") {
        family = ChargeDerivativeFamily::Tet;
        expected_cell_nodes = 4;
        expected_face_nodes = 3;
    } else if (family_name == "wedge") {
        family = ChargeDerivativeFamily::Wedge;
        expected_cell_nodes = 18;
        expected_face_nodes = 9;
    } else {
        BadArgument("family must be 'hex', 'tet', or 'wedge'");
    }
    std::size_t cell_count = 0, cell_nodes = 0, cell_components = 0;
    std::size_t face_count = 0, face_nodes = 0, face_components = 0;
    auto cell_velocity = RealTensor3(
        prhs[3], cell_count, cell_nodes, cell_components, "cell_velocity");
    auto face_velocity = RealTensor3(
        prhs[4], face_count, face_nodes, face_components, "face_velocity");
    if (cell_nodes != expected_cell_nodes || cell_components != 3)
        BadArgument("cell_velocity has the wrong node count for the selected family");
    if (face_nodes != expected_face_nodes || face_components != 3)
        BadArgument("face_velocity has the wrong node count for the selected family");
    const auto finite = [](double value) { return std::isfinite(value); };
    if (!std::all_of(cell_velocity.begin(), cell_velocity.end(), finite) ||
        !std::all_of(face_velocity.begin(), face_velocity.end(), finite))
        BadArgument("charge-Gram velocities must contain finite values");
    RadHACApKParams params;
    const double aca_eps = Scalar(prhs[5], "aca_eps");
    const int leaf_size = IntegerScalar(prhs[6], "leaf_size");
    const double eta = Scalar(prhs[7], "eta");
    if (!(aca_eps > 0.0) || leaf_size <= 0 || !(eta > 0.0))
        BadArgument("aca_eps, leaf_size, and eta must be positive");
    params.aca_eps = aca_eps;
    params.leaf_size = leaf_size;
    params.eta = eta;
    auto holder = std::make_unique<ChargeGramDerivativeHandle>();
    holder->parent = parent.manager;
    holder->manager = parent.manager->BuildDirectionalDerivativeOperator(
        family, cell_velocity, face_velocity, params);
    if (!holder->manager)
        BadArgument("charge-Gram derivative construction returned null");
    holder->n_dof = holder->manager->GetNDOF();
    plhs[0] = Uint64Output(RegisterChargeGramDerivative(std::move(holder)));
}

void ChargeGramDerivativeEntry(int nlhs, mxArray* plhs[], int nrhs,
                               const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "value = radia_mex('hacapk.charge_gram_derivative.entry', handle, i, j)");
    ChargeGramDerivativeHandle& holder = ChargeGramDerivative(Handle(prhs[1]));
    const int i = PositiveInteger(prhs[2], "i");
    const int j = PositiveInteger(prhs[3], "j");
    if (i > holder.n_dof || j > holder.n_dof)
        BadArgument("charge-Gram derivative entry indices are out of range");
    plhs[0] = mxCreateDoubleScalar(
        holder.manager->GetInteractionMatrixElement(i - 1, j - 1));
}

void ChargeGramDerivativeInfo(int nlhs, mxArray* plhs[], int nrhs,
                              const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
        "info = radia_mex('hacapk.charge_gram_derivative.info', handle)");
    ChargeGramDerivativeHandle& holder = ChargeGramDerivative(Handle(prhs[1]));
    const auto& stats = holder.manager->GetStats();
    const char* fields[] = {
        "n_dof", "valid", "n_lowrank", "n_dense", "max_rank", "n_leaves",
        "compression", "build_time", "memory_mb", "dense_memory_mb"};
    plhs[0] = mxCreateStructMatrix(1, 1, 10, fields);
    mxSetField(plhs[0], 0, "n_dof", mxCreateDoubleScalar(holder.n_dof));
    mxSetField(plhs[0], 0, "valid",
               mxCreateLogicalScalar(holder.manager->IsValid()));
    mxSetField(plhs[0], 0, "n_lowrank", mxCreateDoubleScalar(stats.n_lowrank));
    mxSetField(plhs[0], 0, "n_dense", mxCreateDoubleScalar(stats.n_dense));
    mxSetField(plhs[0], 0, "max_rank", mxCreateDoubleScalar(stats.max_rank));
    mxSetField(plhs[0], 0, "n_leaves", mxCreateDoubleScalar(stats.n_leaves));
    mxSetField(plhs[0], 0, "compression", mxCreateDoubleScalar(stats.compression));
    mxSetField(plhs[0], 0, "build_time", mxCreateDoubleScalar(stats.build_time));
    mxSetField(plhs[0], 0, "memory_mb", mxCreateDoubleScalar(stats.memory_mb));
    mxSetField(plhs[0], 0, "dense_memory_mb",
               mxCreateDoubleScalar(stats.dense_memory_mb));
}

void ChargeGramDerivativeMatVecSym(int nlhs, mxArray* plhs[], int nrhs,
                                   const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
        "y = radia_mex('hacapk.charge_gram_derivative.matvec_sym', handle, x)");
    ChargeGramDerivativeHandle& holder = ChargeGramDerivative(Handle(prhs[1]));
    const auto x = RealVector(prhs[2], "x");
    if (x.size() != static_cast<std::size_t>(holder.n_dof))
        BadArgument("x must have one entry per charge degree of freedom");
    std::vector<double> y(static_cast<std::size_t>(holder.n_dof));
    holder.manager->MatVecSym(x, y);
    plhs[0] = RealColumn(y);
}
