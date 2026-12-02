enum class EnergyOperation { Forward, Commit, StoredEnergy };

std::uint64_t RegisterEnergy(std::unique_ptr<EnergyStopMaterial> material) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const auto handle = next_handle++;
    energy_registry.emplace(handle, std::move(material));
    mexLock();
    return handle;
}

const EnergyStopMaterial& Energy(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = energy_registry.find(handle);
    if (found == energy_registry.end())
        BadArgument("invalid or stale energy-stop material handle");
    return *found->second;
}

void EnergyDestroy(int nlhs, mxArray**, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 0, "radia_mex('energy_stop.destroy', handle)");
    DestroyRegistered(energy_registry, Handle(in[1]), "invalid or stale energy-stop material handle");
}

void EnergyCreate(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 8, nlhs, 1,
        "h = radia_mex('energy_stop.create', eta, table_r, table_g, offsets, gamma, alpha, b_max)");
    auto material = std::make_unique<EnergyStopMaterial>(
        RealVector(prhs[1], "eta"), RealVector(prhs[2], "table_r"),
        RealVector(prhs[3], "table_g"), IntegerVector(prhs[4], "offsets"),
        RealVector(prhs[5], "gamma"), Scalar(prhs[6], "alpha"),
        Scalar(prhs[7], "b_max"));
    plhs[0] = Uint64Output(RegisterEnergy(std::move(material)));
}

void EnergyInfo(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1, "info = radia_mex('energy_stop.info', handle)");
    const EnergyStopMaterial& material = Energy(Handle(prhs[1]));
    const char* fields[] = {"alpha", "b_max", "nu_bound", "branch_count",
                            "state_size", "eta", "gamma"};
    plhs[0] = mxCreateStructMatrix(1, 1, 7, fields);
    mxSetField(plhs[0], 0, "alpha", mxCreateDoubleScalar(material.Alpha()));
    mxSetField(plhs[0], 0, "b_max", mxCreateDoubleScalar(material.BMax()));
    mxSetField(plhs[0], 0, "nu_bound", mxCreateDoubleScalar(material.NuBound()));
    mxSetField(plhs[0], 0, "branch_count",
               mxCreateDoubleScalar(static_cast<double>(material.BranchCount())));
    mxSetField(plhs[0], 0, "state_size",
               mxCreateDoubleScalar(static_cast<double>(material.StateSize())));
    mxSetField(plhs[0], 0, "eta", RealRow(material.Eta()));
    mxSetField(plhs[0], 0, "gamma", RealRow(material.Gamma()));
}

void EnergyState0(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1, "state = radia_mex('energy_stop.state0', handle)");
    const EnergyStopMaterial& material = Energy(Handle(prhs[1]));
    plhs[0] = mxCreateDoubleMatrix(1, material.StateSize(), mxREAL);
    material.State0(mxGetDoubles(plhs[0]));
}

void EnergyBatch(EnergyOperation operation, int nlhs, mxArray* plhs[], int nrhs,
                 const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "out = radia_mex('energy_stop.<forward|commit|stored_energy>', handle, B, states)");
    const EnergyStopMaterial& material = Energy(Handle(prhs[1]));
    std::size_t b_rows = 0, b_cols = 0, s_rows = 0, s_cols = 0;
    const auto b = RealMatrix(prhs[2], b_rows, b_cols, "B");
    const auto states = RealMatrix(prhs[3], s_rows, s_cols, "states");
    if (b_cols != 3)
        BadArgument("B must have shape count-by-3");
    if (s_rows != b_rows || s_cols != material.StateSize())
        BadArgument("states must have shape count-by-state_size");
    if (b_rows > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("batch is too large");
    const int count = static_cast<int>(b_rows);
    if (operation == EnergyOperation::Forward) {
        std::vector<double> result(b_rows * 3);
        material.ForwardBatch(b.data(), states.data(), count, result.data());
        plhs[0] = RealMatrixOutput(result, b_rows, 3);
    } else if (operation == EnergyOperation::Commit) {
        std::vector<double> result(b_rows * material.StateSize());
        material.CommitBatch(b.data(), states.data(), count, result.data());
        plhs[0] = RealMatrixOutput(result, b_rows, material.StateSize());
    } else {
        plhs[0] = mxCreateDoubleMatrix(b_rows, 1, mxREAL);
        material.StoredEnergyBatch(b.data(), states.data(), count, mxGetDoubles(plhs[0]));
    }
}
