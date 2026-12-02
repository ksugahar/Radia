std::uint64_t RegisterStateSpace(std::unique_ptr<NativeStateSpaceHandle> state_space) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const auto handle = next_handle++;
    state_space_registry.emplace(handle, std::move(state_space));
    mexLock();
    return handle;
}

NativeStateSpaceHandle& StateSpace(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = state_space_registry.find(handle);
    if (found == state_space_registry.end())
        BadArgument("invalid or stale Simulink state-space handle");
    return *found->second;
}

void SimulinkStateSpaceDestroy(int nl, mxArray**, int nr, const mxArray** in) {
    CheckArity(nr, 2, nl, 0, "simulink.state_space.destroy requires one handle");
    DestroyRegistered(state_space_registry, Handle(in[1]),
                      "invalid or stale Simulink state-space handle");
}

bool AllFinite(const std::vector<double>& values) {
    return std::all_of(values.begin(), values.end(),
                       [](double value) { return std::isfinite(value); });
}

StateSpaceEvaluation ReadStateSpaceEvaluation(
    const NativeStateSpaceHandle& holder, int nrhs, const mxArray* prhs[]) {
    const bool family =
        holder.kind == NativeStateSpaceHandle::Kind::PeriodicAngleFamily;
    if ((family && nrhs != 4) || (!family && nrhs != 3))
        BadArgument(family
                        ? "periodic angle-family evaluation requires coordinate and u"
                        : "static state-space evaluation requires only u");
    const double coordinate = family ? Scalar(prhs[2], "coordinate") : 0.0;
    auto input = RealVector(prhs[family ? 3 : 2], "u");
    if (input.size() != holder.input_size)
        BadArgument("u must contain exactly the state-space input dimension");
    if (!AllFinite(input))
        BadArgument("u must contain finite values");
    StateSpaceEvaluation evaluation;
    evaluation.input = std::move(input);
    if (family)
        evaluation.interpolation =
            StateSpaceFamilyInterpolation(holder, coordinate);
    return evaluation;
}

void SimulinkStateSpaceCreate(int nlhs, mxArray* plhs[], int nrhs,
                              const mxArray* prhs[]) {
    if (nlhs != 1 || (nrhs != 6 && nrhs != 11))
        BadArgument(
            "usage: h = radia_mex('simulink.state_space.create', A, B, C, D, x0) "
            "or h = radia_mex('simulink.state_space.create', grid, period, "
            "A_family, B_family, C_family, D_family, Q_family, R_family, "
            "S_family, x0)");

    if (nrhs == 11) {
        const auto grid = RealVector(prhs[1], "grid");
        const double period = Scalar(prhs[2], "period");
        std::size_t a_rows = 0, a_cols = 0, a_snapshots = 0;
        std::size_t b_rows = 0, b_cols = 0, b_snapshots = 0;
        std::size_t c_rows = 0, c_cols = 0, c_snapshots = 0;
        std::size_t d_rows = 0, d_cols = 0, d_snapshots = 0;
        std::size_t q_rows = 0, q_cols = 0, q_snapshots = 0;
        std::size_t r_rows = 0, r_cols = 0, r_snapshots = 0;
        std::size_t s_rows = 0, s_cols = 0, s_snapshots = 0;
        auto A = RealTensor3(prhs[3], a_rows, a_cols, a_snapshots, "A_family");
        auto B = RealTensor3(prhs[4], b_rows, b_cols, b_snapshots, "B_family");
        auto C = RealTensor3(prhs[5], c_rows, c_cols, c_snapshots, "C_family");
        auto D = RealTensor3(prhs[6], d_rows, d_cols, d_snapshots, "D_family");
        auto Q = RealTensor3(prhs[7], q_rows, q_cols, q_snapshots, "Q_family");
        auto R = RealTensor3(prhs[8], r_rows, r_cols, r_snapshots, "R_family");
        auto S = RealTensor3(prhs[9], s_rows, s_cols, s_snapshots, "S_family");
        auto initial = RealVector(prhs[10], "x0");
        const std::size_t snapshots = grid.size();
        if (snapshots < 2)
            BadArgument("grid must contain at least two periodic snapshots");
        if (!std::isfinite(period) || period <= 0.0)
            BadArgument("period must be finite and positive");
        if (!AllFinite(grid) ||
            !std::is_sorted(grid.begin(), grid.end(), std::less<double>()) ||
            std::adjacent_find(grid.begin(), grid.end()) != grid.end())
            BadArgument("grid must be finite and strictly increasing");
        if (grid.back() - grid.front() >= period)
            BadArgument("period must exceed the span of the non-repeated grid");
        if (a_rows == 0 || a_rows != a_cols)
            BadArgument("A_family must contain non-empty square matrices");
        if (b_rows != a_rows || c_cols != a_rows ||
            d_rows != c_rows || d_cols != b_cols)
            BadArgument("A/B/C/D family dimensions are inconsistent");
        if (q_rows != a_rows || q_cols != a_rows ||
            r_rows != a_rows || r_cols != b_cols ||
            s_rows != b_cols || s_cols != b_cols)
            BadArgument("Q/R/S torque-family dimensions are inconsistent");
        if (a_snapshots != snapshots || b_snapshots != snapshots ||
            c_snapshots != snapshots || d_snapshots != snapshots ||
            q_snapshots != snapshots || r_snapshots != snapshots ||
            s_snapshots != snapshots)
            BadArgument("every family tensor must have one page per grid snapshot");
        if (initial.size() != a_rows)
            BadArgument("x0 must contain exactly the family state dimension");
        if (!AllFinite(A) || !AllFinite(B) || !AllFinite(C) || !AllFinite(D) ||
            !AllFinite(Q) || !AllFinite(R) || !AllFinite(S) || !AllFinite(initial))
            BadArgument("angle-family tensors and x0 must contain finite values");

        const auto tensor_value = [snapshots](const std::vector<double>& values,
                                               std::size_t cols,
                                               std::size_t row,
                                               std::size_t col,
                                               std::size_t snapshot) {
            return values[(row * cols + col) * snapshots + snapshot];
        };
        for (std::size_t snapshot = 0; snapshot < snapshots; ++snapshot) {
            for (std::size_t row = 0; row < q_rows; ++row)
                for (std::size_t col = row + 1; col < q_cols; ++col) {
                    const double left = tensor_value(Q, q_cols, row, col, snapshot);
                    const double right = tensor_value(Q, q_cols, col, row, snapshot);
                    if (std::abs(left - right) >
                        1e-12 * std::max({1.0, std::abs(left), std::abs(right)}))
                        BadArgument("each Q_family page must be symmetric");
                }
            for (std::size_t row = 0; row < s_rows; ++row)
                for (std::size_t col = row + 1; col < s_cols; ++col) {
                    const double left = tensor_value(S, s_cols, row, col, snapshot);
                    const double right = tensor_value(S, s_cols, col, row, snapshot);
                    if (std::abs(left - right) >
                        1e-12 * std::max({1.0, std::abs(left), std::abs(right)}))
                        BadArgument("each S_family page must be symmetric");
                }
        }

        auto holder = std::make_unique<NativeStateSpaceHandle>();
        holder->kind = NativeStateSpaceHandle::Kind::PeriodicAngleFamily;
        holder->state_size = a_rows;
        holder->input_size = b_cols;
        holder->linear_output_size = c_rows;
        holder->output_size = c_rows + 1;
        holder->snapshot_count = snapshots;
        holder->period = period;
        holder->grid = grid;
        holder->A = std::move(A);
        holder->B = std::move(B);
        holder->C = std::move(C);
        holder->D = std::move(D);
        holder->Q = std::move(Q);
        holder->R = std::move(R);
        holder->S = std::move(S);
        holder->initial_state = std::move(initial);
        holder->state = holder->initial_state;
        plhs[0] = Uint64Output(RegisterStateSpace(std::move(holder)));
        return;
    }

    std::size_t a_rows = 0;
    std::size_t a_cols = 0;
    std::size_t b_rows = 0;
    std::size_t b_cols = 0;
    std::size_t c_rows = 0;
    std::size_t c_cols = 0;
    std::size_t d_rows = 0;
    std::size_t d_cols = 0;
    auto A = RealMatrix(prhs[1], a_rows, a_cols, "A");
    auto B = RealMatrix(prhs[2], b_rows, b_cols, "B");
    auto C = RealMatrix(prhs[3], c_rows, c_cols, "C");
    auto D = RealMatrix(prhs[4], d_rows, d_cols, "D");
    auto initial = RealVector(prhs[5], "x0");
    if (a_rows == 0 || a_rows != a_cols)
        BadArgument("A must be a non-empty square matrix");
    if (b_rows != a_rows)
        BadArgument("B row count must equal the A state dimension");
    if (c_cols != a_rows)
        BadArgument("C column count must equal the A state dimension");
    if (d_rows != c_rows || d_cols != b_cols)
        BadArgument("D must have shape [size(C,1), size(B,2)]");
    if (initial.size() != a_rows)
        BadArgument("x0 must contain exactly the A state dimension");
    if (!AllFinite(A) || !AllFinite(B) || !AllFinite(C) || !AllFinite(D) ||
        !AllFinite(initial))
        BadArgument("state-space matrices and x0 must contain finite values");

    auto holder = std::make_unique<NativeStateSpaceHandle>();
    holder->state_size = a_rows;
    holder->input_size = b_cols;
    holder->output_size = c_rows;
    holder->linear_output_size = c_rows;
    holder->A = std::move(A);
    holder->B = std::move(B);
    holder->C = std::move(C);
    holder->D = std::move(D);
    holder->initial_state = std::move(initial);
    holder->state = holder->initial_state;
    plhs[0] = Uint64Output(RegisterStateSpace(std::move(holder)));
}

void SimulinkStateSpaceInfo(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('simulink.state_space.info', handle)");
    const auto& holder = StateSpace(Handle(prhs[1]));
    const char* fields[] = {"model_kind", "state_size", "input_size",
                            "output_size", "linear_output_size",
                            "snapshot_count", "period", "step_count",
                            "last_coordinate"};
    plhs[0] = mxCreateStructMatrix(1, 1, 9, fields);
    mxSetField(
        plhs[0], 0, "model_kind",
        mxCreateString(holder.kind == NativeStateSpaceHandle::Kind::Static
                           ? "static"
                           : "periodic_angle_family"));
    mxSetField(plhs[0], 0, "state_size",
               mxCreateDoubleScalar(static_cast<double>(holder.state_size)));
    mxSetField(plhs[0], 0, "input_size",
               mxCreateDoubleScalar(static_cast<double>(holder.input_size)));
    mxSetField(plhs[0], 0, "output_size",
               mxCreateDoubleScalar(static_cast<double>(holder.output_size)));
    mxSetField(plhs[0], 0, "linear_output_size",
               mxCreateDoubleScalar(static_cast<double>(holder.linear_output_size)));
    mxSetField(plhs[0], 0, "snapshot_count",
               mxCreateDoubleScalar(static_cast<double>(holder.snapshot_count)));
    mxSetField(plhs[0], 0, "period", mxCreateDoubleScalar(holder.period));
    mxSetField(plhs[0], 0, "step_count",
               mxCreateDoubleScalar(static_cast<double>(holder.step_count)));
    mxSetField(plhs[0], 0, "last_coordinate",
               mxCreateDoubleScalar(holder.last_coordinate));
}

void SimulinkStateSpaceOutput(int nlhs, mxArray* plhs[], int nrhs,
                              const mxArray* prhs[]) {
    if (nlhs != 1 || (nrhs != 3 && nrhs != 4))
        BadArgument(
            "usage: y = radia_mex('simulink.state_space.output', handle, u) "
            "or y_tau = radia_mex('simulink.state_space.output', handle, "
            "coordinate, u)");
    const auto& holder = StateSpace(Handle(prhs[1]));
    const auto evaluation = ReadStateSpaceEvaluation(holder, nrhs, prhs);
    plhs[0] = RealColumn(StateSpaceOutput(holder, evaluation));
}

void SimulinkStateSpaceUpdate(int nlhs, mxArray*[], int nrhs,
                              const mxArray* prhs[]) {
    if (nlhs != 0 || (nrhs != 3 && nrhs != 4))
        BadArgument(
            "usage: radia_mex('simulink.state_space.update', handle, u) "
            "or radia_mex('simulink.state_space.update', handle, coordinate, u)");
    auto& holder = StateSpace(Handle(prhs[1]));
    const auto evaluation = ReadStateSpaceEvaluation(holder, nrhs, prhs);
    StateSpaceUpdate(holder, evaluation);
}

void SimulinkStateSpaceStep(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    if (nlhs != 1 || (nrhs != 3 && nrhs != 4))
        BadArgument(
            "usage: y = radia_mex('simulink.state_space.step', handle, u) "
            "or y_tau = radia_mex('simulink.state_space.step', handle, "
            "coordinate, u)");
    auto& holder = StateSpace(Handle(prhs[1]));
    const auto evaluation = ReadStateSpaceEvaluation(holder, nrhs, prhs);
    auto output = StateSpaceOutput(holder, evaluation);
    StateSpaceUpdate(holder, evaluation);
    plhs[0] = RealColumn(output);
}

void SimulinkStateSpaceSnapshot(int nlhs, mxArray* plhs[], int nrhs,
                                const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "snapshot = radia_mex('simulink.state_space.snapshot', handle)");
    const auto& holder = StateSpace(Handle(prhs[1]));
    const char* fields[] = {
        "schema", "model_kind", "state", "step_count", "last_coordinate"
    };
    plhs[0] = mxCreateStructMatrix(1, 1, 5, fields);
    mxSetField(plhs[0], 0, "schema",
               mxCreateString("radia.simulink.native-state-space-snapshot.v1"));
    mxSetField(
        plhs[0], 0, "model_kind",
        mxCreateString(holder.kind == NativeStateSpaceHandle::Kind::Static
                           ? "static"
                           : "periodic_angle_family"));
    mxSetField(plhs[0], 0, "state", RealColumn(holder.state));
    mxSetField(plhs[0], 0, "step_count",
               mxCreateDoubleScalar(static_cast<double>(holder.step_count)));
    mxSetField(plhs[0], 0, "last_coordinate",
               mxCreateDoubleScalar(holder.last_coordinate));
}

void SimulinkStateSpaceRestore(int nlhs, mxArray*[], int nrhs,
                               const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
               "radia_mex('simulink.state_space.restore', handle, snapshot)");
    auto& holder = StateSpace(Handle(prhs[1]));
    const mxArray* snapshot = prhs[2];
    if (!mxIsStruct(snapshot) || mxGetNumberOfElements(snapshot) != 1)
        BadArgument("snapshot must be a scalar struct returned by snapshot");
    const auto field = [&](const char* name) {
        const mxArray* value = mxGetField(snapshot, 0, name);
        if (value == nullptr)
            BadArgument(std::string("snapshot is missing ") + name);
        return value;
    };
    if (Text(field("schema"), "snapshot.schema") !=
        "radia.simulink.native-state-space-snapshot.v1")
        BadArgument("snapshot schema is not supported");
    const std::string expected_kind =
        holder.kind == NativeStateSpaceHandle::Kind::Static
            ? "static"
            : "periodic_angle_family";
    if (Text(field("model_kind"), "snapshot.model_kind") != expected_kind)
        BadArgument("snapshot model kind does not match the native handle");
    auto state = RealVector(field("state"), "snapshot.state");
    if (state.size() != holder.state_size || !AllFinite(state))
        BadArgument("snapshot.state has invalid dimensions or values");
    const double raw_step = Scalar(field("step_count"), "snapshot.step_count");
    constexpr double max_exact_integer = 9007199254740991.0;
    if (raw_step < 0.0 || raw_step != std::floor(raw_step) ||
        raw_step > max_exact_integer)
        BadArgument("snapshot.step_count must be a nonnegative exact integer");
    const mxArray* coordinate_value = field("last_coordinate");
    if (!mxIsDouble(coordinate_value) || mxIsComplex(coordinate_value) ||
        mxGetNumberOfElements(coordinate_value) != 1)
        BadArgument("snapshot.last_coordinate must be a real double scalar");
    const double last_coordinate = mxGetScalar(coordinate_value);
    if (!std::isfinite(last_coordinate) && !std::isnan(last_coordinate))
        BadArgument("snapshot.last_coordinate must be finite or NaN");
    if (holder.kind == NativeStateSpaceHandle::Kind::Static &&
        !std::isnan(last_coordinate))
        BadArgument("a static state-space snapshot must use NaN last_coordinate");
    holder.state = std::move(state);
    holder.step_count = static_cast<std::size_t>(raw_step);
    holder.last_coordinate = last_coordinate;
}

void SimulinkStateSpaceReset(int nlhs, mxArray* plhs[], int nrhs,
                             const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 0,
               "radia_mex('simulink.state_space.reset', handle)");
    auto& holder = StateSpace(Handle(prhs[1]));
    holder.state = holder.initial_state;
    holder.step_count = 0;
    holder.last_coordinate = std::numeric_limits<double>::quiet_NaN();
}
