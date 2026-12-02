rad_hdiv::FieldEvaluatorOptions FieldOptions(int nrhs, const mxArray* prhs[],
                                             int first_option, const char* usage) {
    const int count = nrhs - first_option;
    if (count != 0 && count != 6) BadArgument(std::string("usage: ") + usage);
    rad_hdiv::FieldEvaluatorOptions options;
    if (count == 6) {
        options.leaf_size = PositiveInteger(prhs[first_option], "leaf_size");
        options.theta = Scalar(prhs[first_option + 1], "theta");
        options.tree_min_sources = static_cast<std::size_t>(
            NonnegativeLong(prhs[first_option + 2], "tree_min_sources"));
        options.auto_min_work = static_cast<std::size_t>(
            NonnegativeLong(prhs[first_option + 3], "auto_min_work"));
        options.tree_relative_tolerance = Scalar(
            prhs[first_option + 4], "tree_relative_tolerance");
        options.probe_count = NonnegativeInteger(prhs[first_option + 5], "probe_count");
    }
    return options;
}

std::uint64_t RegisterField(std::shared_ptr<HDivFieldEvaluator> evaluator) {
    if (!evaluator) BadArgument("field evaluator construction returned null");
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const std::uint64_t handle = next_handle++;
    field_registry.emplace(handle, std::move(evaluator));
    mexLock();
    return handle;
}

std::shared_ptr<HDivFieldEvaluator> Field(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = field_registry.find(handle);
    if (found == field_registry.end())
        BadArgument("invalid or stale HDiv field evaluator handle");
    return found->second;
}

void DestroyField(std::uint64_t handle) {
    DestroyRegistered(field_registry, handle,
                      "invalid or stale HDiv field evaluator handle");
}

std::uint64_t RegisterPlanar(std::shared_ptr<PlanarFieldEvaluator> evaluator) {
    if (!evaluator) BadArgument("planar field evaluator construction returned null");
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const std::uint64_t handle = next_handle++;
    planar_registry.emplace(handle, std::move(evaluator));
    mexLock();
    return handle;
}

std::shared_ptr<PlanarFieldEvaluator> Planar(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = planar_registry.find(handle);
    if (found == planar_registry.end())
        BadArgument("invalid or stale planar field evaluator handle");
    return found->second;
}

void DestroyPlanar(std::uint64_t handle) {
    DestroyRegistered(planar_registry, handle,
                      "invalid or stale planar field evaluator handle");
}

void ChargeGramCreateFieldEvaluator(int nlhs, mxArray* plhs[], int nrhs,
                                    const mxArray* prhs[]) {
    if (nlhs != 1 || (nrhs != 3 && nrhs != 9))
        BadArgument("usage: handle = radia_mex('hacapk.charge_gram.create_field_evaluator', handle, magnetization [, leaf_size, theta, tree_min_sources, auto_min_work, tree_relative_tolerance, probe_count])");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    auto magnetization = RealVector(prhs[2], "magnetization");
    const auto options = FieldOptions(nrhs, prhs, 3,
        "handle = radia_mex('hacapk.charge_gram.create_field_evaluator', handle, magnetization [, options])");
    plhs[0] = Uint64Output(RegisterField(
        holder.manager->CreateConfiguredFieldEvaluator(magnetization, options)));
}

void HDivFieldFromTet(int nlhs, mxArray* plhs[], int nrhs,
                      const mxArray* prhs[]) {
    if (nlhs != 1 && nlhs != 2)
        BadArgument("usage: handle = radia_mex('hdiv.field_evaluator.from_tet', volume, surface, image_masks, image_signs [, options])");
    if (nrhs != 5 && nrhs != 11)
        BadArgument("usage: handle = radia_mex('hdiv.field_evaluator.from_tet', volume, surface, image_masks, image_signs [, leaf_size, theta, tree_min_sources, auto_min_work, tree_relative_tolerance, probe_count])");
    std::size_t volume_rows = 0, volume_cols = 0;
    std::size_t surface_rows = 0, surface_cols = 0;
    auto volume = RealMatrix(prhs[1], volume_rows, volume_cols, "volume");
    auto surface = RealMatrix(prhs[2], surface_rows, surface_cols, "surface");
    if (volume_cols != 16 || surface_cols != 22 || !AllFinite(volume) || !AllFinite(surface))
        BadArgument("volume must be N-by-16 and surface must be M-by-22");
    auto image_masks = IntegerVector(prhs[3], "image_masks");
    auto image_signs = RealVector(prhs[4], "image_signs");
    const auto options = FieldOptions(nrhs, prhs, 5,
        "handle = radia_mex('hdiv.field_evaluator.from_tet', volume, surface, image_masks, image_signs [, options])");
    auto evaluator = HDivFieldEvaluator::FromTet(
        std::move(volume), std::move(surface), std::move(image_masks),
        std::move(image_signs), options);
    plhs[0] = Uint64Output(RegisterField(std::move(evaluator)));
    if (nlhs == 2) {
        const char* fields[] = {"volume_count", "surface_count"};
        plhs[1] = mxCreateStructMatrix(1, 1, 2, fields);
        mxSetField(plhs[1], 0, "volume_count", mxCreateDoubleScalar(volume_rows));
        mxSetField(plhs[1], 0, "surface_count", mxCreateDoubleScalar(surface_rows));
    }
}

void HDivFieldFromCurvedTet(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    if (nlhs != 1 || (nrhs != 7 && nrhs != 13))
        BadArgument("usage: handle = radia_mex('hdiv.field_evaluator.from_curved_tet', volume, surface, gauss_points, gauss_weights, image_masks, image_signs [, options])");
    std::size_t volume_rows = 0, volume_cols = 0;
    std::size_t surface_rows = 0, surface_cols = 0;
    auto volume = RealMatrix(prhs[1], volume_rows, volume_cols, "volume");
    auto surface = RealMatrix(prhs[2], surface_rows, surface_cols, "surface");
    if (volume_cols != 34 || surface_cols != 24 || !AllFinite(volume) || !AllFinite(surface))
        BadArgument("curved volume must be N-by-34 and curved surface must be M-by-24");
    auto gauss_points = RealVector(prhs[3], "gauss_points");
    auto gauss_weights = RealVector(prhs[4], "gauss_weights");
    if (gauss_points.empty() || gauss_points.size() != gauss_weights.size() || !AllFinite(gauss_points) || !AllFinite(gauss_weights))
        BadArgument("gauss_points and gauss_weights must be nonempty and have equal lengths");
    auto options = FieldOptions(nrhs, prhs, 7,
        "handle = radia_mex('hdiv.field_evaluator.from_curved_tet', volume, surface, gauss_points, gauss_weights, image_masks, image_signs [, options])");
    plhs[0] = Uint64Output(RegisterField(HDivFieldEvaluator::FromCurvedTet(
        std::move(volume), std::move(surface), std::move(gauss_points),
        std::move(gauss_weights), IntegerVector(prhs[5], "image_masks"),
        RealVector(prhs[6], "image_signs"), options)));
}

void PlanarFieldCreate(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    CheckArity(nrhs, 5, nlhs, 1,
               "handle = radia_mex('hdiv.planar_evaluator.create', positions, strengths, image_masks, image_signs)");
    std::size_t rows = 0, cols = 0;
    auto positions = RealMatrix(prhs[1], rows, cols, "positions");
    auto strengths = RealVector(prhs[2], "strengths");
    if (cols != 2 || strengths.size() != rows || !AllFinite(positions) || !AllFinite(strengths))
        BadArgument("positions must be N-by-2 with one strength per row");
    auto image_masks = IntegerVector(prhs[3], "image_masks");
    auto image_signs = RealVector(prhs[4], "image_signs");
    if (image_masks.size() != image_signs.size() || !AllFinite(image_signs))
        BadArgument("image_masks and image_signs must have equal lengths");
    plhs[0] = Uint64Output(RegisterPlanar(std::make_shared<PlanarFieldEvaluator>(
        std::move(positions), std::move(strengths), std::move(image_masks),
        std::move(image_signs))));
}
