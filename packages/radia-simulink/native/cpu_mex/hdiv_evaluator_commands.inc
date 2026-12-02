void HDivFieldFromCloud(int nlhs, mxArray* plhs[], int nrhs,
                        const mxArray* prhs[]) {
    if (nlhs != 1 || (nrhs != 5 && nrhs != 11))
        BadArgument("usage: handle = radia_mex('hdiv.field_evaluator.from_cloud', xyz, strength, image_masks, image_signs [, leaf_size, theta, tree_min_sources, auto_min_work, tree_relative_tolerance, probe_count])");
    std::size_t rows = 0, cols = 0;
    auto xyz = RealMatrix(prhs[1], rows, cols, "xyz");
    if (cols != 3)
        BadArgument("xyz must be N-by-3");
    auto strength = RealVector(prhs[2], "strength");
    if (strength.size() != rows || !AllFinite(xyz) || !AllFinite(strength))
        BadArgument("strength must have one entry per xyz row");
    const auto options = FieldOptions(nrhs, prhs, 5,
        "handle = radia_mex('hdiv.field_evaluator.from_cloud', xyz, strength, image_masks, image_signs [, options])");
    plhs[0] = Uint64Output(RegisterField(HDivFieldEvaluator::FromCloud(
        std::move(xyz), std::move(strength), IntegerVector(prhs[3], "image_masks"),
        RealVector(prhs[4], "image_signs"), options)));
}

void AffineCellSelfEnergyShapeDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "result = radia_mex('hdiv.affine_cell_self_energy_shape_derivative', "
        "cell_type, nodes, velocities)");
    const std::string cell_type = Text(prhs[1], "cell_type");
    const int kind = cell_type == "tet" ? 0 :
                     cell_type == "hex" ? 1 :
                     cell_type == "wedge" ? 2 : -1;
    if (kind < 0)
        BadArgument("cell_type must be 'tet', 'hex', or 'wedge'");
    const std::size_t node_count = kind == 0 ? 4u : (kind == 1 ? 8u : 6u);

    std::size_t node_rows = 0, node_cols = 0;
    auto nodes = RealMatrix(prhs[2], node_rows, node_cols, "nodes");
    if (node_rows != node_count || node_cols != 3)
        BadArgument("nodes must have shape element_nodes-by-3");

    std::size_t mode_count = 0, velocity_nodes = 0, components = 0;
    const auto velocities = RealTensor3(prhs[3], mode_count, velocity_nodes, components, "velocities");
    if (mode_count == 0 || mode_count > INT_MAX || velocity_nodes != node_count || components != 3
        || !AllFinite(nodes) || !AllFinite(velocities))
        BadArgument("nodes and velocities must be finite, with velocities shaped modes-by-nodes-by-3");

    const auto result = rad_hdiv::AffineCellSelfEnergyShapeDerivative(
        kind, nodes, velocities, static_cast<int>(mode_count));
    if (result.size() != mode_count + 1)
        throw std::runtime_error(
            "affine self-energy derivative returned an invalid result size");
    const char* fields[] = {"value", "derivative"};
    plhs[0] = mxCreateStructMatrix(1, 1, 2, fields);
    mxSetField(plhs[0], 0, "value", mxCreateDoubleScalar(result[0]));
    auto* derivative = mxCreateDoubleMatrix(mode_count, 1, mxREAL);
    std::copy(result.begin() + 1, result.end(), mxGetDoubles(derivative));
    mxSetField(plhs[0], 0, "derivative", derivative);
}

void ChargeGramCreatePlanarFieldEvaluator(int nlhs, mxArray* plhs[], int nrhs,
                                          const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
               "handle = radia_mex('hacapk.charge_gram.create_planar_field_evaluator', handle, magnetization)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    auto magnetization = RealVector(prhs[2], "magnetization");
    plhs[0] = Uint64Output(RegisterPlanar(
        holder.manager->CreateConfiguredPlanarFieldEvaluator(magnetization)));
}

void HDivFieldAsCoefficient(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    if ((nrhs != 2 && nrhs != 3) || nlhs != 1)
        BadArgument(
            "handle = radia_mex('hdiv.field_evaluator.as_coefficient', "
            "evaluator_handle [, algorithm])");
    const auto evaluator = Field(Handle(prhs[1]));
    const std::string algorithm =
        nrhs == 3 ? Text(prhs[2], "algorithm") : "direct";
    auto coefficient =
        std::make_shared<radia::ngsolve_bridge::HDivFieldCoefficient>(
            evaluator, algorithm);
    plhs[0] = Uint64Output(RegisterCoefficient(std::move(coefficient)));
}

void HDivFieldCandidateAlgorithm(int nlhs, mxArray* plhs[], int nrhs,
                                 const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
               "algorithm = radia_mex('hdiv.field_evaluator.candidate_algorithm', handle, n_observations)");
    const auto evaluator = Field(Handle(prhs[1]));
    plhs[0] = TextOutput(HDivFieldEvaluator::AlgorithmName(
        evaluator->AlgorithmFor(static_cast<std::size_t>(NonnegativeLong(
            prhs[2], "n_observations")))));
}

void HDivFieldDestroy(int nlhs, mxArray* plhs[], int nrhs,
                      const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 0,
               "radia_mex('hdiv.field_evaluator.destroy', handle)");
    DestroyField(Handle(prhs[1]));
}

void HDivFieldField(int nlhs, mxArray* plhs[], int nrhs,
                    const mxArray* prhs[]) {
    if ((nrhs != 3 && nrhs != 4) || nlhs != 1)
        BadArgument("usage: value = radia_mex('hdiv.field_evaluator.field', handle, observations [, algorithm])");
    const auto evaluator = Field(Handle(prhs[1]));
    std::size_t rows = 0, cols = 0;
    auto observations = RealMatrix(prhs[2], rows, cols, "observations");
    if (cols != 3) BadArgument("observations must be N-by-3");
    const auto algorithm = nrhs == 4
        ? HDivFieldEvaluator::ParseAlgorithm(Text(prhs[3], "algorithm"))
        : HDivFieldEvaluator::Algorithm::Auto;
    std::vector<double> output(rows * 3, 0.0);
    evaluator->Evaluate(observations.data(), rows, output.data(), algorithm);
    plhs[0] = RealMatrixOutput(output, rows, 3);
}

void HDivFieldGradient(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
        "gradient = radia_mex('hdiv.field_evaluator.field_gradient', "
        "handle, observations)");
    const auto evaluator = Field(Handle(prhs[1]));
    std::size_t rows = 0, cols = 0;
    auto observations = RealMatrix(prhs[2], rows, cols, "observations");
    if (cols != 3) BadArgument("observations must be N-by-3");
    std::vector<double> gradient(rows * 9, 0.0);
    evaluator->EvaluateGradient(observations.data(), rows, gradient.data());
    plhs[0] = RealTensor3Output(gradient, rows, 3, 3);
}

void HDivFieldLastAlgorithm(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "algorithm = radia_mex('hdiv.field_evaluator.last_algorithm', handle)");
    const auto evaluator = Field(Handle(prhs[1]));
    plhs[0] = TextOutput(HDivFieldEvaluator::AlgorithmName(evaluator->LastAlgorithm()));
}

void HDivFieldStats(int nlhs, mxArray* plhs[], int nrhs,
                    const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "stats = radia_mex('hdiv.field_evaluator.stats', handle)");
    const auto evaluator = Field(Handle(prhs[1]));
    double lower[3] = {0.0, 0.0, 0.0}, upper[3] = {0.0, 0.0, 0.0};
    evaluator->Bounds(lower, upper);
    const char* fields[] = {"source_count", "image_count", "tree_nodes", "leaf_size",
                            "theta", "tree_min_sources", "auto_min_work",
                            "tree_relative_tolerance", "probe_count",
                            "source_representation", "last_algorithm", "bounds_min", "bounds_max"};
    plhs[0] = mxCreateStructMatrix(1, 1, 13, fields);
    mxSetField(plhs[0], 0, "source_count", mxCreateDoubleScalar(evaluator->SourceCount()));
    mxSetField(plhs[0], 0, "image_count", mxCreateDoubleScalar(evaluator->ImageCount()));
    mxSetField(plhs[0], 0, "tree_nodes", mxCreateDoubleScalar(evaluator->TreeNodeCount()));
    mxSetField(plhs[0], 0, "leaf_size", mxCreateDoubleScalar(evaluator->LeafSize()));
    mxSetField(plhs[0], 0, "theta", mxCreateDoubleScalar(evaluator->Theta()));
    mxSetField(plhs[0], 0, "tree_min_sources", mxCreateDoubleScalar(evaluator->TreeMinSources()));
    mxSetField(plhs[0], 0, "auto_min_work", mxCreateDoubleScalar(evaluator->AutoMinWork()));
    mxSetField(plhs[0], 0, "tree_relative_tolerance",
               mxCreateDoubleScalar(evaluator->TreeRelativeTolerance()));
    mxSetField(plhs[0], 0, "probe_count", mxCreateDoubleScalar(evaluator->ProbeCount()));
    mxSetField(plhs[0], 0, "source_representation", TextOutput(evaluator->SourceRepresentation()));
    mxSetField(plhs[0], 0, "last_algorithm",
               TextOutput(HDivFieldEvaluator::AlgorithmName(evaluator->LastAlgorithm())));
    mxSetField(plhs[0], 0, "bounds_min", RealRow({lower[0], lower[1], lower[2]}));
    mxSetField(plhs[0], 0, "bounds_max", RealRow({upper[0], upper[1], upper[2]}));
}

void PlanarFieldAsCoefficient(int nlhs, mxArray* plhs[], int nrhs,
                              const mxArray* prhs[]) {
    CheckArity(nrhs, 6, nlhs, 1,
        "handle = radia_mex('hdiv.planar_evaluator.as_coefficient', "
        "evaluator_handle, source_angle, target_angle, center_x, center_y)");
    const auto evaluator = Planar(Handle(prhs[1]));
    auto coefficient =
        std::make_shared<radia::ngsolve_bridge::PlanarHDivFieldCoefficient>(
            evaluator, Scalar(prhs[2], "source_angle"),
            Scalar(prhs[3], "target_angle"),
            Scalar(prhs[4], "center_x"), Scalar(prhs[5], "center_y"));
    plhs[0] = Uint64Output(RegisterCoefficient(std::move(coefficient)));
}

void PlanarFieldEvaluate(const std::string& command, int nlhs, mxArray* plhs[],
                         int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
               "value = radia_mex('hdiv.planar_evaluator.<field|az>', handle, points)");
    const auto evaluator = Planar(Handle(prhs[1]));
    std::size_t rows = 0, cols = 0;
    auto points = RealMatrix(prhs[2], rows, cols, "points");
    if (cols != 2) BadArgument("points must be N-by-2");
    if (command == "hdiv.planar_evaluator.field") {
        std::vector<double> output(rows * 2, 0.0);
        evaluator->EvaluateField(points.data(), rows, output.data());
        plhs[0] = RealMatrixOutput(output, rows, 2);
    } else {
        std::vector<double> output(rows, 0.0);
        evaluator->EvaluateAz(points.data(), rows, output.data());
        plhs[0] = RealColumn(output);
    }
}

void PlanarFieldDestroy(int nlhs, mxArray* plhs[], int nrhs,
                        const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 0,
               "radia_mex('hdiv.planar_evaluator.destroy', handle)");
    DestroyPlanar(Handle(prhs[1]));
}

void PlanarFieldStats(int nlhs, mxArray* plhs[], int nrhs,
                      const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "stats = radia_mex('hdiv.planar_evaluator.stats', handle)");
    const auto evaluator = Planar(Handle(prhs[1]));
    const char* fields[] = {"base_source_count", "source_count", "image_count"};
    plhs[0] = mxCreateStructMatrix(1, 1, 3, fields);
    mxSetField(plhs[0], 0, "base_source_count", mxCreateDoubleScalar(evaluator->BaseSourceCount()));
    mxSetField(plhs[0], 0, "source_count", mxCreateDoubleScalar(evaluator->SourceCount()));
    mxSetField(plhs[0], 0, "image_count", mxCreateDoubleScalar(evaluator->ImageCount()));
}
