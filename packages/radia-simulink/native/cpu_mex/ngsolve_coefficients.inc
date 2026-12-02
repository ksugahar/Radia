void NGSolveMatrixInverse(int nlhs, mxArray* plhs[], int nrhs,
                          const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "h = radia_mex('ngsolve.matrix.inverse', handle)");
    const auto& matrix = Matrix(Handle(prhs[1]));
    if (matrix.matrix->VHeight() != matrix.matrix->VWidth())
        BadArgument("ngsolve.matrix.inverse requires a square matrix");
    if (!matrix.fespace)
        BadArgument("NGSolve matrix has no FESpace for free-DoF inversion");
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    auto free_dofs = matrix.fespace->GetFreeDofs(false);
    // Select the factorization without mutating the shared matrix's inverse
    // preference (also on failure). Never inherit a process-wide default.
    auto sparse = std::dynamic_pointer_cast<ngla::BaseSparseMatrix>(matrix.matrix);
    if (!sparse)
        BadArgument("ngsolve.matrix.inverse requires a native sparse matrix");
    radia::matlab::SparseSymmetryCheck symmetry;
    if (const auto typed = std::dynamic_pointer_cast<ngla::SparseMatrix<double>>(
            matrix.matrix)) {
        symmetry = radia::matlab::CheckSparseTransposeSymmetry<double>(
            typed->VHeight(),
            [&](int row) { return typed->GetRowIndices(row).Size(); },
            [&](int row, int entry) { return typed->GetRowIndices(row)[entry]; },
            [&](int row, int entry) { return typed->GetRowValues(row)[entry]; });
    } else if (const auto typed =
                   std::dynamic_pointer_cast<ngla::SparseMatrix<Complex>>(
                       matrix.matrix)) {
        symmetry = radia::matlab::CheckSparseTransposeSymmetry<Complex>(
            typed->VHeight(),
            [&](int row) { return typed->GetRowIndices(row).Size(); },
            [&](int row, int entry) { return typed->GetRowIndices(row)[entry]; },
            [&](int row, int entry) { return typed->GetRowValues(row)[entry]; });
    } else {
        BadArgument(
            "ngsolve.matrix.inverse symmetry check requires a scalar real or complex sparse matrix");
    }
    if (!symmetry.symmetric) {
        std::ostringstream message;
        message << "ngsolve.matrix.inverse requires a transpose-symmetric matrix before "
                   "SparseCholesky; |A(" << (symmetry.row + 1) << ","
                << (symmetry.column + 1) << ")-A(" << (symmetry.column + 1)
                << "," << (symmetry.row + 1) << ")|=" << symmetry.difference
                << " exceeds " << symmetry.tolerance;
        BadArgument(message.str());
    }
    auto inverse = ngla::BaseSparseCholesky::Create(sparse, free_dofs);
    plhs[0] = Uint64Output(RegisterMatrix(MakeNGSolveMatrixHandle(
        std::move(inverse), matrix.fespace, "sparsecholesky(" + matrix.kind + ")")));
}
std::shared_ptr<ngfem::CoefficientFunction> MakeNGSolveConstantCoefficient(
    const mxArray* value, std::size_t& rows, std::size_t& cols) {
    const auto values = ComplexMatrix(value, rows, cols, "values");
    if (values.empty())
        BadArgument("values must be non-empty");

    const bool is_complex = mxIsComplex(value);
    auto make_scalar = [is_complex](Complex scalar) {
        if (is_complex)
            return ngfem::MakeConstantCoefficientFunction(scalar);
        return ngfem::ConstantCF(scalar.real());
    };
    if (values.size() == 1)
        return make_scalar(values.front());

    const int component_count = MatrixDimension(values.size(), "values");
    ngcore::Array<std::shared_ptr<ngfem::CoefficientFunction>> components(
        component_count);
    for (int i = 0; i < component_count; ++i)
        components[i] = make_scalar(values[static_cast<std::size_t>(i)]);
    auto coefficient = ngfem::MakeVectorialCoefficientFunction(std::move(components));
    if (rows == 1 || cols == 1) {
        coefficient->SetDimensions(ngcore::Array<int>{component_count});
    } else {
        coefficient->SetDimensions(ngcore::Array<int>{
            MatrixDimension(rows, "values rows"),
            MatrixDimension(cols, "values columns")});
    }
    return coefficient;
}

std::vector<double> NGSolveCoefficientDimensions(
    const ngfem::CoefficientFunction& coefficient) {
    std::vector<double> dimensions;
    const auto shape = coefficient.Dimensions();
    dimensions.reserve(shape.Size());
    for (int value : shape)
        dimensions.push_back(static_cast<double>(value));
    return dimensions;
}

void NGSolveCoefficientConstantCreate(int nlhs, mxArray* plhs[], int nrhs,
                                      const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "h = radia_mex('ngsolve.coefficient_function.constant_create', values)");
    std::size_t rows = 0;
    std::size_t cols = 0;
    auto coefficient = MakeNGSolveConstantCoefficient(
        prhs[1], rows, cols);
    plhs[0] = Uint64Output(RegisterCoefficient(std::move(coefficient)));
}

void NGSolveCoefficientCoordinatesCreate(int nlhs, mxArray* plhs[], int nrhs,
                                         const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
        "h = radia_mex('ngsolve.coefficient_function.coordinates_create', dimension)");
    const int dimension = PositiveInteger(prhs[1], "dimension");
    if (dimension != 2 && dimension != 3)
        BadArgument("coordinate dimension must be 2 or 3");
    ngcore::Array<std::shared_ptr<ngfem::CoefficientFunction>> components(dimension);
    for (int component = 0; component < dimension; ++component)
        components[component] = ngfem::MakeCoordinateCoefficientFunction(component);
    auto coefficient = ngfem::MakeVectorialCoefficientFunction(std::move(components));
    coefficient->SetDimensions(ngcore::Array<int>{dimension});
    plhs[0] = Uint64Output(RegisterCoefficient(std::move(coefficient)));
}

void NGSolveCoefficientComponent(int nlhs, mxArray* plhs[], int nrhs,
                                 const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
        "h = radia_mex('ngsolve.coefficient_function.component', handle, component)");
    const auto coefficient = Coefficient(Handle(prhs[1]));
    const int component = PositiveInteger(prhs[2], "component") - 1;
    if (component >= coefficient->Dimension())
        BadArgument("component exceeds the CoefficientFunction dimension");
    plhs[0] = Uint64Output(RegisterCoefficient(
        ngfem::MakeComponentCoefficientFunction(coefficient, component),
        CoefficientDependencies(Handle(prhs[1]))));
}

void NGSolveCoefficientBinary(const std::string& command, int nlhs,
                              mxArray* plhs[], int nrhs,
                              const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
               "h = radia_mex('ngsolve.coefficient_function.<op>', left, right)");
    const auto left = Coefficient(Handle(prhs[1]));
    const auto right = Coefficient(Handle(prhs[2]));
    std::shared_ptr<ngfem::CoefficientFunction> result;
    if (command == "ngsolve.coefficient_function.add")
        result = ngfem::operator+(left, right);
    else if (command == "ngsolve.coefficient_function.subtract")
        result = ngfem::operator-(left, right);
    else if (command == "ngsolve.coefficient_function.multiply")
        result = ngfem::operator*(left, right);
    else
        BadArgument("unknown NGSolve CoefficientFunction binary operation");
    auto dependencies = CoefficientDependencies(Handle(prhs[1]));
    const auto other_dependencies = CoefficientDependencies(Handle(prhs[2]));
    for (const auto& dependency : other_dependencies)
        if (std::none_of(dependencies.begin(), dependencies.end(), [&](const auto& existing) {
                return existing.token == dependency.token;
            }))
            dependencies.push_back(dependency);
    plhs[0] = Uint64Output(RegisterCoefficient(std::move(result), std::move(dependencies)));
}

void NGSolveCoefficientScale(int nlhs, mxArray* plhs[], int nrhs,
                             const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
               "h = radia_mex('ngsolve.coefficient_function.scale', scalar, coefficient)");
    const auto coefficient = Coefficient(Handle(prhs[2]));
    if (mxIsComplex(prhs[1])) {
        const Complex scalar = ComplexScalar(prhs[1], "scalar");
        plhs[0] = Uint64Output(RegisterCoefficient(
            ngfem::operator*(scalar, coefficient), CoefficientDependencies(Handle(prhs[2]))));
    } else {
        const double scalar = Scalar(prhs[1], "scalar");
        plhs[0] = Uint64Output(RegisterCoefficient(
            ngfem::operator*(scalar, coefficient), CoefficientDependencies(Handle(prhs[2]))));
    }
}

void NGSolveCoefficientInfo(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('ngsolve.coefficient_function.info', handle)");
    const auto coefficient = Coefficient(Handle(prhs[1]));
    const auto hdiv = std::dynamic_pointer_cast<
        radia::ngsolve_bridge::HDivFieldCoefficient>(coefficient);
    const auto planar = std::dynamic_pointer_cast<
        radia::ngsolve_bridge::PlanarHDivFieldCoefficient>(coefficient);
    const char* fields[] = {"dimension", "dimensions", "is_complex",
                            "description", "equivalence_key", "kind",
                            "algorithm", "source_angle", "target_angle"};
    plhs[0] = mxCreateStructMatrix(1, 1, 9, fields);
    mxSetField(plhs[0], 0, "dimension",
               mxCreateDoubleScalar(static_cast<double>(coefficient->Dimension())));
    mxSetField(plhs[0], 0, "dimensions",
               RealRow(NGSolveCoefficientDimensions(*coefficient)));
    mxSetField(plhs[0], 0, "is_complex",
               mxCreateLogicalScalar(coefficient->IsComplex()));
    mxSetField(plhs[0], 0, "description",
               TextOutput(coefficient->GetDescription().c_str()));
    mxSetField(plhs[0], 0, "equivalence_key",
               TextOutput(coefficient->EquivalenceKey().c_str()));
    mxSetField(plhs[0], 0, "kind", TextOutput(
        hdiv ? "hdiv_field" : (planar ? "planar_hdiv_field" : "generic")));
    mxSetField(plhs[0], 0, "algorithm",
               TextOutput(hdiv ? hdiv->AlgorithmName() : ""));
    mxSetField(plhs[0], 0, "source_angle", mxCreateDoubleScalar(
        planar ? planar->SourceAngle() : std::numeric_limits<double>::quiet_NaN()));
    mxSetField(plhs[0], 0, "target_angle", mxCreateDoubleScalar(
        planar ? planar->TargetAngle() : std::numeric_limits<double>::quiet_NaN()));
}

void NGSolveCoefficientEvaluate(int nlhs, mxArray* plhs[], int nrhs,
                                const mxArray* prhs[]) {
    if (nrhs != 4 || nlhs != 1)
        BadArgument(
            "values = radia_mex('ngsolve.coefficient_function.evaluate', "
            "vol_path, handle, points)");
    const std::string path = VolPath(prhs[1]);
    const auto coefficient = Coefficient(Handle(prhs[2]));
    std::size_t point_count = 0;
    std::size_t point_dimension = 0;
    const auto points = RealMatrix(prhs[3], point_count, point_dimension, "points");
    if (point_count == 0)
        BadArgument("points must be non-empty");
    if (point_dimension != 2 && point_dimension != 3)
        BadArgument("points must have two or three columns");

    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    auto mesh = std::make_shared<ngcomp::MeshAccess>(path);
    if (mesh->GetDimension() != static_cast<int>(point_dimension))
        BadArgument("points dimension must match the volume mesh dimension");
    const std::size_t value_dimension = coefficient->Dimension();
    if (value_dimension == 0)
        BadArgument("CoefficientFunction has an invalid zero dimension");
    std::vector<Complex> values(point_count * value_dimension, Complex(0.0, 0.0));
    ngstd::LocalHeap local_heap(1 << 20, "radia_matlab_coefficient_evaluate");

    for (std::size_t point = 0; point < point_count; ++point) {
        local_heap.CleanUp();
        double* point_data = const_cast<double*>(
            points.data() + point * point_dimension);
        ngbla::FlatVector<double> physical_point(
            point_dimension, point_data);
        ngfem::IntegrationPoint integration_point;
        const ngfem::ElementId element = mesh->FindElementOfPoint(
            physical_point, integration_point, true);
        if (element.IsInvalid() || !element.IsVolume())
            BadArgument("a requested evaluation point is outside the volume mesh");
        auto& transformation = mesh->GetTrafo(element, local_heap);

        auto store_real = [&](auto& mapped_point) {
            ngbla::FlatVector<double> result(value_dimension, local_heap);
            coefficient->Evaluate(mapped_point, result);
            for (std::size_t component = 0; component < value_dimension; ++component)
                values[point * value_dimension + component] =
                    Complex(result[component], 0.0);
        };
        auto store_complex = [&](auto& mapped_point) {
            ngbla::FlatVector<Complex> result(value_dimension, local_heap);
            coefficient->Evaluate(mapped_point, result);
            for (std::size_t component = 0; component < value_dimension; ++component)
                values[point * value_dimension + component] = result[component];
        };
        if (point_dimension == 2) {
            ngfem::MappedIntegrationPoint<2, 2> mapped_point(
                integration_point, transformation);
            if (coefficient->IsComplex())
                store_complex(mapped_point);
            else
                store_real(mapped_point);
        } else {
            ngfem::MappedIntegrationPoint<3, 3> mapped_point(
                integration_point, transformation);
            if (coefficient->IsComplex())
                store_complex(mapped_point);
            else
                store_real(mapped_point);
        }
    }
    if (coefficient->IsComplex()) {
        plhs[0] = ComplexMatrixOutput(values, point_count, value_dimension);
    } else {
        std::vector<double> real_values(values.size());
        for (std::size_t i = 0; i < values.size(); ++i)
            real_values[i] = values[i].real();
        plhs[0] = RealMatrixOutput(real_values, point_count, value_dimension);
    }
}

std::optional<std::vector<double>> OptionalVector3(
    const mxArray* value, const char* name) {
    if (mxIsEmpty(value)) return std::nullopt;
    return FixedRealVector(value, 3, name);
}

std::shared_ptr<radia::ngsolve_bridge::RadiaFieldCoefficient>
NGSolveRadiaField(std::uint64_t handle) {
    auto field = std::dynamic_pointer_cast<
        radia::ngsolve_bridge::RadiaFieldCoefficient>(Coefficient(handle));
    if (!field)
        BadArgument("handle does not refer to an NGSolve RadiaField");
    return field;
}
