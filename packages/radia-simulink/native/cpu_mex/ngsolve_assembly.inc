void SpaceInfo(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if ((nrhs != 3 && nrhs != 4) || nlhs != 1)
        BadArgument("usage: info = radia_mex('ngsolve.space_info', vol_path, order [, nograds])");
    const std::string path = VolPath(prhs[1]);
    const int order = PositiveInteger(prhs[2], "order");
    const bool nograds = nrhs == 4 ? Boolean(prhs[3], "nograds") : true;

    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    auto mesh = std::make_shared<ngcomp::MeshAccess>(path);
    ngcore::Flags hcurl_flags;
    hcurl_flags.SetFlag("order", order);
    hcurl_flags.SetFlag("nograds", nograds);
    auto hcurl = std::make_shared<ngcomp::HCurlHighOrderFESpace>(mesh, hcurl_flags);
    hcurl->Update();
    hcurl->FinalizeUpdate();
    ngcore::Flags hdiv_flags;
    hdiv_flags.SetFlag("order", order);
    auto hdiv = std::make_shared<ngcomp::HDivHighOrderFESpace>(mesh, hdiv_flags);
    hdiv->Update();
    hdiv->FinalizeUpdate();

    const char* fields[] = {"dimension", "vertices", "elements", "order",
        "hcurl_nograds", "hcurl_ndof", "hdiv_ndof", "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 8, fields);
    mxSetField(plhs[0], 0, "dimension", mxCreateDoubleScalar(mesh->GetDimension()));
    mxSetField(plhs[0], 0, "vertices", mxCreateDoubleScalar(mesh->GetNV()));
    mxSetField(plhs[0], 0, "elements", mxCreateDoubleScalar(mesh->GetNE()));
    mxSetField(plhs[0], 0, "order", mxCreateDoubleScalar(order));
    mxSetField(plhs[0], 0, "hcurl_nograds", mxCreateLogicalScalar(nograds));
    mxSetField(plhs[0], 0, "hcurl_ndof", mxCreateDoubleScalar(hcurl->GetNDof()));
    mxSetField(plhs[0], 0, "hdiv_ndof", mxCreateDoubleScalar(hdiv->GetNDof()));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}

std::string Lowercase(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return value;
}

std::shared_ptr<ngcomp::FESpace> MakeNGSolveSpace(
    const std::shared_ptr<ngcomp::MeshAccess>& mesh,
    const std::string& space_name, int order, bool nograds,
    bool complex_space = false, const std::string& dirichlet = "") {
    ngcore::Flags flags;
    flags.SetFlag("order", order);
    if (complex_space)
        flags.SetFlag("complex", true);
    if (!dirichlet.empty())
        flags.SetFlag("dirichlet", dirichlet);
    if (space_name == "h1")
        return std::make_shared<ngcomp::H1HighOrderFESpace>(mesh, flags);
    if (space_name == "vectorh1") {
        auto scalar = std::make_shared<ngcomp::H1HighOrderFESpace>(mesh, flags);
        return std::make_shared<ngcomp::CompoundFESpaceAllSame>(
            scalar, mesh->GetDimension(), flags);
    }
    if (space_name == "hcurl") {
        flags.SetFlag("nograds", nograds);
        return std::make_shared<ngcomp::HCurlHighOrderFESpace>(mesh, flags);
    }
    if (space_name == "hdiv")
        return std::make_shared<ngcomp::HDivHighOrderFESpace>(mesh, flags);
    BadArgument("space must be 'h1', 'vectorh1', 'hcurl', or 'hdiv'");
}

std::shared_ptr<ngfem::BilinearFormIntegrator> MakeNGSolveIntegrator(
    const std::string& space_name, const std::string& form_name, int dimension,
    std::shared_ptr<ngfem::CoefficientFunction> coefficient = nullptr,
    bool allow_complex = false) {
    if (dimension != 2 && dimension != 3)
        BadArgument("ngsolve.matrix_dump supports only 2D and 3D volume meshes");

    if (!coefficient)
        coefficient = ngfem::ConstantCF(1.0);
    if (coefficient->IsComplex() && !allow_complex)
        BadArgument("real NGSolve BilinearForms do not accept a complex CoefficientFunction");
    if (coefficient->Dimension() != 1)
        BadArgument("bilinear-form coefficients must be scalar CoefficientFunctions");
    if (space_name == "h1") {
        if (form_name == "mass") {
            if (dimension == 2)
                return std::make_shared<ngfem::MassIntegrator<2>>(coefficient);
            return std::make_shared<ngfem::MassIntegrator<3>>(coefficient);
        }
        if (form_name == "stiffness") {
            if (dimension == 2)
                return std::make_shared<ngfem::LaplaceIntegrator<2>>(coefficient);
            return std::make_shared<ngfem::LaplaceIntegrator<3>>(coefficient);
        }
    } else if (space_name == "hcurl") {
        if (form_name == "mass") {
            if (dimension == 2)
                return std::make_shared<ngfem::MassEdgeIntegrator<2>>(coefficient);
            return std::make_shared<ngfem::MassEdgeIntegrator<3>>(coefficient);
        }
        if (form_name == "stiffness" || form_name == "curlcurl") {
            if (dimension == 2)
                return std::make_shared<ngfem::CurlCurlEdgeIntegrator<2>>(coefficient);
            return std::make_shared<ngfem::CurlCurlEdgeIntegrator<3>>(coefficient);
        }
    } else if (space_name == "hdiv") {
        if (form_name == "mass") {
            if (dimension == 2)
                return std::make_shared<ngfem::MassHDivIntegrator<2>>(coefficient);
            return std::make_shared<ngfem::MassHDivIntegrator<3>>(coefficient);
        }
        if (form_name == "stiffness" || form_name == "divdiv") {
            if (dimension == 2)
                return std::make_shared<ngfem::DivDivHDivIntegrator<2>>(coefficient);
            return std::make_shared<ngfem::DivDivHDivIntegrator<3>>(coefficient);
        }
    }
    BadArgument("form is incompatible with the selected NGSolve space");
}

std::shared_ptr<ngfem::LinearFormIntegrator> MakeNGSolveLinearIntegrator(
    const std::string& space_name, const std::string& source_name,
    int dimension, Complex source_value, bool allow_complex = false) {
    if (space_name != "h1")
        BadArgument("native persistent LinearForm currently supports the h1 space only");
    if (source_name != "constant")
        BadArgument("source must be 'constant' for the native persistent LinearForm");
    if (source_value.imag() != 0.0 && !allow_complex)
        BadArgument("real NGSolve LinearForms do not accept a complex source value");
    const auto coefficient = allow_complex
        ? ngfem::MakeConstantCoefficientFunction(source_value)
        : ngfem::ConstantCF(source_value.real());
    if (dimension == 2)
        return std::make_shared<ngfem::SourceIntegrator<2>>(
            coefficient);
    if (dimension == 3)
        return std::make_shared<ngfem::SourceIntegrator<3>>(
            coefficient);
    BadArgument("native persistent LinearForm supports only 2D and 3D meshes");
}

std::shared_ptr<ngfem::LinearFormIntegrator>
MakeNGSolveCoefficientLinearIntegrator(
    const std::shared_ptr<ngcomp::FESpace>& fespace,
    const std::shared_ptr<ngfem::CoefficientFunction>& coefficient,
    int dimension, bool allow_complex = false) {
    if (!fespace || !coefficient)
        BadArgument("NGSolve coefficient LinearForm requires a valid space and coefficient");
    if (dimension != 2 && dimension != 3)
        BadArgument("native persistent LinearForm supports only 2D and 3D meshes");
    if (coefficient->IsComplex() && !allow_complex)
        BadArgument("native persistent real LinearForm does not accept a complex CoefficientFunction");

    // Keep the test-function expression inside NGSolve.  This preserves the
    // element-specific Piola maps and local orientation transforms for HCurl
    // and HDiv spaces instead of reconstructing them at the MATLAB boundary.
    const auto test_function = fespace->GetTestFunction();
    const auto integrand = ngfem::InnerProduct(coefficient, *test_function);
    return std::make_shared<ngfem::SymbolicLinearFormIntegrator>(
        integrand, ngfem::VOL, ngfem::VOL);
}

std::shared_ptr<ngfem::LinearFormIntegrator>
MakeNGSolveBoundaryCoefficientLinearIntegrator(
    const std::shared_ptr<ngcomp::FESpace>& fespace,
    const std::shared_ptr<ngfem::CoefficientFunction>& coefficient,
    bool allow_complex = false) {
    if (!fespace || !coefficient)
        BadArgument("NGSolve boundary LinearForm requires a valid space and coefficient");
    if (coefficient->IsComplex() && !allow_complex)
        BadArgument("native persistent real boundary LinearForm does not accept a complex CoefficientFunction");

    // Trace() is deliberately evaluated by NGSolve.  Its meaning is
    // element-family specific (scalar, tangential, or normal trace), so the
    // MEX boundary must not manufacture a surface basis in MATLAB.
    const auto test_function = fespace->GetTestFunction();
    const auto test_trace = (*test_function)->Trace();
    const auto integrand = ngfem::InnerProduct(coefficient, test_trace);
    return std::make_shared<ngfem::SymbolicLinearFormIntegrator>(
        integrand, ngfem::BND, ngfem::VOL);
}

std::shared_ptr<ngfem::BilinearFormIntegrator>
MakeNGSolveBoundaryCoefficientBilinearIntegrator(
    const std::shared_ptr<ngcomp::FESpace>& fespace,
    const std::shared_ptr<ngfem::CoefficientFunction>& coefficient,
    bool allow_complex = false) {
    if (!fespace || !coefficient)
        BadArgument("NGSolve boundary BilinearForm requires a valid space and coefficient");
    if (coefficient->IsComplex() && !allow_complex)
        BadArgument("real NGSolve boundary BilinearForms do not accept a complex CoefficientFunction");
    if (coefficient->Dimension() != 1)
        BadArgument("boundary bilinear-form coefficients must be scalar CoefficientFunctions");

    const auto trial_function = fespace->GetTrialFunction();
    const auto test_function = fespace->GetTestFunction();
    const auto trial_trace = (*trial_function)->Trace();
    const auto test_trace = (*test_function)->Trace();
    const auto integrand = ngfem::InnerProduct(
        ngfem::operator*(coefficient, trial_trace), test_trace);
    return std::make_shared<ngfem::SymbolicBilinearFormIntegrator>(
        integrand, ngfem::BND, ngfem::VOL);
}

std::size_t NGSolveAssemblyHeapBytes(std::size_t minimum_total_bytes) {
    // Assemble partitions the outer LocalHeap across TaskManager workers.
    // High-order HEX coefficient forms need substantially more than the old
    // 4 MiB worker slice even when the requested total is already 64 MiB.
    constexpr std::size_t per_thread_bytes = 1u << 24;
    const auto thread_count = static_cast<std::size_t>(
        std::max(1, ngcore::TaskManager::GetNumThreads()));
    if (thread_count >
        std::numeric_limits<std::size_t>::max() / per_thread_bytes)
        BadArgument("NGSolve assembly thread count is too large");
    return std::max(minimum_total_bytes, thread_count * per_thread_bytes);
}

void NGSolveMatrixDump(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    if ((nrhs != 5 && nrhs != 6) || nlhs != 1)
        BadArgument("usage: out = radia_mex('ngsolve.matrix_dump', "
                    "vol_path, space, order, form [, nograds])");

    const std::string path = VolPath(prhs[1]);
    const std::string space_name = Lowercase(Text(prhs[2], "space"));
    const int order = PositiveInteger(prhs[3], "order");
    const std::string requested_form = Lowercase(Text(prhs[4], "form"));
    const bool nograds = nrhs == 6 ? Boolean(prhs[5], "nograds") : true;
    if (space_name != "h1" && space_name != "hcurl" && space_name != "hdiv")
        BadArgument("space must be 'h1', 'hcurl', or 'hdiv'");

    std::string form_name = requested_form;
    if (space_name == "hcurl" && form_name == "curl_curl")
        form_name = "curlcurl";
    if (space_name == "hdiv" && form_name == "div_div")
        form_name = "divdiv";

    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    auto mesh = std::make_shared<ngcomp::MeshAccess>(path);
    auto fespace = MakeNGSolveSpace(mesh, space_name, order, nograds);
    fespace->Update();
    fespace->FinalizeUpdate();

    ngcore::Flags biform_flags;
    auto biform = std::make_shared<ngcomp::T_BilinearForm<double>>(
        fespace, "radia_matlab_dump", biform_flags);
    biform->AddIntegrator(
        MakeNGSolveIntegrator(space_name, form_name, mesh->GetDimension()));
    // High-order HCurl/HDiv spaces (for example p=6 on a tetrahedron) need
    // more local scratch space during mapped element integration than the
    // old p<=2 default.  Keep this aligned with the native HCurl reduction
    // path so matrix_dump remains a valid independent verification route.
    ngstd::LocalHeap local_heap(
        NGSolveAssemblyHeapBytes(1 << 26), "radia_matlab_matrix_dump");
    biform->Assemble(local_heap);

    auto matrix = biform->GetMatrixPtr();
    auto sparse = std::dynamic_pointer_cast<ngla::SparseMatrix<double>>(matrix);
    if (!sparse)
        BadArgument("NGSolve returned a non-real sparse matrix");

    std::vector<double> rows;
    std::vector<double> cols;
    std::vector<double> values;
    rows.reserve(sparse->NZE());
    cols.reserve(sparse->NZE());
    values.reserve(sparse->NZE());
    std::size_t structural_nze = 0;
    for (int row = 0; row < sparse->VHeight(); ++row) {
        auto column_indices = sparse->GetRowIndices(row);
        auto row_values = sparse->GetRowValues(row);
        structural_nze += static_cast<std::size_t>(column_indices.Size());
        for (int entry = 0; entry < column_indices.Size(); ++entry) {
            const double value = row_values[entry];
            if (value == 0.0)
                continue;
            rows.push_back(static_cast<double>(row + 1));
            cols.push_back(static_cast<double>(column_indices[entry] + 1));
            values.push_back(value);
        }
    }

    const char* fields[] = {
        "row", "col", "values", "shape", "space", "form", "dimension",
        "order", "dof_count", "structural_nze", "nonzero_nze", "nograds",
        "symmetric", "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 14, fields);
    mxArray* row_array = mxCreateDoubleMatrix(1, rows.size(), mxREAL);
    mxArray* col_array = mxCreateDoubleMatrix(1, cols.size(), mxREAL);
    mxArray* value_array = mxCreateDoubleMatrix(1, values.size(), mxREAL);
    std::copy(rows.begin(), rows.end(), mxGetDoubles(row_array));
    std::copy(cols.begin(), cols.end(), mxGetDoubles(col_array));
    std::copy(values.begin(), values.end(), mxGetDoubles(value_array));
    mxSetField(plhs[0], 0, "row", row_array);
    mxSetField(plhs[0], 0, "col", col_array);
    mxSetField(plhs[0], 0, "values", value_array);
    mxArray* shape = mxCreateDoubleMatrix(1, 2, mxREAL);
    mxGetDoubles(shape)[0] = static_cast<double>(sparse->VHeight());
    mxGetDoubles(shape)[1] = static_cast<double>(sparse->VWidth());
    mxSetField(plhs[0], 0, "shape", shape);
    mxSetField(plhs[0], 0, "space", mxCreateString(space_name.c_str()));
    mxSetField(plhs[0], 0, "form", mxCreateString(form_name.c_str()));
    mxSetField(plhs[0], 0, "dimension",
               mxCreateDoubleScalar(mesh->GetDimension()));
    mxSetField(plhs[0], 0, "order", mxCreateDoubleScalar(order));
    mxSetField(plhs[0], 0, "dof_count",
               mxCreateDoubleScalar(fespace->GetNDof()));
    mxSetField(plhs[0], 0, "structural_nze",
               mxCreateDoubleScalar(structural_nze));
    mxSetField(plhs[0], 0, "nonzero_nze",
               mxCreateDoubleScalar(values.size()));
    mxSetField(plhs[0], 0, "nograds", mxCreateLogicalScalar(nograds));
    mxSetField(plhs[0], 0, "symmetric",
               mxCreateLogicalScalar(matrix->IsSymmetric().IsTrue()));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}
void NGSolveMeshCreate(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "h = radia_mex('ngsolve.mesh.create', vol_path)");
    auto holder = std::make_unique<NGSolveMeshHandle>();
    holder->path = VolPath(prhs[1]);
    {
        ngcore::RegionTaskManager task_manager(shared_cpu_threads());
        holder->mesh = std::make_shared<ngcomp::MeshAccess>(holder->path);
    }
    plhs[0] = Uint64Output(RegisterMesh(std::move(holder)));
}

void NGSolveMeshInfo(int nlhs, mxArray* plhs[], int nrhs,
                     const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('ngsolve.mesh.info', handle)");
    const auto& holder = Mesh(Handle(prhs[1]));
    const char* fields[] = {"path", "dimension", "vertices", "elements",
                            "has_deformation", "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 6, fields);
    mxSetField(plhs[0], 0, "path", TextOutput(holder.path.c_str()));
    mxSetField(plhs[0], 0, "dimension",
               mxCreateDoubleScalar(holder.mesh->GetDimension()));
    mxSetField(plhs[0], 0, "vertices",
               mxCreateDoubleScalar(holder.mesh->GetNV()));
    mxSetField(plhs[0], 0, "elements",
               mxCreateDoubleScalar(holder.mesh->GetNE()));
    mxSetField(plhs[0], 0, "has_deformation",
               mxCreateLogicalScalar(holder.mesh->GetDeformation() != nullptr));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}

template <int D>
double JacobianCondition2(const ngbla::Mat<D, D>& jacobian) {
    double gram[D][D]{};
    for (int row = 0; row < D; ++row)
        for (int col = 0; col < D; ++col)
            for (int component = 0; component < D; ++component)
                gram[row][col] += jacobian(component, row) *
                                  jacobian(component, col);

    // Symmetric Jacobi rotations give the singular-value extrema without
    // introducing a second dense-linear-algebra dependency into the gateway.
    for (int sweep = 0; sweep < 16; ++sweep) {
        int p = 0;
        int q = 1;
        double maximum = std::abs(gram[p][q]);
        for (int row = 0; row < D; ++row)
            for (int col = row + 1; col < D; ++col)
                if (std::abs(gram[row][col]) > maximum) {
                    p = row;
                    q = col;
                    maximum = std::abs(gram[row][col]);
                }
        if (maximum <= 1e-15)
            break;
        const double tau = (gram[q][q] - gram[p][p]) /
                           (2.0 * gram[p][q]);
        const double tangent = (tau >= 0.0 ? 1.0 : -1.0) /
            (std::abs(tau) + std::sqrt(1.0 + tau * tau));
        const double cosine = 1.0 / std::sqrt(1.0 + tangent * tangent);
        const double sine = tangent * cosine;
        const double app = gram[p][p];
        const double aqq = gram[q][q];
        const double apq = gram[p][q];
        gram[p][p] = app - tangent * apq;
        gram[q][q] = aqq + tangent * apq;
        gram[p][q] = 0.0;
        gram[q][p] = 0.0;
        for (int index = 0; index < D; ++index) {
            if (index == p || index == q)
                continue;
            const double aip = gram[index][p];
            const double aiq = gram[index][q];
            gram[index][p] = cosine * aip - sine * aiq;
            gram[p][index] = gram[index][p];
            gram[index][q] = sine * aip + cosine * aiq;
            gram[q][index] = gram[index][q];
        }
    }
    double minimum = gram[0][0];
    double maximum = gram[0][0];
    for (int index = 1; index < D; ++index) {
        minimum = std::min(minimum, gram[index][index]);
        maximum = std::max(maximum, gram[index][index]);
    }
    if (!(minimum > std::numeric_limits<double>::epsilon()) || maximum < 0.0)
        return std::numeric_limits<double>::infinity();
    return std::sqrt(maximum / minimum);
}

template <int D>
void SampleElementTrafoQuality(ngfem::ElementTransformation& transformation,
                               ngfem::ELEMENT_TYPE element_type,
                               int integration_order, double& minimum_determinant,
                               double& maximum_condition) {
    const auto& rule = ngfem::SelectIntegrationRule(element_type, integration_order);
    minimum_determinant = std::numeric_limits<double>::infinity();
    maximum_condition = 0.0;
    for (int index = 0; index < rule.Size(); ++index) {
        ngfem::MappedIntegrationPoint<D, D> mapped(rule[index], transformation);
        const auto& jacobian = mapped.GetJacobian();
        minimum_determinant = std::min(
            minimum_determinant, static_cast<double>(ngbla::Det(jacobian)));
        maximum_condition = std::max(
            maximum_condition, JacobianCondition2<D>(jacobian));
    }
}

void NGSolveMeshSetDeformation(int nlhs, mxArray* plhs[], int nrhs,
                               const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
               "radia_mex('ngsolve.mesh.set_deformation', mesh, gridfunction)");
    auto& mesh = Mesh(Handle(prhs[1]));
    const auto& deformation = GridFunction(Handle(prhs[2]));
    if (mesh.mesh != deformation.mesh)
        BadArgument("deformation GridFunction must share the target Mesh handle");
    if (deformation.space != "vectorh1")
        BadArgument("mesh deformation requires a real VectorH1 GridFunction");
    if (deformation.gridfunction->GetVectorPtr(0)->IsComplex())
        BadArgument("mesh deformation requires a real VectorH1 GridFunction");
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    mesh.mesh->SetDeformation(deformation.gridfunction);
}

void NGSolveMeshUnsetDeformation(int nlhs, mxArray* plhs[], int nrhs,
                                 const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 0,
               "radia_mex('ngsolve.mesh.unset_deformation', mesh)");
    auto& mesh = Mesh(Handle(prhs[1]));
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    mesh.mesh->SetDeformation(nullptr);
}

void NGSolveMeshTrafoQuality(int nlhs, mxArray* plhs[], int nrhs,
                             const mxArray* prhs[]) {
    if ((nrhs != 3 && nrhs != 4) || nlhs != 1)
        BadArgument(
            "usage: q = radia_mex('ngsolve.mesh.trafo_quality', mesh, order "
            "[, reference_determinants])");
    const auto& holder = Mesh(Handle(prhs[1]));
    const int integration_order = PositiveInteger(prhs[2], "integration_order");
    const int element_count = holder.mesh->GetNE();
    if (element_count <= 0)
        BadArgument("Trafo quality requires at least one volume element");
    std::vector<double> reference;
    if (nrhs == 4) {
        reference = RealVector(prhs[3], "reference_determinants");
        if (reference.size() != static_cast<std::size_t>(element_count))
            BadArgument("reference_determinants must match the volume element count");
        for (double value : reference)
            if (value == 0.0 || !std::isfinite(value))
                BadArgument("reference_determinants must be finite and nonzero");
    }

    std::vector<double> raw(static_cast<std::size_t>(element_count));
    std::vector<double> determinants(static_cast<std::size_t>(element_count));
    std::vector<double> conditions(static_cast<std::size_t>(element_count));
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    ngstd::LocalHeap local_heap(1 << 20, "radia_matlab_mesh_trafo_quality");
    const int dimension = holder.mesh->GetDimension();
    for (int element = 0; element < element_count; ++element) {
        local_heap.CleanUp();
        const ngfem::ElementId element_id(ngfem::VOL, element);
        const auto element_type = holder.mesh->GetElement(element_id).GetType();
        auto& transformation = holder.mesh->GetTrafo(element_id, local_heap);
        if (dimension == 2)
            SampleElementTrafoQuality<2>(transformation, element_type,
                                         integration_order, raw[element],
                                         conditions[element]);
        else if (dimension == 3)
            SampleElementTrafoQuality<3>(transformation, element_type,
                                         integration_order, raw[element],
                                         conditions[element]);
        else
            BadArgument("Trafo quality supports only 2D and 3D volume meshes");
        determinants[element] = reference.empty()
            ? raw[element]
            : raw[element] / reference[static_cast<std::size_t>(element)];
    }
    const double minimum = *std::min_element(determinants.begin(), determinants.end());
    const double maximum = *std::max_element(conditions.begin(), conditions.end());
    const char* fields[] = {"schema", "jacobian_determinants",
                            "raw_jacobian_determinants", "jacobian_conditions",
                            "minimum_jacobian", "maximum_condition",
                            "integration_order", "element_count",
                            "reference_applied", "has_deformation"};
    plhs[0] = mxCreateStructMatrix(1, 1, 10, fields);
    mxSetField(plhs[0], 0, "schema",
               TextOutput("radia.ngsolve.trafo-quality/v1"));
    mxSetField(plhs[0], 0, "jacobian_determinants", RealColumn(determinants));
    mxSetField(plhs[0], 0, "raw_jacobian_determinants", RealColumn(raw));
    mxSetField(plhs[0], 0, "jacobian_conditions", RealColumn(conditions));
    mxSetField(plhs[0], 0, "minimum_jacobian", mxCreateDoubleScalar(minimum));
    mxSetField(plhs[0], 0, "maximum_condition", mxCreateDoubleScalar(maximum));
    mxSetField(plhs[0], 0, "integration_order",
               mxCreateDoubleScalar(integration_order));
    mxSetField(plhs[0], 0, "element_count", mxCreateDoubleScalar(element_count));
    mxSetField(plhs[0], 0, "reference_applied",
               mxCreateLogicalScalar(!reference.empty()));
    mxSetField(plhs[0], 0, "has_deformation",
               mxCreateLogicalScalar(holder.mesh->GetDeformation() != nullptr));
}

void NGSolveFESpaceCreate(int nlhs, mxArray* plhs[], int nrhs,
                          const mxArray* prhs[]) {
    if ((nrhs < 5 || nrhs > 7) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.fespace.create', "
            "mesh_handle, space, order [, nograds [, complex [, dirichlet]]])");
    const auto& mesh_holder = Mesh(Handle(prhs[1]));
    const std::string space_name = Lowercase(Text(prhs[2], "space"));
    const int order = PositiveInteger(prhs[3], "order");
    const bool nograds = nrhs >= 5 ? Boolean(prhs[4], "nograds") : true;
    const bool complex_space = nrhs >= 6 ? Boolean(prhs[5], "complex") : false;
    const std::string dirichlet =
        nrhs >= 7 ? Text(prhs[6], "dirichlet") : "";
    auto holder = std::make_unique<NGSolveFESpaceHandle>();
    holder->mesh = mesh_holder.mesh;
    holder->space = space_name;
    holder->order = order;
    holder->nograds = nograds;
    holder->is_complex = complex_space;
    holder->dirichlet = dirichlet;
    {
        ngcore::RegionTaskManager task_manager(shared_cpu_threads());
        holder->fespace = MakeNGSolveSpace(
            holder->mesh, space_name, order, nograds, complex_space,
            dirichlet);
        holder->fespace->Update();
        holder->fespace->FinalizeUpdate();
    }
    plhs[0] = Uint64Output(RegisterFESpace(std::move(holder)));
}

void NGSolveFESpaceInfo(int nlhs, mxArray* plhs[], int nrhs,
                        const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('ngsolve.fespace.info', handle)");
    const auto& holder = FESpace(Handle(prhs[1]));
    auto free_dofs = holder.fespace->GetFreeDofs(false);
    std::size_t free_count = 0;
    for (int i = 0; i < holder.fespace->GetNDof(); ++i)
        if (free_dofs->Test(i))
            ++free_count;
    const char* fields[] = {"space", "order", "nograds", "is_complex",
                            "dirichlet", "dimension", "vertices", "elements", "dof_count",
                            "free_dof_count", "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 11, fields);
    mxSetField(plhs[0], 0, "space", TextOutput(holder.space.c_str()));
    mxSetField(plhs[0], 0, "order", mxCreateDoubleScalar(holder.order));
    mxSetField(plhs[0], 0, "nograds", mxCreateLogicalScalar(holder.nograds));
    mxSetField(plhs[0], 0, "is_complex",
               mxCreateLogicalScalar(holder.is_complex));
    mxSetField(plhs[0], 0, "dirichlet",
               TextOutput(holder.dirichlet.c_str()));
    mxSetField(plhs[0], 0, "dimension",
               mxCreateDoubleScalar(holder.mesh->GetDimension()));
    mxSetField(plhs[0], 0, "vertices",
               mxCreateDoubleScalar(holder.mesh->GetNV()));
    mxSetField(plhs[0], 0, "elements",
               mxCreateDoubleScalar(holder.mesh->GetNE()));
    mxSetField(plhs[0], 0, "dof_count",
               mxCreateDoubleScalar(holder.fespace->GetNDof()));
    mxSetField(plhs[0], 0, "free_dof_count",
               mxCreateDoubleScalar(free_count));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}

void NGSolveFESpaceFreeDofs(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "free = radia_mex('ngsolve.fespace.free_dofs', handle)");
    const auto& holder = FESpace(Handle(prhs[1]));
    const int ndof = holder.fespace->GetNDof();
    auto free_dofs = holder.fespace->GetFreeDofs(false);
    mxArray* result = mxCreateLogicalMatrix(static_cast<std::size_t>(ndof), 1);
    auto* values = mxGetLogicals(result);
    for (int dof = 0; dof < ndof; ++dof)
        values[dof] = free_dofs->Test(dof);
    plhs[0] = result;
}

void NGSolveBilinearFormCreate(int nlhs, mxArray* plhs[], int nrhs,
                               const mxArray* prhs[]) {
    if ((nrhs < 3 || nrhs > 4) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.bilinear_form.create', "
            "fespace_handle, form [, label])");
    const auto& space_holder = FESpace(Handle(prhs[1]));
    const std::string form_name = Lowercase(Text(prhs[2], "form"));
    const std::string label = nrhs == 4
        ? Text(prhs[3], "label")
        : "radia_matlab_bilinear_form";
    if (label.empty())
        BadArgument("label must not be empty");

    auto holder = std::make_unique<NGSolveBilinearFormHandle>();
    holder->mesh = space_holder.mesh;
    holder->fespace = space_holder.fespace;
    holder->space = space_holder.space;
    holder->form_name = form_name;
    holder->label = label;
    {
        ngcore::RegionTaskManager task_manager(shared_cpu_threads());
        ngcore::Flags flags;
        if (space_holder.is_complex) {
            auto form = std::make_shared<ngcomp::T_BilinearForm<Complex>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveIntegrator(
                holder->space, form_name, holder->mesh->GetDimension(), nullptr, true));
            ngstd::LocalHeap local_heap(
                NGSolveAssemblyHeapBytes(1 << 26),
                "radia_matlab_persistent_complex_form");
            form->Assemble(local_heap);
            holder->matrix = form->GetMatrixPtr();
            holder->form = std::move(form);
        } else {
            auto form = std::make_shared<ngcomp::T_BilinearForm<double>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveIntegrator(
                holder->space, form_name, holder->mesh->GetDimension()));
            ngstd::LocalHeap local_heap(
                NGSolveAssemblyHeapBytes(1 << 26),
                "radia_matlab_persistent_form");
            form->Assemble(local_heap);
            holder->matrix = form->GetMatrixPtr();
            holder->form = std::move(form);
        }
    }
    if (!holder->matrix)
        BadArgument("NGSolve BilinearForm did not produce a matrix");
    plhs[0] = Uint64Output(RegisterBilinearForm(std::move(holder)));
}

void NGSolveBilinearFormCreateFromCoefficient(int nlhs, mxArray* plhs[], int nrhs,
                                              const mxArray* prhs[]) {
    if ((nrhs < 4 || nrhs > 5) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.bilinear_form.create_from_coefficient', "
            "fespace_handle, form, coefficient_handle [, label])");
    const auto& space_holder = FESpace(Handle(prhs[1]));
    const std::string form_name = Lowercase(Text(prhs[2], "form"));
    const auto coefficient = Coefficient(Handle(prhs[3]));
    const std::string label = nrhs == 5
        ? Text(prhs[4], "label")
        : "radia_matlab_coefficient_bilinear_form";
    if (label.empty())
        BadArgument("label must not be empty");

    auto holder = std::make_unique<NGSolveBilinearFormHandle>();
    holder->mesh = space_holder.mesh;
    holder->fespace = space_holder.fespace;
    holder->space = space_holder.space;
    holder->form_name = form_name;
    holder->label = label;
    holder->coefficient = coefficient;
    holder->radia_dependencies = CoefficientDependencies(Handle(prhs[3]));
    {
        ngcore::RegionTaskManager task_manager(shared_cpu_threads());
        ngcore::Flags flags;
        if (!space_holder.is_complex && coefficient->IsComplex())
            BadArgument("real NGSolve BilinearForms do not accept a complex CoefficientFunction");
        if (space_holder.is_complex) {
            auto form = std::make_shared<ngcomp::T_BilinearForm<Complex>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveIntegrator(
                holder->space, form_name, holder->mesh->GetDimension(), coefficient, true));
            ngstd::LocalHeap local_heap(NGSolveAssemblyHeapBytes(1 << 26),
                                        "radia_matlab_coefficient_complex_bilinear_form");
            form->Assemble(local_heap);
            holder->matrix = form->GetMatrixPtr();
            holder->form = std::move(form);
        } else {
            auto form = std::make_shared<ngcomp::T_BilinearForm<double>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveIntegrator(
                holder->space, form_name, holder->mesh->GetDimension(), coefficient));
            ngstd::LocalHeap local_heap(NGSolveAssemblyHeapBytes(1 << 26),
                                        "radia_matlab_coefficient_bilinear_form");
            form->Assemble(local_heap);
            holder->matrix = form->GetMatrixPtr();
            holder->form = std::move(form);
        }
    }
    if (!holder->matrix)
        BadArgument("NGSolve BilinearForm did not produce a matrix");
    plhs[0] = Uint64Output(RegisterBilinearForm(std::move(holder)));
}

void NGSolveBilinearFormCreateBoundaryFromCoefficient(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if ((nrhs < 3 || nrhs > 4) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.bilinear_form.create_boundary_from_coefficient', "
            "fespace_handle, coefficient_handle [, label])");
    const auto& space_holder = FESpace(Handle(prhs[1]));
    const auto coefficient = Coefficient(Handle(prhs[2]));
    const std::string label = nrhs == 4
        ? Text(prhs[3], "label")
        : "radia_matlab_boundary_coefficient_bilinear_form";
    if (label.empty())
        BadArgument("label must not be empty");

    auto holder = std::make_unique<NGSolveBilinearFormHandle>();
    holder->mesh = space_holder.mesh;
    holder->fespace = space_holder.fespace;
    holder->space = space_holder.space;
    holder->form_name = "boundary_coefficient";
    holder->label = label;
    holder->coefficient = coefficient;
    holder->radia_dependencies = CoefficientDependencies(Handle(prhs[2]));
    {
        ngcore::RegionTaskManager task_manager(shared_cpu_threads());
        ngcore::Flags flags;
        if (!space_holder.is_complex && coefficient->IsComplex())
            BadArgument("real NGSolve boundary BilinearForms do not accept a complex CoefficientFunction");
        if (space_holder.is_complex) {
            auto form = std::make_shared<ngcomp::T_BilinearForm<Complex>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveBoundaryCoefficientBilinearIntegrator(
                holder->fespace, coefficient, true));
            ngstd::LocalHeap local_heap(NGSolveAssemblyHeapBytes(1 << 26),
                                        "radia_matlab_boundary_complex_bilinear_form");
            form->Assemble(local_heap);
            holder->matrix = form->GetMatrixPtr();
            holder->form = std::move(form);
        } else {
            auto form = std::make_shared<ngcomp::T_BilinearForm<double>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveBoundaryCoefficientBilinearIntegrator(
                holder->fespace, coefficient));
            ngstd::LocalHeap local_heap(NGSolveAssemblyHeapBytes(1 << 26),
                                        "radia_matlab_boundary_bilinear_form");
            form->Assemble(local_heap);
            holder->matrix = form->GetMatrixPtr();
            holder->form = std::move(form);
        }
    }
    if (!holder->matrix)
        BadArgument("NGSolve boundary BilinearForm did not produce a matrix");
    plhs[0] = Uint64Output(RegisterBilinearForm(std::move(holder)));
}

void NGSolveBilinearFormInfo(int nlhs, mxArray* plhs[], int nrhs,
                             const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('ngsolve.bilinear_form.info', handle)");
    const auto& holder = BilinearForm(Handle(prhs[1]));
    const char* fields[] = {"space", "form", "label", "rows", "cols",
                            "is_complex", "symmetric", "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 8, fields);
    mxSetField(plhs[0], 0, "space", TextOutput(holder.space.c_str()));
    mxSetField(plhs[0], 0, "form", TextOutput(holder.form_name.c_str()));
    mxSetField(plhs[0], 0, "label", TextOutput(holder.label.c_str()));
    mxSetField(plhs[0], 0, "rows",
               mxCreateDoubleScalar(holder.matrix->VHeight()));
    mxSetField(plhs[0], 0, "cols",
               mxCreateDoubleScalar(holder.matrix->VWidth()));
    mxSetField(plhs[0], 0, "is_complex",
               mxCreateLogicalScalar(holder.matrix->IsComplex()));
    mxSetField(plhs[0], 0, "symmetric",
               mxCreateLogicalScalar(holder.matrix->IsSymmetric().IsTrue()));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}

std::unique_ptr<NGSolveMatrixHandle> MakeNGSolveMatrixHandle(
    std::shared_ptr<ngla::BaseMatrix> matrix,
    std::shared_ptr<ngcomp::FESpace> fespace,
    const std::string& kind) {
    auto holder = std::make_unique<NGSolveMatrixHandle>();
    holder->matrix = std::move(matrix);
    holder->fespace = std::move(fespace);
    holder->kind = kind;
    return holder;
}

void NGSolveBilinearFormMatrix(int nlhs, mxArray* plhs[], int nrhs,
                               const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "h = radia_mex('ngsolve.bilinear_form.matrix', handle)");
    const auto& form = BilinearForm(Handle(prhs[1]));
    plhs[0] = Uint64Output(RegisterMatrix(MakeNGSolveMatrixHandle(
        form.matrix, form.fespace, "bilinear_form:" + form.form_name)));
}

void NGSolveMatrixInfo(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('ngsolve.matrix.info', handle)");
    const auto& holder = Matrix(Handle(prhs[1]));
    const char* fields[] = {"kind", "rows", "cols", "is_complex",
                            "symmetric", "is_sparse", "nonzero_count",
                            "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 8, fields);
    const auto real_sparse = std::dynamic_pointer_cast<ngla::SparseMatrix<double>>(
        holder.matrix);
    const auto complex_sparse = std::dynamic_pointer_cast<ngla::SparseMatrix<Complex>>(
        holder.matrix);
    mxSetField(plhs[0], 0, "kind", TextOutput(holder.kind.c_str()));
    mxSetField(plhs[0], 0, "rows",
               mxCreateDoubleScalar(holder.matrix->VHeight()));
    mxSetField(plhs[0], 0, "cols",
               mxCreateDoubleScalar(holder.matrix->VWidth()));
    mxSetField(plhs[0], 0, "is_complex",
               mxCreateLogicalScalar(holder.matrix->IsComplex()));
    mxSetField(plhs[0], 0, "symmetric",
               mxCreateLogicalScalar(holder.matrix->IsSymmetric().IsTrue()));
    mxSetField(plhs[0], 0, "is_sparse",
               mxCreateLogicalScalar(real_sparse != nullptr || complex_sparse != nullptr));
    mxSetField(plhs[0], 0, "nonzero_count", mxCreateDoubleScalar(
        real_sparse ? real_sparse->NZE() :
        (complex_sparse ? complex_sparse->NZE() : 0)));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}

void NGSolveProjectedMatrixCreate(int nlhs, mxArray* plhs[], int nrhs,
                                  const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
        "handle = radia_mex('ngsolve.matrix.projected_create', "
        "parent_handle, projection)");
    const auto& parent = Matrix(Handle(prhs[1]));
    std::size_t rows = 0, cols = 0;
    auto projection = ComplexMatrix(prhs[2], rows, cols, "projection");
    if (rows != static_cast<std::size_t>(parent.matrix->VHeight()) ||
        parent.matrix->VHeight() != parent.matrix->VWidth() || cols == 0)
        BadArgument(
            "projection must have one row per square parent-matrix row");
    auto matrix = std::make_shared<radia::ngsolve_bridge::ProjectedBaseMatrix>(
        parent.matrix, std::move(projection), MatrixDimension(rows, "parent rows"),
        MatrixDimension(cols, "reduced columns"));
    plhs[0] = Uint64Output(RegisterMatrix(MakeNGSolveMatrixHandle(
        std::move(matrix), nullptr, "projected_base_matrix")));
}

void NGSolveReducedBlockMatrixCreate(int nlhs, mxArray* plhs[], int nrhs,
                                     const mxArray* prhs[]) {
    CheckArity(nrhs, 6, nlhs, 1,
        "handle = radia_mex('ngsolve.matrix.reduced_block_create', "
        "dense, matrix_handles, starts, stops, scales)");
    std::size_t dense_rows = 0, dense_cols = 0;
    auto dense = ComplexMatrix(prhs[1], dense_rows, dense_cols, "dense");
    if (dense_rows == 0 || dense_rows != dense_cols)
        BadArgument("dense must be a nonempty square matrix");
    const auto handles = HandleVector(prhs[2], "matrix_handles");
    const auto starts = IntegerVector(prhs[3], "starts");
    const auto stops = IntegerVector(prhs[4], "stops");
    std::size_t scale_rows = 0, scale_cols = 0;
    const auto scales = ComplexMatrix(
        prhs[5], scale_rows, scale_cols, "scales");
    if (handles.size() != starts.size() || starts.size() != stops.size() ||
        stops.size() != scales.size())
        BadArgument(
            "matrix_handles, starts, stops, and scales must have equal lengths");
    std::vector<radia::ngsolve_bridge::ReducedBlockMatrix::Term> terms;
    terms.reserve(handles.size());
    for (std::size_t i = 0; i < handles.size(); ++i) {
        const auto& matrix = Matrix(handles[i]);
        terms.push_back({matrix.matrix, starts[i], stops[i], scales[i]});
    }
    auto matrix = std::make_shared<radia::ngsolve_bridge::ReducedBlockMatrix>(
        std::move(dense), MatrixDimension(dense_rows, "dense rows"),
        std::move(terms));
    plhs[0] = Uint64Output(RegisterMatrix(MakeNGSolveMatrixHandle(
        std::move(matrix), nullptr, "reduced_block_matrix")));
}

void NGSolveMatrixDiagonalPreconditioner(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if ((nrhs != 2 && nrhs != 3) || nlhs != 1)
        BadArgument(
            "handle = radia_mex('ngsolve.matrix.diagonal_preconditioner', "
            "matrix_handle [, relative_floor])");
    const auto& holder = Matrix(Handle(prhs[1]));
    const auto reduced = std::dynamic_pointer_cast<
        radia::ngsolve_bridge::ReducedBlockMatrix>(holder.matrix);
    if (!reduced)
        BadArgument(
            "diagonal_preconditioner requires a reduced block matrix");
    const double relative_floor =
        nrhs == 3 ? Scalar(prhs[2], "relative_floor") : 1.0e-14;
    auto matrix = reduced->DiagonalPreconditioner(relative_floor);
    plhs[0] = Uint64Output(RegisterMatrix(MakeNGSolveMatrixHandle(
        std::move(matrix), nullptr, "complex_diagonal_inverse")));
}

void NGSolveMatrixTermCount(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
        "count = radia_mex('ngsolve.matrix.term_count', matrix_handle)");
    const auto& holder = Matrix(Handle(prhs[1]));
    const auto reduced = std::dynamic_pointer_cast<
        radia::ngsolve_bridge::ReducedBlockMatrix>(holder.matrix);
    if (!reduced)
        BadArgument("term_count requires a reduced block matrix");
    plhs[0] = mxCreateDoubleScalar(reduced->TermCount());
}

mxArray* NGSolveSparseOutput(
    const std::shared_ptr<ngla::SparseMatrix<double>>& sparse) {
    std::vector<double> rows;
    std::vector<double> cols;
    std::vector<double> values;
    std::size_t structural_nze = 0;
    for (int row = 0; row < sparse->VHeight(); ++row) {
        auto column_indices = sparse->GetRowIndices(row);
        auto row_values = sparse->GetRowValues(row);
        structural_nze += static_cast<std::size_t>(column_indices.Size());
        for (int entry = 0; entry < column_indices.Size(); ++entry) {
            const double value = row_values[entry];
            if (value == 0.0)
                continue;
            rows.push_back(static_cast<double>(row + 1));
            cols.push_back(static_cast<double>(column_indices[entry] + 1));
            values.push_back(value);
        }
    }
    const char* fields[] = {"row", "col", "values", "shape",
                            "structural_nze", "nonzero_nze", "symmetric"};
    mxArray* result = mxCreateStructMatrix(1, 1, 7, fields);
    mxSetField(result, 0, "row", RealRow(rows));
    mxSetField(result, 0, "col", RealRow(cols));
    mxSetField(result, 0, "values", RealRow(values));
    mxArray* shape = mxCreateDoubleMatrix(1, 2, mxREAL);
    mxGetDoubles(shape)[0] = static_cast<double>(sparse->VHeight());
    mxGetDoubles(shape)[1] = static_cast<double>(sparse->VWidth());
    mxSetField(result, 0, "shape", shape);
    mxSetField(result, 0, "structural_nze",
               mxCreateDoubleScalar(structural_nze));
    mxSetField(result, 0, "nonzero_nze",
               mxCreateDoubleScalar(values.size()));
    mxSetField(result, 0, "symmetric",
               mxCreateLogicalScalar(sparse->IsSymmetric().IsTrue()));
    return result;
}

struct ScalarSparseCOO {
    std::vector<int> rows;
    std::vector<int> cols;
    std::vector<double> values;
    int size = 0;
};

ScalarSparseCOO ExtractNGSolveScalarSparse(
    const std::shared_ptr<ngla::BaseMatrix>& matrix, const char* caller) {
    if (!matrix)
        BadArgument(std::string(caller) + ": null NGSolve matrix");
    if (matrix->VHeight() != matrix->VWidth())
        BadArgument(std::string(caller) + ": matrix must be square");
    const auto sparse = std::dynamic_pointer_cast<ngla::SparseMatrix<double>>(matrix);
    if (!sparse)
        BadArgument(
            std::string(caller) +
            ": expected an assembled scalar ngla::SparseMatrix<double>; "
            "assemble the NGSolve BilinearForm before configuring HDiv-VIM");

    ScalarSparseCOO result;
    result.size = matrix->VHeight();
    result.rows.reserve(sparse->NZE());
    result.cols.reserve(sparse->NZE());
    result.values.reserve(sparse->NZE());
    for (int row = 0; row < result.size; ++row) {
        const auto indices = sparse->GetRowIndices(row);
        const auto values = sparse->GetRowValues(row);
        if (indices.Size() != values.Size())
            BadArgument(std::string(caller) + ": inconsistent sparse row");
        for (int local = 0; local < indices.Size(); ++local) {
            result.rows.push_back(row);
            result.cols.push_back(indices[local]);
            result.values.push_back(values[local]);
        }
    }
    return result;
}

mxArray* NGSolveSparseOutput(
    const std::shared_ptr<ngla::SparseMatrix<Complex>>& sparse) {
    std::vector<double> rows;
    std::vector<double> cols;
    std::vector<Complex> values;
    std::size_t structural_nze = 0;
    for (int row = 0; row < sparse->VHeight(); ++row) {
        auto column_indices = sparse->GetRowIndices(row);
        auto row_values = sparse->GetRowValues(row);
        structural_nze += static_cast<std::size_t>(column_indices.Size());
        for (int entry = 0; entry < column_indices.Size(); ++entry) {
            const Complex value = row_values[entry];
            if (value == Complex(0.0, 0.0))
                continue;
            rows.push_back(static_cast<double>(row + 1));
            cols.push_back(static_cast<double>(column_indices[entry] + 1));
            values.push_back(value);
        }
    }
    const char* fields[] = {"row", "col", "values", "shape",
                            "structural_nze", "nonzero_nze", "symmetric"};
    mxArray* result = mxCreateStructMatrix(1, 1, 7, fields);
    mxSetField(result, 0, "row", RealRow(rows));
    mxSetField(result, 0, "col", RealRow(cols));
    mxSetField(result, 0, "values", ComplexRow(values));
    mxArray* shape = mxCreateDoubleMatrix(1, 2, mxREAL);
    mxGetDoubles(shape)[0] = static_cast<double>(sparse->VHeight());
    mxGetDoubles(shape)[1] = static_cast<double>(sparse->VWidth());
    mxSetField(result, 0, "shape", shape);
    mxSetField(result, 0, "structural_nze",
               mxCreateDoubleScalar(structural_nze));
    mxSetField(result, 0, "nonzero_nze",
               mxCreateDoubleScalar(values.size()));
    mxSetField(result, 0, "symmetric",
               mxCreateLogicalScalar(sparse->IsSymmetric().IsTrue()));
    return result;
}

void NGSolveMatrixValues(int nlhs, mxArray* plhs[], int nrhs,
                         const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "out = radia_mex('ngsolve.matrix.values', handle)");
    const auto& holder = Matrix(Handle(prhs[1]));
    const auto real_sparse = std::dynamic_pointer_cast<ngla::SparseMatrix<double>>(
        holder.matrix);
    if (real_sparse) {
        plhs[0] = NGSolveSparseOutput(real_sparse);
        return;
    }
    const auto complex_sparse = std::dynamic_pointer_cast<ngla::SparseMatrix<Complex>>(
        holder.matrix);
    if (complex_sparse) {
        plhs[0] = NGSolveSparseOutput(complex_sparse);
        return;
    }
    BadArgument("ngsolve.matrix.values requires an assembled sparse matrix");
}

void NGSolveMatrixVector(int nlhs, mxArray* plhs[], int nrhs,
                         const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "h = radia_mex('ngsolve.matrix.vector', handle)");
    const auto& matrix = Matrix(Handle(prhs[1]));
    if (matrix.matrix->VHeight() != matrix.matrix->VWidth())
        BadArgument("ngsolve.matrix.vector currently requires a square matrix");
    auto holder = std::make_unique<NGSolveVectorHandle>();
    holder->vector = matrix.matrix->CreateColVector();
    holder->parent_matrix = matrix.matrix;
    holder->is_view = false;
    plhs[0] = Uint64Output(RegisterVector(std::move(holder)));
}

void NGSolveMatrixMatVec(int nlhs, mxArray* plhs[], int nrhs,
                         const mxArray* prhs[]) {
    if ((nrhs != 3 && nrhs != 4) || nlhs != 1)
        BadArgument(
            "out = radia_mex('ngsolve.matrix.matvec', matrix, vector "
            "[, transpose])");
    const auto& matrix = Matrix(Handle(prhs[1]));
    const auto& input = Vector(Handle(prhs[2]));
    const bool transpose = nrhs == 4 ? Boolean(prhs[3], "transpose") : false;
    const int expected = transpose ? matrix.matrix->VHeight()
                                   : matrix.matrix->VWidth();
    if (input.vector->Size() != expected)
        BadArgument("vector size does not match the NGSolve matrix dimension");
    if (input.vector->IsComplex() != matrix.matrix->IsComplex())
        BadArgument("NGSolve matrix and vector scalar types must match for matvec");
    auto output = transpose ? matrix.matrix->CreateRowVector()
                            : matrix.matrix->CreateColVector();
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    if (transpose)
        matrix.matrix->MultTrans(*input.vector, *output);
    else
        matrix.matrix->Mult(*input.vector, *output);
    auto holder = std::make_unique<NGSolveVectorHandle>();
    holder->vector = std::move(output);
    holder->parent_matrix = matrix.matrix;
    holder->is_view = false;
    plhs[0] = Uint64Output(RegisterVector(std::move(holder)));
}

void NGSolveMatrixMatVecInto(int nlhs, mxArray*[], int nrhs,
                             const mxArray* prhs[]) {
    if ((nrhs != 4 && nrhs != 5) || nlhs != 0)
        BadArgument(
            "radia_mex('ngsolve.matrix.matvec_into', matrix, input, output "
            "[, transpose])");
    const auto& matrix = Matrix(Handle(prhs[1]));
    const auto& input = Vector(Handle(prhs[2]));
    auto& output = Vector(Handle(prhs[3]));
    const bool transpose = nrhs == 5 ? Boolean(prhs[4], "transpose") : false;
    const int input_size = transpose ? matrix.matrix->VHeight()
                                     : matrix.matrix->VWidth();
    const int output_size = transpose ? matrix.matrix->VWidth()
                                      : matrix.matrix->VHeight();
    if (input.vector->Size() != input_size ||
        output.vector->Size() != output_size)
        BadArgument("input or output vector size does not match the NGSolve matrix");
    if (input.vector->IsComplex() != matrix.matrix->IsComplex() ||
        output.vector->IsComplex() != matrix.matrix->IsComplex())
        BadArgument("NGSolve matrix and vector scalar types must match for matvec_into");
    if (input.vector.get() == output.vector.get())
        BadArgument("matvec_into requires distinct input and output vectors");
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    if (transpose)
        matrix.matrix->MultTrans(*input.vector, *output.vector);
    else
        matrix.matrix->Mult(*input.vector, *output.vector);
}

std::shared_ptr<ngla::KrylovSpaceSolver> MakeNGSolveSolver(
    const std::string& method,
    const std::shared_ptr<ngla::BaseMatrix>& matrix,
    const std::shared_ptr<ngla::BaseMatrix>& preconditioner) {
    if (matrix->IsComplex()) {
        if (method != "gmres")
            BadArgument("complex native NGSolve Solver currently supports 'gmres'");
        if (preconditioner)
            return std::make_shared<ngla::GMRESSolver<ngla::ComplexConjugate>>(
                matrix, preconditioner);
        return std::make_shared<ngla::GMRESSolver<ngla::ComplexConjugate>>(matrix);
    }
    if (method == "cg") {
        if (preconditioner)
            return std::make_shared<ngla::CGSolver<double>>(
                matrix, preconditioner);
        return std::make_shared<ngla::CGSolver<double>>(matrix);
    }
    if (method == "gmres") {
        if (preconditioner)
            return std::make_shared<ngla::GMRESSolver<double>>(
                matrix, preconditioner);
        return std::make_shared<ngla::GMRESSolver<double>>(matrix);
    }
    if (method == "bicgstab") {
        if (preconditioner)
            return std::make_shared<ngla::BiCGStabSolver<double>>(
                matrix, preconditioner);
        return std::make_shared<ngla::BiCGStabSolver<double>>(matrix);
    }
    BadArgument("method must be 'cg', 'gmres', or 'bicgstab'");
}

void NGSolveSolverCreate(int nlhs, mxArray* plhs[], int nrhs,
                         const mxArray* prhs[]) {
    if ((nrhs < 5 || nrhs > 6) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.solver.create', matrix_handle, "
            "method, tolerance, max_steps [, preconditioner_handle])");
    const auto& matrix_holder = Matrix(Handle(prhs[1]));
    const std::string method = Lowercase(Text(prhs[2], "method"));
    const double tolerance = Scalar(prhs[3], "tolerance");
    const int max_steps = PositiveInteger(prhs[4], "max_steps");
    if (!(tolerance > 0.0) || !std::isfinite(tolerance))
        BadArgument("tolerance must be finite and positive");
    if (matrix_holder.matrix->VHeight() != matrix_holder.matrix->VWidth())
        BadArgument("ngsolve.solver.create requires a square matrix");

    std::shared_ptr<ngla::BaseMatrix> preconditioner;
    if (nrhs == 6) {
        const auto& preconditioner_holder = Matrix(Handle(prhs[5]));
        if (preconditioner_holder.matrix->VHeight() != matrix_holder.matrix->VHeight() ||
            preconditioner_holder.matrix->VWidth() != matrix_holder.matrix->VWidth())
            BadArgument("preconditioner dimensions must match the solver matrix");
        if (preconditioner_holder.matrix->IsComplex() != matrix_holder.matrix->IsComplex())
            BadArgument("preconditioner scalar type must match the solver matrix");
        preconditioner = preconditioner_holder.matrix;
    }

    auto holder = std::make_unique<NGSolveSolverHandle>();
    holder->matrix = matrix_holder.matrix;
    holder->preconditioner = preconditioner;
    holder->method = method;
    holder->tolerance = tolerance;
    holder->max_steps = max_steps;
    holder->solver = MakeNGSolveSolver(method, holder->matrix, preconditioner);
    holder->solver->SetPrecision(tolerance);
    holder->solver->SetMaxSteps(max_steps);
    plhs[0] = Uint64Output(RegisterSolver(std::move(holder)));
}

void NGSolveSolverInfo(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('ngsolve.solver.info', handle)");
    const auto& holder = Solver(Handle(prhs[1]));
    const char* fields[] = {"method", "rows", "cols", "is_complex",
                            "tolerance", "max_steps", "steps",
                            "has_preconditioner", "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 9, fields);
    mxSetField(plhs[0], 0, "method", TextOutput(holder.method.c_str()));
    mxSetField(plhs[0], 0, "rows",
               mxCreateDoubleScalar(holder.matrix->VHeight()));
    mxSetField(plhs[0], 0, "cols",
               mxCreateDoubleScalar(holder.matrix->VWidth()));
    mxSetField(plhs[0], 0, "is_complex",
               mxCreateLogicalScalar(holder.matrix->IsComplex()));
    mxSetField(plhs[0], 0, "tolerance",
               mxCreateDoubleScalar(holder.tolerance));
    mxSetField(plhs[0], 0, "max_steps",
               mxCreateDoubleScalar(holder.max_steps));
    mxSetField(plhs[0], 0, "steps",
               mxCreateDoubleScalar(holder.solver->GetSteps()));
    mxSetField(plhs[0], 0, "has_preconditioner",
               mxCreateLogicalScalar(holder.preconditioner != nullptr));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}

void NGSolveSolverSolve(int nlhs, mxArray* plhs[], int nrhs,
                        const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
               "x = radia_mex('ngsolve.solver.solve', solver_handle, rhs_handle)");
    const auto& holder = Solver(Handle(prhs[1]));
    const auto& rhs = Vector(Handle(prhs[2]));
    if (rhs.vector->Size() != holder.matrix->VHeight())
        BadArgument("right-hand-side size does not match the solver matrix");
    if (rhs.vector->IsComplex() != holder.matrix->IsComplex())
        BadArgument("right-hand-side scalar type must match the solver matrix");
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    auto solution = holder.solver->CreateColVector();
    holder.solver->Mult(*rhs.vector, *solution);
    auto result = std::make_unique<NGSolveVectorHandle>();
    result->vector = std::move(solution);
    result->parent_solver = holder.solver;
    result->is_view = false;
    plhs[0] = Uint64Output(RegisterVector(std::move(result)));
}
